struct L1Heuristic{S} <: AbstractScalarFunction
    set::S
    support # support of L1 integral
end
Base.copy(l::L1Heuristic) = l
L1_heuristic(volume::Volume, support=nothing) = L1Heuristic(volume.set, support)
Base.show(io::IO, l::L1Heuristic) = print(io, "L1-heuristic(", l.set, ")")

set_space(space::Space, ::L1Heuristic, ::JuMP.Model) = space

# The integrals are computed with a quadrature rule that is exact for
# polynomials of the integrand degree. The integrand is only evaluated at the
# nodes, so it can be expressed in any polynomial basis without conversion to
# the monomial basis, which is numerically unstable for, e.g., Chebyshev bases
# of large degree.
#
# Up to SetProg v0.4.8, the integrals over polytopes were computed instead with
# (13) of [BBDKV11] for each monomial. It has the advantage of computing in the
# arithmetic of the polytope, e.g., giving exact `Rational` integrals for a
# rational polytope, but it requires the monomial basis and its alternating
# sums suffer from cancellations for large degrees.
#
# [BBDKV11] Baldoni, V., Berline, N., De Loera, J., Köppe, M., & Vergne, M. (2011).
# How to integrate a polynomial over a simplex. Mathematics of Computation, 80(273), 297-325.

using Polyhedra
using LinearAlgebra

struct Quadrature
    nodes::Vector{Vector{Float64}}
    weights::Vector{Float64}
end

Quadrature() = Quadrature(Vector{Float64}[], Float64[])

"""
    gauss_jacobi(n::Integer, α::Integer)

Return the nodes and weights of the `n`-point Gauss rule for
`∫_0^1 f(t) (1 - t)^α dt`, exact if `f` is a polynomial of degree at most
`2n - 1`. They are computed with the Golub-Welsch algorithm from the recurrence
of the Jacobi polynomials for the weight `(1 - x)^α` on `[-1, 1]`.
"""
function gauss_jacobi(n::Integer, α::Integer)
    a = map(0:(n-1)) do k
        if iszero(k)
            return -α / (α + 2)
        end
        s = 2k + α
        return -α^2 / (s * (s + 2))
    end
    b = map(1:(n-1)) do k
        s = 2k + α
        return 2k * (k + α) / (s * sqrt(s^2 - 1))
    end
    eig = LinearAlgebra.eigen(LinearAlgebra.SymTridiagonal(a, b))
    # Map `x ∈ [-1, 1]` to `t = (1 + x) / 2 ∈ [0, 1]`
    return (1 .+ eig.values) ./ 2, eig.vectors[1, :] .^ 2 ./ (α + 1)
end

_num_nodes(degree) = div(degree, 2) + 1

"""
    simplex_quadrature!(quad::Quadrature, simplex, degree)

Add to `quad` the nodes and weights of the conical product rule of the simplex
`simplex`, exact for polynomials of degree at most `degree`. The simplex is
mapped to the unit cube with collapsed coordinates
`λ_i = t_i (1 - t_1) ⋯ (1 - t_{i-1})` whose Jacobian
`(1 - t_1)^(n-1) ⋯ (1 - t_{n-1})` is handled by Gauss-Jacobi rules.
"""
function simplex_quadrature!(quad::Quadrature, simplex, degree)
    vertices = [float.(Polyhedra.coord(v)) for v in Polyhedra.points(simplex)]
    origin = vertices[1]
    edges = reduce(hcat, [v - origin for v in vertices[2:end]])
    n = length(origin)
    m = _num_nodes(degree)
    rules = [gauss_jacobi(m, n - i) for i in 1:n]
    volume = abs(LinearAlgebra.det(edges))
    for I in CartesianIndices(ntuple(_ -> m, n))
        λ = zeros(n)
        remaining = 1.0
        weight = volume
        for i in 1:n
            t = rules[i][1][I[i]]
            λ[i] = remaining * t
            remaining *= 1 - t
            weight *= rules[i][2][I[i]]
        end
        push!(quad.nodes, origin + edges * λ)
        push!(quad.weights, weight)
    end
    return quad
end

"""
    polytope_quadrature(polytope::Polyhedra.Polyhedron, degree)

Return a quadrature rule over the polytope `polytope`, exact for polynomials of
degree at most `degree`, by triangulating it.
"""
function polytope_quadrature(polytope::Polyhedra.Polyhedron, degree)
    quad = Quadrature()
    for Δ in Polyhedra.triangulation(polytope)
        simplex_quadrature!(quad, Δ, degree)
    end
    return quad
end

"""
    rectangle_quadrature(vertex::AbstractVector, degree)

Return the tensor product Gauss-Legendre rule over the rectangle with vertices
`-vertex` and `vertex`, exact for polynomials of degree at most `degree`.
"""
function rectangle_quadrature(vertex::AbstractVector, degree)
    t, w = gauss_jacobi(_num_nodes(degree), 0)
    quad = Quadrature()
    for I in CartesianIndices(ntuple(_ -> length(t), length(vertex)))
        push!(quad.nodes, [v * (2t[I[i]] - 1) for (i, v) in enumerate(vertex)])
        push!(quad.weights, prod(2v * w[I[i]] for (i, v) in enumerate(vertex)))
    end
    return quad
end

"""
    rectangle_integrate(f, vertex::AbstractVector)

Return the integral of `f` over the rectangle with vertices `-vertex` and
`vertex`.
"""
function rectangle_integrate(f, vertex::AbstractVector)
    return integrate(f, rectangle_quadrature(vertex, integration_degree(f)))
end

"""
    integrate(f, polytope::Polyhedra.Polyhedron)

Return the integral of `f` over the polytope `polytope`.
"""
function integrate(f, polytope::Polyhedra.Polyhedron)
    return integrate(f, polytope_quadrature(polytope, integration_degree(f)))
end

integration_degree(::Sets.Ellipsoid) = 2
integration_degree(::Sets.PolarPoint) = 1
integration_degree(set::Sets.Piecewise) = maximum(integration_degree, set.sets)

# Returns `∑ w_k ξ_k ξ_k'` if `quad` has weights `w_k` and nodes `ξ_k`
function _second_moments(quad::Quadrature, n)
    M = zeros(n, n)
    for (ξ, w) in zip(quad.nodes, quad.weights)
        LinearAlgebra.BLAS.syr!('U', w, ξ, M)
    end
    return LinearAlgebra.Symmetric(M)
end

function integrate(set::Sets.Ellipsoid{T}, quad::Quadrature) where {T}
    n = Sets.dimension(set)
    M = _second_moments(quad, n)
    U = MA.promote_operation(*, Float64, T)
    total = zero(MA.promote_operation(+, U, U))
    for j in 1:n
        for i in 1:n
            total = MA.add_mul!!(total, M[i, j], set.Q[i, j])
        end
    end
    return total
end

function integrate(set::Sets.PolarPoint{T}, quad::Quadrature) where {T}
    m = sum(w * ξ for (ξ, w) in zip(quad.nodes, quad.weights))
    U = MA.promote_operation(*, Float64, T)
    total = zero(MA.promote_operation(+, U, U))
    for i in 1:Sets.dimension(set)
        total = MA.add_mul!!(total, m[i], set.a[i])
    end
    return total
end

function l1_integral(set, polytope::Polyhedra.Polyhedron)
    return integrate(set, polytope)
end


"""
As studied in [DPW96].

[DPW96] C. Durieu, B. T. Polyak and E. Walter.
*Trace versus determinant in ellipsoidal outer-bounding, with application to
state estimation*.
IFAC Proceedings Volumes, **1996**.
"""
function l1_integral(ell::Sets.Ellipsoid, vertex::AbstractVector)
    n = Sets.dimension(ell)
    @assert n == length(vertex)
    # The integral of off-diagonal entries xy are zero between the rectangle
    # is symmetric
    # the integral of x^2 is (x^3 - (-x^3)) / 3 = 2/3 * x^3
    c = 2/3
	return sum(i -> ell.Q[i, i] * c * vertex[i]^2, 1:n)
end

"""
As developed in [HL12].

[HL12] D. Henrion and C. Louembet.
*Convex inner approximations of nonconvex semialgebraic sets applied to
fixed-order controller design*.
International Journal of Control, **2012**.
"""
function l1_integral(set::Union{Sets.PolySet,
                                Sets.ConvexPolySet},
                     vertex::AbstractVector)
    return rectangle_integrate(set.p, vertex)
end

function l1_integral(set::Sets.Piecewise{T, <:Union{Sets.PolarPoint{T}, Sets.Ellipsoid{T}, Sets.PolySet{T}}},
                     ::Nothing) where T
    U = MA.promote_operation(*, Float64, T)
    total = zero(MA.promote_operation(+, U, U))
    for (set, piece) in zip(set.sets, set.pieces)
        # Some pieces might be empty cones, e.g., if a projection of a polar set is given.
        hasallrays(piece) || continue
        @assert !haslines(piece)
        # `piece` is a cone, let's cut it with a halfspace
        # We normalize as the norm of each ray is irrelevant
        cut = normalize(sum(normalize ∘ Polyhedra.coord, rays(piece))) # Just a heuristic, open to better ideas
        polytope = piece ∩ HalfSpace(cut, one(eltype(cut)))
        total = MA.add!!(total, integrate(set, polytope))
    end
    return total
end

_polar(::Nothing) = nothing
function _polar(vertex::Vector)
    ◇ = typeof(vertex)[]
    for i in eachindex(vertex)
        v = zeros(eltype(vertex), length(vertex))
        v[i] = 1 / vertex[i]
        push!(◇, v)
        v = zeros(eltype(vertex), length(vertex))
        v[i] = -1 / vertex[i]
        push!(◇, v)
    end
    return Polyhedra.polyhedron(Polyhedra.vrep(◇))
end

# The polar of the rectangle with vertices (-v, v) is not a rectangle but the
# smaller rectangle contained in it has vertices (-1 ./ v, 1 ./ v).
# the set is not necessarily inside this rectangle, we just know that it is
# outside the polar of the rectangle with vertices (-v, v). However, since it
# is homogeneous, only the ratios between the dimensions is important
function l1_integral(set::Sets.Polar, p::Polyhedra.Polyhedron)
    return l1_integral(Polyhedra.polar(set), Polyhedra.polar(p))
end
function l1_integral(set::Sets.Polar, vertex)
    return l1_integral(Polyhedra.polar(set), _polar(vertex))
end
function l1_integral(
    set::Sets.HouseDualOf{<:Sets.AbstractEllipsoid},
    vertex::AbstractVector,
)
    return l1_integral(Polyhedra.polar(Sets.Ellipsoid(set.set.set.Q)), vertex)
end

function invert_objective_sense(::Union{Sets.Polar,
                                        Sets.PerspectiveDual})
    return false
end
function invert_objective_sense(::Union{Sets.Ellipsoid,
                                        Sets.PolySet,
                                        Sets.ConvexPolySet,
                                        Sets.Piecewise})
    return true
end
function objective_sense(model::JuMP.Model, l::L1Heuristic)
    sense = data(model).objective_sense
    if invert_objective_sense(variablify(l.set))
        if sense == MOI.MAX_SENSE
            return MOI.MIN_SENSE
        elseif sense == MOI.MIN_SENSE
            return MOI.MAX_SENSE
        else
            error("Unsupported objective sense $sense for `L1_heuristic`.")
        end
    else
        return sense
    end
end
function objective_function(::JuMP.Model, l::L1Heuristic)
    return l1_integral(variablify(l.set), l.support)
end
