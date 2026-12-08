const _Polynomial = Union{MP.AbstractPolynomialLike,SA.AlgebraElement}

SetProg.integration_degree(p::_Polynomial) = MP.maxdegree(p)
function SetProg.integration_degree(p::SumOfSquares.GramMatrix)
    return 2 * MP.maxdegree(p.basis)
end
function SetProg.integration_degree(set::Union{Sets.PolySet,Sets.ConvexPolySet})
    return SetProg.integration_degree(set.p)
end

function _evaluate(p::_Polynomial, ξ)
    vars = MP.variables(p)
    if iszero(MP.maxdegree(p))
        # The variables of a constant polynomial such as `1.0 + 0x` may not
        # match the dimension of `ξ`
        return p(vars => zeros(length(vars)))
    end
    return p(vars => ξ)
end
function SetProg.integrate(p::_Polynomial, quad::SetProg.Quadrature)
    return sum(w * _evaluate(p, ξ) for (ξ, w) in zip(quad.nodes, quad.weights))
end
function SetProg.integrate(
    p::SumOfSquares.GramMatrix{T},
    quad::SetProg.Quadrature,
) where {T}
    # `M` is `∑ w_k b(ξ_k) b(ξ_k)'` where `b` is the vector of basis elements
    polys = MP.polynomial.(p.basis)
    vars = MP.variables(p)
    M = zeros(length(p.basis), length(p.basis))
    for (ξ, w) in zip(quad.nodes, quad.weights)
        LinearAlgebra.BLAS.syr!('U', w, [q(vars => ξ) for q in polys], M)
    end
    U = MA.promote_operation(*, Float64, T)
    total = zero(MA.promote_operation(+, U, U))
    for j in eachindex(p.basis)
        for i in eachindex(p.basis)
            total = MA.add_mul!!(total, M[min(i, j), max(i, j)], p.Q[i, j])
        end
    end
    return total
end
function SetProg.integrate(
    set::Union{Sets.PolySet,Sets.ConvexPolySet},
    quad::SetProg.Quadrature,
)
    return SetProg.integrate(set.p, quad)
end
function SetProg.l1_integral(set::Sets.HouseDualOf{<:Sets.ConvexPolynomialSet}, vertex)
    q = MP.subs(set.set.set.q, set.set.set.z => 0)
    return SetProg.rectangle_integrate(q, 1 ./ vertex)
end
