module SetProgSumOfSquaresExt

using LinearAlgebra
using JuMP
using Polyhedra
using SumOfSquares
using MultivariateMoments
import MultivariatePolynomials as MP
import MultivariateBases
import MultivariateBases as MB
import StarAlgebras as SA
import DynamicPolynomials
import SetProg
import SetProg.Sets
import MathOptInterface as MOI
import MutableArithmetics as MA

# Polynomial bases such as Chebyshev are preserved by `MP.polynomial`; expand
# into the monomial basis to reason about monomial degrees and exponents.
function _monomial_polynomial(p)
    q = MP.polynomial(p)
    return _monomial_polynomial(MP.basis_family(q), q)
end
_monomial_polynomial(::Type{MB.Monomial}, q) = q
function _monomial_polynomial(::Type, q)
    return MB.convert_basis(MB.FullBasis{MB.Monomial}(MP.variables(q)), q)
end

# Polynomials of different basis families cannot be combined, so they are
# expanded in the monomial basis in that case only.
function _promote_basis(p, q)
    p = MP.polynomial(p)
    q = MP.polynomial(q)
    if MP.basis_family(p) == MP.basis_family(q)
        return p, q
    end
    return _monomial_polynomial(p), _monomial_polynomial(q)
end

function new_polyvars(n::Int)
    DynamicPolynomials.@polyvar x[1:n]
    return x
end
function new_perspective_variable()
    DynamicPolynomials.@polyvar z
    return z
end

function piecewise_ellipsoid_continuity(model, set, n)
    x = new_polyvars(n)
    q = [SetProg.quad_form(piece.Q, x) for piece in set.sets]
    for i in eachindex(set.graph)
        for (j, v) in set.graph[i]
            if i < j
                @constraint(model, q[i] == q[j], domain = @set x'v == 0)
            end
        end
    end
end

module PolynomialSets
import SetProg.Sets
using LinearAlgebra
using Polyhedra
using SumOfSquares
import MultivariatePolynomials as MP
import MultivariateBases as MB

function Sets.PolySet(degree::Sets.PolynomialDegrees, p::GramMatrix{T,B,U}) where {T,B,U}
    return Sets.PolySet{T,B,U,typeof(p)}(degree, p)
end
function Sets.ConvexPolySet(
    degree::Sets.PolynomialDegrees,
    p::GramMatrix{T,B,U},
    ::Nothing,
) where {T,B,U}
    return Sets.ConvexPolySet{T,B,U,typeof(p),Nothing}(degree, p, nothing)
end
function Sets.ConvexPolynomialSet(
    degree::Int,
    q::GramMatrix{T,B,U},
    z::V,
    x::Vector{V},
) where {T,B,U,V}
    return Sets.ConvexPolynomialSet{T,B,U,typeof(q),V}(degree, q, z, x)
end
function Sets.Householder(
    set::Sets.AbstractSet{T},
    p,
    h::Vector{Float64},
    z::V,
    x::Vector{V},
) where {T,V}
    U = MP.coefficient_type(p)
    return Sets.Householder{T,typeof(set),U,typeof(p),V}(set, p, h, z, x)
end
include("Sets/polynomials.jl")
include("Sets/transformations.jl")
end

include("L1_heuristic.jl")
include("constraints.jl")
include("eval.jl")
include("inclusion.jl")
include("separation.jl")
include("map.jl")
include("membership.jl")
include("tangent.jl")
include("utilities.jl")
include("variables.jl")

end
