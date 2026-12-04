function SetProg.rectangle_integrate(m::MP.AbstractMonomialLike, vertex)
    exp = MP.exponents(m)
    if any(isodd, exp)
        return zero(SetProg.power_integrate(2, vertex[1]))
    else
        @assert length(exp) == length(vertex)
        return prod(SetProg.power_integrate.(exp, vertex))
    end
end
function SetProg.rectangle_integrate(t::MP.AbstractTermLike, vertex)
    return MP.coefficient(t) * SetProg.rectangle_integrate(MP.monomial(t), vertex)
end
function SetProg.rectangle_integrate(p::MP.AbstractPolynomialLike, vertex)
    return sum(SetProg.rectangle_integrate(t, vertex) for t in MP.terms(p))
end
function SetProg.rectangle_integrate(p::SumOfSquares.GramMatrix, vertex)
    return SetProg.rectangle_integrate(MP.polynomial(p), vertex)
end
function SetProg.integrate_monomials(
    monos::AbstractVector{<:MP.AbstractMonomial},
    polytope::Polyhedron,
)
    return SetProg.integrate_decompositions(SetProg.decompose.(monos), polytope)
end
function SetProg.integrate(p::MP.AbstractPolynomial, polytope::Polyhedron)
    # The integrals are computed for each monomial
    q = MB.convert_basis(MB.FullBasis{MB.Monomial}(MP.variables(p)), p)
    return MP.coefficients(q)'SetProg.integrate_monomials(MP.monomials(q), polytope)
end
SetProg.decompose(mono::MP.AbstractMonomial) = SetProg.decompose(MP.exponents(mono))

function SetProg.all_exponents(set::Union{Sets.PolySet,Sets.ConvexPolySet})
    # Nonhomogeneous Gram bases introduce coefficient expressions of lower
    # degree, even when constraints require those expressions to vanish.
    selected = set.degree isa Int ? [set.degree] : set.degree
    p = MP.polynomial(set.p)
    p = MB.convert_basis(MB.FullBasis{MB.Monomial}(MP.variables(p)), p)
    degrees = sort!(union(selected, MP.degree.(MP.monomials(p))))
    return MP.exponents.(MP.monomials(Sets.space_variables(set), degrees))
end
function SetProg.evaluate_monomials(
    monomial_value::Function,
    set::Union{Sets.PolySet{T},Sets.ConvexPolySet{T}},
) where {T}
    U = MA.promote_operation(*, Float64, T)
    total = zero(MA.promote_operation(+, U, U))
    # `monomial_value` gives the value for each monomial
    p = MP.polynomial(set.p)
    p = MB.convert_basis(MB.FullBasis{MB.Monomial}(MP.variables(p)), p)
    for t in MP.terms(p)
        total = MA.add_mul!!(
            total,
            monomial_value(MP.exponents(MP.monomial(t))),
            MP.coefficient(t),
        )
    end
    return total
end
function SetProg.l1_integral(set::Sets.HouseDualOf{<:Sets.ConvexPolynomialSet}, vertex)
    q = MP.subs(set.set.set.q, set.set.set.z => 0)
    return SetProg.rectangle_integrate(q, 1 ./ vertex)
end
