function Sets.PolySet(degree::Sets.PolynomialDegrees, p::MP.AbstractPolynomial{T}) where {T}
    return Sets.PolySet{T,Nothing,T,typeof(p)}(degree, p)
end
function Sets.PolySet(p::MP.AbstractPolynomial)
    degree = MP.maxdegree(p)
    return Sets.PolySet(MP.mindegree(p) == degree ? degree : 0:degree, p)
end

function Sets.space_variables(set::Sets.PolySet)
    return MP.variables(set.p)
end
function Sets.ConvexPolySet(
    degree::Sets.PolynomialDegrees,
    p::GramMatrix{T,B,U},
    convexity_proof::SumOfSquares.SymMatrix{T},
) where {T,B,U}
    return Sets.ConvexPolySet{T,B,U,typeof(p),typeof(convexity_proof)}(
        degree,
        p,
        convexity_proof,
    )
end
function Sets.ConvexPolySet(
    degree::Sets.PolynomialDegrees,
    p::GramMatrix{S},
    convexity_proof::SumOfSquares.SymMatrix{T},
) where {S,T}
    U = promote_type(S, T)
    _convert(mat) = SumOfSquares.SymMatrix(convert(Vector{U}, mat.Q), mat.n)
    return Sets.ConvexPolySet(
        degree,
        GramMatrix(_convert(p.Q), p.basis),
        _convert(convexity_proof),
    )
end
function Sets.space_variables(set::Sets.ConvexPolySet)
    return MP.variables(set.p)
end
function Sets.dimension(set::Sets.ConvexPolySet)
    return MP.nvariables(set.p)
end
function Sets.zero_eliminate(set::Sets.ConvexPolySet, I)
    vars = Sets.space_variables(set)[I]
    basis_monos = MB.keys_as_monomials(set.p.basis)
    K = findall(mono -> all(var -> iszero(MP.degree(mono, var)), vars), basis_monos)
    Q = SumOfSquares.square_getindex(set.p.Q, K)
    J = setdiff(1:Sets.dimension(set), I)
    remaining = Sets.space_variables(set)[J]
    monos = [MP.monomial(remaining, MP.exponents(mono)[J]) for mono in basis_monos[K]]
    p = SumOfSquares.GramMatrix(Q, MB.SubBasis{MB.Monomial}(monos))
    return Sets.ConvexPolySet(set.degree, p, nothing)
end

function Sets.scaling_function(set::Union{Sets.PolySet,Sets.ConvexPolySet})
    @assert Sets.dimension(set) == 2
    # We convert the GramMatrix to a polynomial to avoid having to do the
    # conversion for every substitution.
    p = MP.polynomial(set.p)
    vars = MP.variables(p)
    @assert length(vars) == 2
    vx, vy = vars
    return (x, y) -> p(vx => x, vy => y)^(1 / set.degree)
end

function Sets._print_gauge_function(set::Sets.ConvexPolySet; digits = 6)
    print(" ")
    p = MP.polynomial(set.p)
    if digits !== nothing
        p = round(p, digits = digits)
    end
    println(p)
end
function Sets.gauge1(set::Sets.ConvexPolynomialSet{T}) where {T}
    return MP.subs(set.q, Sets.perspective_variable(set) => one(T))
end
