# Efficient implementation a' * Q * b that avoid unnecessary type promotion as
# well as unnecessary allocation
function SetProg.quad_form(
    a::AbstractVector{<:Real},
    Q::SymMatrix{<:Real},
    b::AbstractVector{<:Real},
)
    n = length(a)
    @assert n == LinearAlgebra.checksquare(Q)
    @assert n == length(b)
    out = zero(typeof(zero(eltype(a)) * zero(eltype(Q)) * zero(eltype(b))))
    k = 0
    for j = 1:n
        α = a[j]
        β = b[j]
        for i = 1:(j-1)
            k += 1
            out += a[i] * Q.Q[k] * β
            out += α * Q.Q[k] * b[i]
        end
        k += 1
        out += a[j] * Q.Q[k] * b[j]
    end
    return out
end

# We have x' Q x and we want y' Q y where y is obtained by substituting
# vars for A * new_vars in x. We want to compute the matrix M such that
# y = M z where z is the vector of elements of `basis` in new_vars
# Then we will have y' Q y = z' M' Q M z
struct GramTransformation{T,B}
    M::Matrix{T}
    basis::B
end

function SetProg.apply_transformation(p::SumOfSquares.GramMatrix, t::GramTransformation)
    new_n = length(t.basis)
    new_Q = [SetProg.quad_form(t.M[:, i], p.Q, t.M[:, j]) for j = 1:new_n for i = 1:j]
    return GramMatrix(SymMatrix(new_Q, new_n), t.basis)
end

function SetProg.transformation(old_monos, A::AbstractMatrix, new_vars, d)
    new_monos = MP.monomials(new_vars, d)
    new_n = length(new_monos)
    M = zeros(eltype(A), length(old_monos), new_n)
    mapped_vars = A * new_vars
    # Cache the result of mapped_vars[i]^n
    powers =
        [Union{Nothing,eltype(mapped_vars)}[mapped_vars[i]] for i in eachindex(mapped_vars)]
    # Compute mapped_vars[i]^n by "Power by Squaring" and cache it in `powers`
    function _power(i, n)
        @assert n > 0
        while n > length(powers[i])
            push!(powers[i], nothing)
        end
        if powers[i][n] === nothing
            if isodd(n)
                powers[i][n] = mapped_vars[i] * _power(i, n - 1)
            else
                p_2 = _power(i, div(n, 2))
                powers[i][n] = p_2 * p_2
            end
        end
        return powers[i][n]::eltype(mapped_vars)
    end
    function _map(mono::MP.AbstractMonomial)
        exps = MP.exponents(mono)
        length(exps) == length(mapped_vars) ||
            throw(ArgumentError("A monomial have less variables than `new_vars`"))
        cur = one(eltype(mapped_vars))
        for i in eachindex(exps)
            if exps[i] > 0
                cur *= _power(i, exps[i])
            end
        end
        return cur
    end
    for i in eachindex(old_monos)
        y = _map(old_monos[i])
        j = 1
        for term in MP.terms(y)
            mono = MP.monomial(term)
            while j <= length(new_monos) && mono > new_monos[j]
                j += 1
            end
            M[i, j] = MP.coefficient(term)
        end
    end
    return GramTransformation(M, MB.SubBasis{MB.Monomial}(new_monos))
end

# computes p ∘ A or more precisely p(variables(p) => A * new_vars)
function SetProg.apply_matrix(
    p::SumOfSquares.GramMatrix{T,<:MultivariateBases.SubBasis{MultivariateBases.Monomial}},
    A::AbstractMatrix,
    new_vars,
    d,
) where {T}
    monos = MultivariateBases.keys_as_monomials(p.basis)
    degrees = minimum(MP.degree, monos):d
    t = SetProg.transformation(monos, A, new_vars, degrees)
    return SetProg.apply_transformation(p, t)
end

# General polynomial bases need their actual basis polynomials substituted,
# rather than treating their indexing monomials as the basis elements.
# The result is expressed in the same family of basis.
function SetProg.apply_matrix(
    p::SumOfSquares.GramMatrix{T,<:MB.SubBasis{B}},
    A::AbstractMatrix,
    new_vars,
    d,
) where {T,B}
    mapped_vars = A * new_vars
    variables = MP.variables(p)
    basis = MB.SubBasis{B}(MP.monomials(new_vars, 0:d))
    M = zeros(float(eltype(A)), length(p.basis), length(basis))
    for (i, b) in enumerate(p.basis)
        M[i, :] = SA.coeffs(MP.polynomial(b)(variables => mapped_vars), basis)
    end
    return SetProg.apply_transformation(p, GramTransformation(M, basis))
end

# computes A # μ or more precisely p(variables(p) => A * new_vars)



function sos_psd_constraint(Q::Symmetric)
    n = LinearAlgebra.checksquare(Q)
    q = [Q[i, j] for j = 1:n for i = 1:j]
    # For n == 0, it will create no constraint, for n == 1, it will simply
    # be a Nonnegatives constraint and for n == 2 it will be a rotated SOC.
    set = SumOfSquares.matrix_cone(MOI.PositiveSemidefiniteConeTriangle, n)
    return PolyJuMP.bridgeable(
        JuMP.build_constraint(error, q, set),
        JuMP.moi_function_type(typeof(q)),
        typeof(set),
    )
end
