function SetProg.sublevel_eval(
    set::Union{Sets.PolySet,Sets.ConvexPolySet},
    a::AbstractVector,
)
    return SetProg.poly_eval(MP.polynomial(set.p), a)
end

SetProg.poly_eval(p, a::AbstractVector) = p(MP.variables(p) => a)

function SetProg._gauge_power(set::Union{Sets.PolySet,Sets.ConvexPolySet}, x, p)
    return _homogeneous_gauge_power(set.degree, set, x, p)
end

function _homogeneous_gauge_power(degree::Int, set, x, p)
    return SetProg.sublevel_eval(set, x)^(p / degree)
end
