
function Sets.zero_eliminate(set::Sets.Householder{T}, I) where {T}
    J = setdiff(1:Sets.dimension(set), I)
    p = MP.subs(set.p, set.x[I] => zeros(T, length(I)))
    return Sets.Householder(Sets.UnknownSet{T}(), p, set.h[J], set.z, set.x[J])
end
