# Exact comparison of built paths, for tests whose claim is that two routes run one
# arithmetic.
using Bifrost

# Whether `a` and `b` agree bit for bit: every table column, and every row's segment type
# and placement, recursing into an arc connector's own pieces and joint angle.
function _paths_identical(a::Path, b::Path)
    for name in fieldnames(Path)
        name === :seg || isequal(getfield(a, name), getfield(b, name)) || return false
    end
    length(a.seg) == length(b.seg) || return false
    for (p, q) in zip(a.seg, b.seg)
        typeof(p.segment) === typeof(q.segment) || return false
        isequal((p.origin, p.placement_frame, p.bishop_e1, p.bishop_e1_local),
                (q.origin, q.placement_frame, q.bishop_e1, q.bishop_e1_local)) ||
            return false
        p.segment isa Bifrost.PathGeometry._ArcConnector || continue
        p.segment.joint_angle === q.segment.joint_angle || return false
        _paths_identical(p.segment.path, q.segment.path) || return false
    end
    return true
end
