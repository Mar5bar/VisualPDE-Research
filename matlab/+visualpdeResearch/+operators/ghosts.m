function [lo, hi] = ghosts(u, d, kind, g, h)
%GHOSTS Ghost values beyond the low and high ends of dimension d.
%   kind holds the boundary-condition types at the two ends, and g (a 1-by-2 cell) the
%   normal derivatives there for Neumann and Robin ends. Periodic ghosts are the node one
%   period away, Neumann and Robin ones the mirror image u_inner + 2 h g, and Dirichlet ones
%   a quadratic extrapolation (the Python operators module explains the scheme).
order = [d setdiff(1:max(2, ndims(u)), d)];
v = permute(u, order);
if kind(1) == "periodic"
    lo = ipermute(v(end - 1, :), order);
    hi = ipermute(v(2, :), order);
    return
end
lo = ipermute(ghost(kind(1), v(1, :), v(2, :), v(3, :), g{1}, h), order);
hi = ipermute(ghost(kind(2), v(end, :), v(end - 1, :), v(end - 2, :), g{2}, h), order);
end

function v = ghost(kind, edge, inner, nextInner, g, h)
if kind == "dirichlet"
    v = 3 * edge - 3 * inner + nextInner;
else
    v = inner + 2 * h * reshape(g, 1, []);
end
end
