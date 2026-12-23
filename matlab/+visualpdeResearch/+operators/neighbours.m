function [lo, hi] = neighbours(u, d, kind, g, h, repeated)
%NEIGHBOURS The values one node down (lo) and up (hi) dimension d from every node.
%   kind holds the boundary-condition types at the two ends, and g (a 1-by-2 cell) the
%   normal derivatives there for Neumann and Robin ends, or the values beyond ghost ends.
%   Beyond the ends, periodic species
%   take the node one period away (repeated says whether the last node repeats the first),
%   Neumann and Robin ones the mirror image u_inner + 2 h g, and Dirichlet ones a quadratic
%   extrapolation (the Python operators module explains the scheme).
order = [d setdiff(1:max(2, ndims(u)), d)];
v = permute(u, order);
if kind(1) == "periodic"
    ghostLo = v(end - repeated, :);
    ghostHi = v(1 + repeated, :);
else
    ghostLo = ghost(kind(1), v(1, :), v(2, :), v(3, :), g{1}, h);
    ghostHi = ghost(kind(2), v(end, :), v(end - 1, :), v(end - 2, :), g{2}, h);
end
lo = ipermute([ghostLo; v(1:end - 1, :)], order);
hi = ipermute([v(2:end, :); ghostHi], order);
end

function v = ghost(kind, edge, inner, nextInner, g, h)
if kind == "dirichlet"
    v = 3 * edge - 3 * inner + nextInner;
elseif kind == "ghost"
    v = reshape(g, 1, []) + zeros(size(edge));
else
    v = inner + 2 * h * reshape(g, 1, []);
end
end
