function [lo, hi] = neighbours(u, d, kind, g, h, repeated)
%NEIGHBOURS The values one node down (lo) and up (hi) dimension d from every node.
%   kind holds the boundary-condition types at the two ends, and g (a 1-by-2 cell) the
%   normal derivatives there for Neumann and Robin ends, or the values beyond ghost ends.
%   Beyond the ends, periodic species
%   take the node one period away (repeated says whether the last node repeats the first),
%   Neumann and Robin ones the mirror image u_inner + 2 h g, and Dirichlet ones a quadratic
%   extrapolation (the Python operators module explains the scheme).
import visualpdeResearch.operators.ghost
if kind(1) == "periodic"
    if d == 1
        ghostLo = u(end - repeated, :);
        ghostHi = u(1 + repeated, :);
    else
        ghostLo = u(:, end - repeated);
        ghostHi = u(:, 1 + repeated);
    end
else
    ghostLo = ghost(u, d, 1, 1, kind(1), g{1}, h);
    ghostHi = ghost(u, d, 2, 1, kind(2), g{2}, h);
end
if d == 1
    lo = [ghostLo; u(1:end - 1, :)];
    hi = [u(2:end, :); ghostHi];
else
    lo = [ghostLo, u(:, 1:end - 1)];
    hi = [u(:, 2:end), ghostHi];
end
end
