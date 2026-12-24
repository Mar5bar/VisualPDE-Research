function values = ghost(u, d, e, m, kind, g, h)
%GHOST The values m nodes beyond end e (1 or 2) of dimension d, a boundary of the given type.
%   g is the normal derivative there for Neumann and Robin conditions, or the value beyond a
%   ghost end (the Python operators module explains the scheme).
if kind == "dirichlet"
    values = (m + 1) * (m + 2) / 2 * line(u, d, e, 1) - m * (m + 2) * line(u, d, e, 2) ...
        + m * (m + 1) / 2 * line(u, d, e, 3);
elseif kind == "ghost"
    values = g + zeros(size(line(u, d, e, 1)));
else
    % The grids that only check expressions can be too small to have the mirror image.
    values = line(u, d, e, min(m + 1, size(u, d))) + 2 * m * h * g;
end
end

function values = line(u, d, e, k)
% The nodes k-th from the end.
if e == 2
    k = size(u, d) + 1 - k;
end
if d == 1
    values = u(k, :);
else
    values = u(:, k);
end
end
