function values = ghost(v, m, kind, g, h)
%GHOST The values m nodes before the first row of v, a boundary of the given type.
%   g is the normal derivative there for Neumann and Robin conditions, or the value beyond a
%   ghost end (the Python operators module explains the scheme).
if kind == "dirichlet"
    values = (m + 1) * (m + 2) / 2 * v(1, :) - m * (m + 2) * v(2, :) + m * (m + 1) / 2 * v(3, :);
elseif kind == "ghost"
    values = reshape(g, 1, []) + zeros(1, size(v, 2));
else
    % The grids that only check expressions can be too small to have the mirror image.
    values = v(min(m + 1, size(v, 1)), :) + 2 * m * h * reshape(g, 1, []);
end
end
