function grid = gridFromAxes(axes)
%GRIDFROMAXES The grid with the given node coordinates along each side.
%   axes is a cell array of column vectors, x first. grid has fields axes, dimension, spacing,
%   shape (the array size of a field: x along the first dimension) and coordinates (struct
%   with x and, in 2D, y as fields).
arguments
    axes (1,:) cell
end
grid.axes = axes;
grid.dimension = numel(axes);
% Over the whole axis, which rounds less than one step.
grid.spacing = cellfun(@(a) (a(end) - a(1)) / (numel(a) - 1), axes);
if grid.dimension == 1
    grid.shape = [numel(axes{1}) 1];
    grid.coordinates = struct("x", axes{1});
else
    [x, y] = ndgrid(axes{:});
    grid.shape = size(x);
    grid.coordinates = struct("x", x, "y", y);
end
end
