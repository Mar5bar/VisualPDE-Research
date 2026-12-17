function grid = gridFromBounds(bounds, spacing)
%GRIDFROMBOUNDS Vertex-centred grid whose step along each side is as close to spacing as divides it.
%   bounds is dimension-by-2 ([min max] per row). Nodes include both ends of every side.
%   grid has fields axes (cell, x first), spacing, shape (the array size of a field: x along
%   the first dimension) and coordinates (struct with x and, in 2D, y as fields).
arguments
    bounds (:,2) double
    spacing (1,1) double {mustBePositive}
end
dimension = size(bounds, 1);
axes = cell(1, dimension);
for d = 1:dimension
    % Round halves up, as the Python package does.
    steps = max(2, floor(diff(bounds(d, :)) / spacing + 0.5));
    axes{d} = linspace(bounds(d, 1), bounds(d, 2), steps + 1)';
end
grid.axes = axes;
grid.dimension = dimension;
grid.spacing = cellfun(@(a) a(2) - a(1), axes);
if dimension == 1
    grid.shape = [numel(axes{1}) 1];
    grid.coordinates = struct("x", axes{1});
else
    [x, y] = ndgrid(axes{:});
    grid.shape = size(x);
    grid.coordinates = struct("x", x, "y", y);
end
end
