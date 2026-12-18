function grid = gridFromBounds(bounds, spacing)
%GRIDFROMBOUNDS Vertex-centred grid whose step along each side is as close to spacing as divides it.
%   bounds is dimension-by-2 ([min max] per row). Nodes include both ends of every side.
%   See gridFromAxes for the fields of grid.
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
grid = visualpdeResearch.gridFromAxes(axes);
end
