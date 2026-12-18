function grid = gridFromWeb(bounds, spacing, periodic)
%GRIDFROMWEB The browser's grid: nodes at the centres of floor(L / spacing) cells.
%   bounds is dimension-by-2 ([min max] per row), spacing is used exactly, and periodic says
%   whether each axis is periodic, which adds the duplicate node one period on. The sides,
%   spacing times the number of cells, can be a little shorter than bounds
%   (docs/decisions/0007). See gridFromAxes for the fields of grid.
arguments
    bounds (:,2) double
    spacing (1,1) double {mustBePositive}
    periodic (1,:) logical
end
dimension = size(bounds, 1);
axes = cell(1, dimension);
for d = 1:dimension
    cells = floor(diff(bounds(d, :)) / spacing);
    if cells < 3
        error("visualpdeResearch:grid", "A spacing of %g leaves [%g, %g] %d cell(s).", ...
            spacing, bounds(d, 1), bounds(d, 2), cells);
    end
    axes{d} = bounds(d, 1) + ((0:cells - 1 + periodic(d))' + 0.5) * spacing;
end
grid = visualpdeResearch.gridFromAxes(axes);
end
