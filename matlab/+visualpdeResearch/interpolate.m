function value = interpolate(grid, field, points, periods)
%INTERPOLATE A field interpolated linearly at any points.
%   points is a cell array of the points' coordinates along x, then y, which broadcast.
%   periods gives, for each axis, the number of nodes in a period, or NaN to use the end
%   nodes' values beyond the ends.
arguments
    grid (1,1) struct
    field double
    points (1,:) cell
    periods (1,:) double
end
evaluate = visualpdeResearch.interpolant(grid, points, periods);
value = evaluate(field);
end
