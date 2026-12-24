function evaluate = interpolant(grid, points, periods)
%INTERPOLANT Linear interpolation at fixed points, as a function of the field.
%   evaluate = visualpdeResearch.interpolant(grid, points, periods) finds the nodes around the
%   points and their weights, for evaluate(field) to use. The arguments are those of interpolate.
arguments
    grid (1,1) struct
    points (1,:) cell
    periods (1,:) double
end
nodes = cell(grid.dimension, 2);
weights = cell(grid.dimension, 2);
for d = 1:grid.dimension
    position = (points{d} - grid.axes{d}(1)) / grid.spacing(d);
    % A point meant to be a node should give that node's value exactly.
    nearest = round(position);
    close = abs(position - nearest) < 1e-6;
    position(close) = nearest(close);
    last = grid.shape(d) - 1;
    % An undefined point has an undefined value: its weights are NaN, and its nodes any.
    undefined = isnan(position) | isinf(position);
    position(undefined) = 0;
    if isnan(periods(d))
        position = min(max(position, 0), last);
    end
    k = floor(position);
    upperWeight = position - k;
    upperWeight(undefined) = NaN;
    weights(d, :) = {1 - upperWeight, upperWeight};
    if isnan(periods(d))
        nodes(d, :) = {k, min(k + 1, last)};
    else
        nodes(d, :) = {mod(k, periods(d)), mod(k + 1, periods(d))};
    end
end
corners = cell(0, 2);
for corner = 0:2^grid.dimension - 1
    index = 1;
    weight = 1;
    stride = 1;
    for d = 1:grid.dimension
        upper = 1 + bitget(corner, d);
        index = index + stride * nodes{d, upper};
        weight = weight .* weights{d, upper};
        stride = stride * grid.shape(d);
    end
    if any(weight, "all") || anynan(weight)
        corners(end + 1, :) = {index, weight}; %#ok<AGROW>
    end
end
evaluate = @(field) weightedSum(field, corners);
end

function value = weightedSum(field, corners)
value = 0;
for k = 1:size(corners, 1)
    [index, weight] = corners{k, :};
    value = value + reshape(field(index), size(index)) .* weight;
end
end
