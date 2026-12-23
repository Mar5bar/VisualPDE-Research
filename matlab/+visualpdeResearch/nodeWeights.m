function [nodes, weights, orders] = nodeWeights(suffix, shift, between)
%NODEWEIGHTS The finite differences for a derivative such as "xf2" or "xy" (docs/decisions/0018).
%   [nodes, weights, orders] = visualpdeResearch.nodeWeights(suffix, shift) differentiates a
%   species, shift half steps away along each axis: weights belong to the nodes at the offsets
%   in the rows of nodes, over the spacing to the power of orders. An empty suffix gives the
%   species itself. A species between two nodes is the mean of its values at them.
%
%   visualpdeResearch.nodeWeights(suffix, shift, true) instead gives the offsets in half steps
%   at which to evaluate an expression, with no means.

arguments
    suffix (1,1) string
    shift (1,:) double
    between (1,1) logical = false
end

axisNames = ["x" "y"];
kinds = dictionary(["" "f" "b" "f2" "b2"], ...
    {[-1 -1; 1 1], [0 -1; 2 1], [-2 -1; 0 1], [0 -1.5; 2 2; 4 -0.5], [-4 0.5; -2 -2; 0 1.5]});
at = shift;
weights = 1;
orders = zeros(1, 2);
for part = regexp(suffix, "[xy](?:[fb]2?)?", "match")
    letters = char(part);
    d = find(letters(1) == axisNames);
    orders(d) = orders(d) + 1;
    difference = kinds{string(letters(2:end))};
    count = numel(weights);
    at = repelem(at, size(difference, 1), 1);
    at(:, d) = at(:, d) + repmat(difference(:, 1), count, 1);
    weights = repelem(weights, size(difference, 1), 1) .* repmat(difference(:, 2), count, 1);
    [at, weights] = combined(at, weights);
end
if between
    nodes = at;
    return
end
for d = 1:2
    % An odd offset lies between two nodes.
    at = [at; at]; %#ok<AGROW>
    half = size(at, 1) / 2;
    at(1:half, d) = floor(at(1:half, d) / 2);
    at(half + 1:end, d) = ceil(at(half + 1:end, d) / 2);
    weights = [weights; weights] / 2;
end
[nodes, weights] = combined(at, weights);
end

function [at, weights] = combined(at, weights)
% Add up the weights at the same offset, leaving out those that cancel.
[at, ~, which] = unique(at, "rows");
weights = accumarray(which, weights);
kept = abs(weights) > 1e-12;
at = at(kept, :);
weights = weights(kept);
end
