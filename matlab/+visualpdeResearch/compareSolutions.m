function result = compareSolutions(solutions)
%COMPARESOLUTIONS Compare solutions of one problem at different spacings.
%   result = visualpdeResearch.compareSolutions(solutions) compares a cell array of solutions,
%   coarsest first, as convergenceTest does, and returns the same fields.
arguments
    solutions (1,:) cell
end
ends = cellfun(@(s) s.t(end), solutions);
if any(abs(ends - ends(1)) > 1e-12 * abs(ends(1)))
    error("visualpdeResearch:convergence", "The solutions end at different times: %s", ...
        mat2str(ends));
end
h = cellfun(@(s) max(s.grid.spacing), solutions);
coarse = solutions{1}.grid;
names = string(fieldnames(solutions{1}.fields))';
differences = struct();
orders = struct();
rmsDifferences = struct();
rmsOrders = struct();
for name = names
    finals = cellfun(@(s) interpolate(s.grid, final(s, name), coarse), solutions, ...
        "UniformOutput", false);
    [d, r] = deal(zeros(1, numel(solutions) - 1));
    for k = 1:numel(d)
        change = finals{k} - finals{k + 1};
        d(k) = max(abs(change), [], "all");
        r(k) = sqrt(mean(change .^ 2, "all"));
    end
    differences.(name) = d;
    orders.(name) = observedOrders(d, h);
    rmsDifferences.(name) = r;
    rmsOrders.(name) = observedOrders(r, h);
end
result = struct("spacings", h, "solutions", {solutions}, "differences", differences, ...
    "orders", orders, "rmsDifferences", rmsDifferences, "rmsOrders", rmsOrders);
end

function p = observedOrders(d, h)
% A difference of zero (an exact solution) gives an infinite or undefined order.
p = log(d(1:end - 1) ./ d(2:end)) ./ log(h(1:end - 2) ./ h(2:end - 1));
end

function values = final(sol, name)
field = sol.fields.(name);
if sol.grid.dimension == 1
    values = field(:, end);
else
    values = field(:, :, end);
end
end

function values = interpolate(source, values, target)
% Linearly interpolated (or extrapolated) onto target's nodes.
interpolant = griddedInterpolant(source.axes, values, "linear", "linear");
values = interpolant(target.axes);
end
