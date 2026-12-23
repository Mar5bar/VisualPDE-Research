function samples = gridSamples(parameters, values)
%GRIDSAMPLES Every combination of some parameters' values.
%   samples = visualpdeResearch.gridSamples(["D" "a"], {[0.1 0.2], [1 2 3]}) returns the
%   parameters, samples (a row per run) and design for writeSweep. The last parameter varies
%   fastest. "random.seed" is the random seed.
arguments
    parameters (1,:) string
    values (1,:) cell
end
n = numel(parameters);
if n ~= numel(values)
    error("visualpdeResearch:sweep", "Give a set of values for each of the %d parameters, not %d.", ...
        n, numel(values));
end
table = values{1}(:); % ndgrid of one vector would be square
if n > 1
    columns = cell(1, n);
    [columns{n:-1:1}] = ndgrid(values{n:-1:1});
    columns = cellfun(@(c) c(:), columns, UniformOutput=false);
    table = [columns{:}];
end
samples = struct("parameters", parameters, "samples", table, ...
    "design", struct("type", "grid", "shape", cellfun(@numel, values)));
end
