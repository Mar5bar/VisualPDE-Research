function run(directory)
%RUN Solve the problem in a run directory and write the results there.
%   visualpdeResearch.run(directory) reads spec.json and run.json (optional), and writes
%   status.json, progress.jsonl and, on success, result.h5, as
%   docs/decisions/0005-run-directory.md describes. If the run fails, the error is recorded
%   in status.json and then rethrown.
%
%   From a shell:
%       matlab -batch "addpath('<repo>/matlab'); visualpdeResearch.run('<dir>')"

arguments
    directory (1,1) string
end

for stale = ["progress.jsonl" "result.h5"]
    if isfile(fullfile(directory, stale))
        delete(fullfile(directory, stale));
    end
end
writeJson(fullfile(directory, "status.json"), struct("state", "running"));
try
    solveIn(directory);
catch err
    % Record the failure for whoever started the run, then let it propagate.
    message = string(err.message);
    if ~isempty(err.identifier)
        message = err.identifier + ": " + message;
    end
    writeJson(fullfile(directory, "status.json"), struct("state", "failed", "error", message));
    rethrow(err);
end
writeJson(fullfile(directory, "status.json"), struct("state", "done"));
end

function solveIn(directory)
start = tic;
spec = visualpdeResearch.loadSpec(fullfile(directory, "spec.json"));
options = readOptions(fullfile(directory, "run.json"));
spec = withValues(spec, options);
spacing = [];
if isfield(options, "spacing")
    spacing = options.spacing;
end
gridType = "vertex";
if isfield(options, "gridType")
    gridType = options.gridType;
end
space = "finiteDifference";
if isfield(options, "space")
    space = options.space;
end
ode = visualpdeResearch.discretise( ...
    visualpdeResearch.problem(spec), spacing, gridType=gridType, space=space);
% The log (log.txt in the hub) says what is being solved, and then how it went.
modelTitle = "the untitled model";
if isfield(spec, "title")
    modelTitle = string(spec.title);
end
nodes = strjoin(string(cellfun(@numel, ode.grid.axes)), " x ");
fprintf("Solving %s on a grid of %s nodes, with the MATLAB backend %s.\n", ...
    modelTitle, nodes, backendVersion());
tEnd = ode.tEnd;
if isfield(options, "tEnd")
    tEnd = options.tEnd;
end
progressPath = fullfile(directory, "progress.jsonl");
furthest = ode.t0;
lastReport = -Inf;
rhs = ode.rhs;
ode.rhs = @watched;
args = {};
for name = ["method" "tEnd" "outputTimes" "rtol" "atol" "dt" "quantities"]
    if isfield(options, name)
        args = [args {name, options.(name)}]; %#ok<AGROW>
    end
end
sol = visualpdeResearch.solve(ode, args{:});
report(sol.t(end), true);
wallTime = toc(start);
fprintf("Solved from t = %g to %g in %.1f s, with %s.\n", ...
    sol.t(1), sol.t(end), wallTime, describe(sol.options));
finalOnly = isfield(options, "fields") && options.fields == "final";
writeResult(fullfile(directory, "result.h5"), sol, spec.specVersion, wallTime, finalOnly);

    function dydt = watched(t, varargin)
        report(t, false);
        dydt = rhs(t, varargin{:});
    end

    function report(t, force)
        % Append the furthest time reached, at most every quarter of a second.
        furthest = max(furthest, t);
        elapsed = toc(start);
        if ~force && elapsed - lastReport < 0.25
            return
        end
        lastReport = elapsed;
        fraction = NaN; % jsonencode writes NaN as null
        if ~isempty(tEnd) && tEnd > ode.t0
            fraction = min(1, (furthest - ode.t0) / (tEnd - ode.t0));
        end
        line = jsonencode(struct("t", furthest, "fraction", fraction, "wallTime", elapsed));
        fid = fopen(progressPath, "a");
        fprintf(fid, "%s\n", line);
        fclose(fid);
    end
end

function options = readOptions(path)
options = struct();
if ~isfile(path)
    return
end
options = jsondecode(fileread(path, "Encoding", "UTF-8"));
% null, or an empty list, means absent: jsondecode cannot tell them apart.
for name = string(fieldnames(options))'
    if isempty(options.(name))
        options = rmfield(options, name);
    end
end
allowed = ["backend" "spacing" "gridType" "space" "method" "tEnd" "outputTimes" "rtol" "atol" "dt" ...
    "parameters" "seed" "quantities" "fields"];
unknown = setdiff(string(fieldnames(options)), allowed);
if ~isempty(unknown)
    error("visualpdeResearch:run", "Unknown run.json options %s; expected %s.", ...
        strjoin(unknown, ", "), strjoin(allowed, ", "));
end
if isfield(options, "fields") && ~any(options.fields == ["all" "final"])
    error("visualpdeResearch:run", "fields must be all or final, not %s.", options.fields);
end
if isfield(options, "quantities")
    visualpdeResearch.checkQuantities(options.quantities);
end
end

function spec = withValues(spec, options)
% The spec with other values for some parameters and the random seed.
if isfield(options, "parameters")
    for name = string(fieldnames(options.parameters))'
        if ~isfield(spec, "parameters") || ~isfield(spec.parameters, name)
            error("visualpdeResearch:run", "The spec has no parameter %s.", name);
        end
        % string() would keep only five significant digits.
        spec.parameters.(name).value = sprintf("%.17g", options.parameters.(name));
    end
end
if isfield(options, "seed")
    spec.random = struct("seed", options.seed);
end
end

function writeResult(path, sol, specVersion, wallTime, finalOnly)
% Write beside the target and rename, so that readers never see a partial file. MATLAB is
% column-major, so a field of size [nx ny nt] reads as [nt ny nx] in row-major readers.
partial = path + ".part";
if isfile(partial)
    delete(partial);
end
kept = 1:numel(sol.t);
if finalOnly
    kept = numel(sol.t);
end
writeDataset(partial, "/t", sol.t(kept));
axisNames = ["x" "y"];
for d = 1:sol.grid.dimension
    writeDataset(partial, "/" + axisNames(d), sol.grid.axes{d});
end
for name = string(fieldnames(sol.fields))'
    every = repmat({':'}, 1, sol.grid.dimension);
    field = sol.fields.(name)(every{:}, kept);
    % Give the sizes explicitly: MATLAB drops a trailing singleton time dimension.
    h5create(partial, "/species/" + name, [size(field, 1:sol.grid.dimension) numel(kept)]);
    h5write(partial, "/species/" + name, field);
end
quantities = string(fieldnames(sol.quantities))';
if ~isempty(quantities)
    writeDataset(partial, "/quantities/t", sol.t);
end
for name = quantities
    writeDataset(partial, "/quantities/" + name, sol.quantities.(name));
end
h5writeatt(partial, "/", "specVersion", char(specVersion));
h5writeatt(partial, "/", "backend", 'matlab');
h5writeatt(partial, "/", "backendVersion", char(backendVersion()));
h5writeatt(partial, "/", "wallTime", wallTime);
for name = string(fieldnames(sol.options))'
    value = sol.options.(name);
    if isstring(value)
        value = char(value);
    end
    h5writeatt(partial, "/", name, value);
end
movefile(partial, path, "f");
end

function text = backendVersion()
text = visualpdeResearch.packageVersion() + " (MATLAB " + version + ")";
end

function text = describe(options)
% Describe the numerical choices used, such as "method BDF, spacing 0.5 x 0.5".
parts = strings(0);
for name = string(fieldnames(options))'
    value = options.(name);
    if ~isstring(value)
        value = strjoin(compose("%g", value(:)'), " x ");
    end
    parts(end + 1) = name + " " + value; %#ok<AGROW>
end
text = strjoin(parts, ", ");
end

function writeDataset(path, name, values)
% A one-dimensional dataset, so that row-major readers see a vector too.
h5create(path, name, numel(values));
h5write(path, name, values(:));
end

function writeJson(path, content)
partial = path + ".part";
fid = fopen(partial, "w");
fwrite(fid, jsonencode(content));
fclose(fid);
movefile(partial, path, "f");
end
