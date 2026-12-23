function sweep(directory, options)
%SWEEP Solve every run of a parameter sweep, and collect their quantities.
%   visualpdeResearch.sweep(directory) reads spec.json, run.json (optional) and sweep.json, and
%   writes a run directory per sample in runs, status.json, progress.jsonl and quantities.h5, as
%   docs/decisions/0012-parameter-sweeps.md describes. Runs already done are skipped, and one
%   that fails doesn't stop the others. writeSweep sets up a sweep, and readSweep reads it.
%
%   With the Parallel Computing Toolbox, several runs are solved at once. workers limits how
%   many, and 0 solves them one after another.
arguments
    directory (1,1) string
    options.workers (1,1) double {mustBeNonnegative} = Inf
end
for stale = ["progress.jsonl" "quantities.h5"]
    if isfile(fullfile(directory, stale))
        delete(fullfile(directory, stale));
    end
end
writeText(fullfile(directory, "status.json"), jsonencode(struct("state", "running")));
try
    failed = solveAll(directory, options.workers);
catch err
    % As in run: record the failure, then let it propagate.
    writeText(fullfile(directory, "status.json"), ...
        jsonencode(struct("state", "failed", "error", err.message)));
    rethrow(err);
end
writeText(fullfile(directory, "status.json"), jsonencode(struct("state", "done", "failed", failed)));
end

function failed = solveAll(directory, workers)
start = tic;
spec = visualpdeResearch.loadSpec(fullfile(directory, "spec.json"));
visualpdeResearch.problem(spec);
definition = visualpdeResearch.sweepDefinition(directory);
check(definition, spec);
total = size(definition.samples, 1);
waiting = prepare(directory, definition);
done = total - numel(waiting);
report(directory, done, total, start);
if workers > 0 && canUseParallelPool
    % Progress is reported between batches, each big enough to keep the workers busy.
    batch = max(ceil(total / 50), 2 * maxNumCompThreads);
else
    batch = 1;
    workers = 0;
end
for first = 1:batch:numel(waiting)
    folders = waiting(first:min(first + batch - 1, numel(waiting)));
    parfor (k = 1:numel(folders), workers)
        solveOne(folders(k));
    end
    done = done + numel(folders);
    report(directory, done, total, start);
end
failed = collect(directory, definition);
fprintf("Solved %d of %d samples in %.1f s.\n", total - failed, total, toc(start));
end

function check(definition, spec)
known = "random.seed";
if isfield(spec, "parameters")
    known = [string(fieldnames(spec.parameters))' known];
end
unknown = setdiff(definition.parameters, known);
if ~isempty(unknown)
    error("visualpdeResearch:sweep", "The model has no parameters %s, only %s.", ...
        strjoin(unknown, ", "), strjoin(known, ", "));
end
if isempty(fieldnames(definition.quantities))
    error("visualpdeResearch:sweep", "A sweep needs a quantity to compute from each solution.");
end
visualpdeResearch.checkQuantities(definition.quantities);
end

function waiting = prepare(directory, definition)
% Write each sample's run directory, and return those that aren't already done.
%   The spec is copied as it is, and the values given as options, because decoding and encoding
%   a spec changes its shape.
specText = fileread(fullfile(directory, "spec.json"));
options = struct();
if isfile(fullfile(directory, "run.json"))
    options = jsondecode(fileread(fullfile(directory, "run.json"), "Encoding", "UTF-8"));
end
if isfield(options, "outputTimes")
    options.outputTimes = num2cell(options.outputTimes); % a list even if there is only one
end
options.quantities = definition.quantities;
options.fields = "final";
base = struct();
if isfield(options, "parameters")
    base = options.parameters;
end
waiting = strings(1, 0);
for k = 1:size(definition.samples, 1)
    folder = runFolder(directory, k);
    options.parameters = base;
    for j = 1:numel(definition.parameters)
        if definition.parameters(j) == "random.seed"
            options.seed = definition.samples(k, j);
        else
            options.parameters.(definition.parameters(j)) = definition.samples(k, j);
        end
    end
    text = jsonencode(options);
    if stateOf(folder) == "done" && isequal(fileread(fullfile(folder, "spec.json")), specText) ...
            && isequal(jsondecode(fileread(fullfile(folder, "run.json"))), jsondecode(text))
        continue
    end
    if ~isfolder(folder)
        mkdir(folder);
    end
    if isfile(fullfile(folder, "status.json"))
        delete(fullfile(folder, "status.json"));
    end
    copyfile(fullfile(directory, "spec.json"), fullfile(folder, "spec.json"));
    writeText(fullfile(folder, "run.json"), text);
    waiting(end + 1) = folder; %#ok<AGROW>
end
end

function solveOne(folder)
try
    visualpdeResearch.run(folder);
catch err
    % Any failure is this sample's alone, and run has recorded it.
    fprintf("The run in %s failed: %s\n", folder, err.message);
end
end

function failed = collect(directory, definition)
% Gather every run's quantities into quantities.h5, and return how many failed.
total = size(definition.samples, 1);
names = ["t" string(fieldnames(definition.quantities))'];
found = cell(1, total);
for k = 1:total
    folder = runFolder(directory, k);
    if stateOf(folder) == "done"
        [t, quantities] = visualpdeResearch.readQuantities(fullfile(folder, "result.h5"));
        quantities.t = t;
        found{k} = quantities;
    end
end
solved = find(~cellfun(@isempty, found));
if isempty(solved)
    status = jsondecode(fileread(fullfile(runFolder(directory, 1), "status.json")));
    error("visualpdeResearch:sweep", "Every run failed. The first said: %s", status.error);
end
count = max(cellfun(@(q) numel(q.t), found(solved)));
partial = fullfile(directory, "quantities.h5.part");
if isfile(partial)
    delete(partial);
end
for name = names
    % Row-major readers see [runs, times].
    table = nan(count, total);
    for k = solved
        table(:, k) = found{k}.(name);
    end
    path = "/quantities/" + name;
    if name == "t"
        path = "/t";
    end
    h5create(partial, path, size(table));
    h5write(partial, path, table);
end
movefile(partial, fullfile(directory, "quantities.h5"), "f");
failed = total - numel(solved);
end

function folder = runFolder(directory, k)
folder = fullfile(directory, "runs", compose("%04d", k));
end

function state = stateOf(folder)
state = "";
if isfile(fullfile(folder, "status.json"))
    status = jsondecode(fileread(fullfile(folder, "status.json")));
    state = string(status.state);
end
end

function report(directory, done, total, start)
line = struct("done", done, "total", total, "fraction", done / total, "wallTime", toc(start));
fid = fopen(fullfile(directory, "progress.jsonl"), "a");
fprintf(fid, "%s\n", jsonencode(line));
fclose(fid);
end

function writeText(path, text)
partial = path + ".part";
fid = fopen(partial, "w");
fwrite(fid, text);
fclose(fid);
movefile(partial, path, "f");
end
