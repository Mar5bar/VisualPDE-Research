function result = readSweep(directory)
%READSWEEP Read the results of a sweep solved by any backend.
%   result = visualpdeResearch.readSweep(directory) returns a struct with the parameters'
%   names, the samples (a row per run), their design, the output times t and quantities (a
%   struct), both with a row per run and a column per time, and errors, which says what went
%   wrong in each run and is "" for those that finished. A failed run's quantities are NaN.
arguments
    directory (1,1) string
end
definition = visualpdeResearch.sweepDefinition(directory);
results = fullfile(directory, "quantities.h5");
quantities = struct();
for name = string(fieldnames(definition.quantities))'
    quantities.(name) = h5read(results, "/quantities/" + name)';
end
total = size(definition.samples, 1);
errors = strings(1, total);
for k = 1:total
    path = fullfile(directory, "runs", compose("%04d", k), "status.json");
    status = struct("state", "missing");
    if isfile(path)
        status = jsondecode(fileread(path));
    end
    if isfield(status, "error")
        errors(k) = status.error;
    elseif status.state ~= "done"
        errors(k) = "The run didn't finish";
    end
end
result = struct("parameters", definition.parameters, "samples", definition.samples, ...
    "design", definition.design, "t", h5read(results, "/t")', "quantities", quantities, ...
    "errors", errors);
end
