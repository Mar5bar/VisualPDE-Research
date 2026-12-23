function definition = sweepDefinition(directory)
%SWEEPDEFINITION The parameters, samples (a row per run), design and quantities of a sweep.
arguments
    directory (1,1) string
end
definition = jsondecode(fileread(fullfile(directory, "sweep.json"), "Encoding", "UTF-8"));
definition.parameters = reshape(string(definition.parameters), 1, []);
if size(definition.samples, 2) ~= numel(definition.parameters) || isempty(definition.samples)
    error("visualpdeResearch:sweep", "Each sample needs a value for each of %s.", ...
        strjoin(definition.parameters, ", "));
end
end
