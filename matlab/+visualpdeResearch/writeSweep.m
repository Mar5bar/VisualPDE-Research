function writeSweep(directory, specFile, samples, quantities, options)
%WRITESWEEP Write the files that define a sweep, for sweep to solve.
%   visualpdeResearch.writeSweep(directory, specFile, samples, quantities) sets up a sweep of
%   the problem in specFile. samples comes from gridSamples, and quantities is a struct with a
%   field per quantity, each a struct with an expression and how to reduce it over the domain
%   ("mean", "integral", "max", "min" or "std").
%
%   visualpdeResearch.writeSweep(..., options) gives the numerical choices for every run, as a
%   struct with the fields of run.json (docs/decisions/0005-run-directory.md).
arguments
    directory (1,1) string
    specFile (1,1) string {mustBeFile}
    samples (1,1) struct
    quantities (1,1) struct
    options (1,1) struct = struct()
end
if ~isfolder(directory)
    mkdir(directory);
end
% Cells, because jsonencode would flatten a list of one element, or a table of one row.
rows = cellfun(@num2cell, num2cell(samples.samples, 2), UniformOutput=false);
definition = struct();
definition.parameters = cellstr(samples.parameters);
definition.samples = rows;
definition.design = samples.design;
definition.design.shape = num2cell(samples.design.shape);
definition.quantities = quantities;
if isfield(options, "outputTimes")
    options.outputTimes = num2cell(options.outputTimes);
end
writelines(jsonencode(definition), fullfile(directory, "sweep.json"));
writelines(jsonencode(options), fullfile(directory, "run.json"));
copyfile(specFile, fullfile(directory, "spec.json"));
end
