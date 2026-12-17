function prob = problem(spec)
%PROBLEM The mathematical problem described by a spec, with no numerical choices.
%   prob = visualpdeResearch.problem(spec) takes a spec from loadSpec and refuses one that
%   uses web-only features. prob has fields spec, speciesNames and dimension. The pipeline
%   follows docs/decisions/0001-api-shape.md:
%
%       spec = visualpdeResearch.loadSpec("problem.json");
%       prob = visualpdeResearch.problem(spec);
%       ode  = visualpdeResearch.discretise(prob, 0.5);
%       sol  = visualpdeResearch.solve(ode, method="BDF", tEnd=100);
arguments
    spec (1,1) struct
end
if isfield(spec, "features") && ~isempty(spec.features)
    error("visualpdeResearch:notImplemented", ...
        "Spec uses features not yet supported: %s", strjoin(string(spec.features), ", "));
end
prob = struct("spec", spec, "speciesNames", string({spec.species.name}), ...
    "dimension", spec.domain.dimension);
end
