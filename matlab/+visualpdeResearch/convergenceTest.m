function result = convergenceTest(prob, spacings, options)
%CONVERGENCETEST Solve a problem at a sequence of spacings and compare the solutions.
%   result = visualpdeResearch.convergenceTest(prob) solves at the spacing of the grid
%   discretise would use, then half and a quarter of it (docs/decisions/0007). On the vertex
%   grid that is the grid's largest spacing, so that halving it halves every step. The web
%   grid keeps the spec's spacing exactly, which is used instead, because measuring it from
%   the nodes can round it up, and then floor(L/h) loses a cell when it is refined.
%
%   result = visualpdeResearch.convergenceTest(prob, spacings) uses the given decreasing
%   spacings, at least two. Name-value options are gridType and space (as for discretise) and method,
%   tEnd, rtol, atol and dt (as for solve). A fixed-step scheme's dt applies at the first
%   spacing and is scaled by the square of the spacing after that, which keeps it stable.
%
%   result has fields spacings (each grid's spacing, the largest if its sides differ),
%   solutions (a cell array), and differences and orders (structs with a field per species).
%   Each solution at the final time is interpolated onto the coarsest grid, so the grids
%   needn't nest: linearly, or by evaluating its Fourier series in spectral space. differences holds the largest difference between successive
%   solutions there, and orders the observed order of convergence from successive
%   differences, log(d(k)/d(k+1)) / log(h(k)/h(k+1)), which assumes the spacings shrink by
%   a constant ratio. rmsDifferences and rmsOrders do the same with the root mean square of
%   the differences over the coarsest grid's nodes in place of the largest.

arguments
    prob (1,1) struct
    spacings double = []
    options.gridType (1,1) string = "vertex"
    options.space (1,1) string = "finiteDifference"
    options.method string {mustBeScalarOrEmpty} = string.empty
    options.tEnd double {mustBeScalarOrEmpty} = []
    options.rtol double {mustBeScalarOrEmpty} = []
    options.atol double {mustBeScalarOrEmpty} = []
    options.dt double {mustBeScalarOrEmpty} = []
end

if isempty(spacings)
    ode = visualpdeResearch.discretise(prob, [], gridType=options.gridType);
    h = max(ode.grid.spacing);
    spec = prob.spec;
    if options.gridType == "web" && isfield(spec, "discretisation") && isfield(spec.discretisation, "spacing")
        h = spec.discretisation.spacing;
    end
    spacings = [h h / 2 h / 4];
end
spacings = spacings(:)';
if numel(spacings) < 2 || any(spacings <= 0) || any(diff(spacings) >= 0)
    error("visualpdeResearch:convergence", ...
        "Spacings must be positive and decreasing, at least two: %s", mat2str(spacings));
end
solutions = cell(1, numel(spacings));
for k = 1:numel(spacings)
    dt = options.dt;
    if k > 1 && isfield(solutions{1}.options, "dt")
        dt = solutions{1}.options.dt * (spacings(k) / spacings(1))^2;
    end
    ode = visualpdeResearch.discretise( ...
        prob, spacings(k), gridType=options.gridType, space=options.space);
    if ~isempty(ode.noise)
        error("visualpdeResearch:convergence", ...
            "White noise differs on every grid, so its solutions don't converge.");
    end
    solutions{k} = visualpdeResearch.solve(ode, method=options.method, tEnd=options.tEnd, ...
        rtol=options.rtol, atol=options.atol, dt=dt);
end
result = visualpdeResearch.compareSolutions(prob, solutions);
end
