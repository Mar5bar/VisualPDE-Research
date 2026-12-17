function sol = solve(ode, options)
%SOLVE Integrate a semi-discretised problem in time.
%   sol = visualpdeResearch.solve(ode) integrates the output of discretise. Each option
%   defaults to the spec's hint (solver, time), then to the default below:
%
%     method       "BDF" (the default; ode15s in its BDF mode), "RK45" (ode45) or
%                  "forwardEuler" (as on the web), which mean the same in every backend
%                  (docs/decisions/0005-run-directory.md), or the name of another MATLAB
%                  ODE solver such as "ode23t".
%     tEnd         The end time. Required if the spec's time.end is null.
%     outputTimes  The times at which to record the solution, increasing and within the time
%                  span: the spec's outputTimes, or 101 equally spaced times if there are
%                  none or tEnd is given.
%     rtol, atol   Tolerances for adaptive methods (1e-6 and 1e-9).
%     dt           The time step for forward Euler: the spec's solver.dt, then the step the
%                  web used (provenance.web.dt).
%
%   sol has fields t, grid, fields (each species' field with time along the last dimension)
%   and options (the numerical choices that were used).

arguments
    ode (1,1) struct
    options.method string {mustBeScalarOrEmpty} = string.empty
    options.tEnd double {mustBeScalarOrEmpty} = []
    options.outputTimes double = []
    options.rtol double {mustBeScalarOrEmpty} = []
    options.atol double {mustBeScalarOrEmpty} = []
    options.dt double {mustBeScalarOrEmpty} = []
end

spec = ode.problem.spec;
hints = struct();
if isfield(spec, "solver")
    hints = spec.solver;
end
method = string(firstOf(options.method, hint(hints, "method"), "BDF"));
times = options.outputTimes;
if isempty(times) && isempty(options.tEnd) && isfield(spec, "time") && isfield(spec.time, "outputTimes")
    times = spec.time.outputTimes;
end
tEnd = firstOf(options.tEnd, ode.tEnd);
if isempty(tEnd)
    error("visualpdeResearch:solve", "The spec's time.end is null (open-ended), so pass tEnd.");
end
if isempty(times)
    times = linspace(ode.t0, tEnd, 101);
end
times = times(:)';
if any(diff(times) < 0) || times(1) < ode.t0 || times(end) > tEnd
    error("visualpdeResearch:solve", "Output times must increase within [%g, %g], not %s.", ...
        ode.t0, tEnd, mat2str(times));
end

used = struct("method", method, "spacing", ode.grid.spacing);
if method == "forwardEuler"
    webDt = [];
    if isfield(spec, "provenance") && isfield(spec.provenance, "web") && isfield(spec.provenance.web, "dt")
        webDt = spec.provenance.web.dt;
    end
    dt = firstOf(options.dt, hint(hints, "dt"), webDt);
    if isempty(dt)
        error("visualpdeResearch:solve", "forwardEuler needs a time step: pass dt.");
    end
    used.dt = dt;
    Y = forwardEuler(ode, times, dt);
else
    used.rtol = firstOf(options.rtol, hint(hints, "rtol"), 1e-6);
    used.atol = firstOf(options.atol, hint(hints, "atol"), 1e-9);
    opts = odeset("RelTol", used.rtol, "AbsTol", used.atol, "JPattern", ode.jacSparsity);
    if method == "BDF"
        integrator = @ode15s;
        opts = odeset(opts, "BDF", "on");
    elseif method == "RK45"
        integrator = @ode45;
    elseif any(method == ["ode15s" "ode23s" "ode23t" "ode23tb" "ode45" "ode23" "ode113"])
        integrator = str2func(method);
    else
        error("visualpdeResearch:solve", "Unknown method %s.", method);
    end
    result = integrator(ode.rhs, [ode.t0 tEnd], ode.y0, opts);
    if result.x(end) < tEnd
        error("visualpdeResearch:solve", "%s failed at t = %g.", method, result.x(end));
    end
    Y = deval(result, times);
end

fields = struct();
names = ode.problem.speciesNames;
frames = cell(1, numel(times));
for k = 1:numel(times)
    frames{k} = ode.fields(times(k), Y(:, k));
end
frames = [frames{:}];
for name = names
    fields.(name) = cat(ode.grid.dimension + 1, frames.(name));
end
sol = struct("t", times, "grid", ode.grid, "fields", fields, "options", used);
end

function Y = forwardEuler(ode, times, dt)
t = ode.t0;
y = ode.y0;
Y = zeros(numel(y), numel(times));
for k = 1:numel(times)
    target = times(k);
    % Shorten the last step before each output time to land on it exactly.
    while target - t > 1e-12 * max(1, abs(target))
        step = min(dt, target - t);
        y = y + step * ode.rhs(t, y);
        t = t + step;
    end
    Y(:, k) = y;
end
end

function value = hint(hints, name)
value = [];
if isfield(hints, name)
    value = hints.(name);
end
end

function value = firstOf(varargin)
% The first argument that isn't empty.
value = [];
for k = 1:numel(varargin)
    if ~isempty(varargin{k})
        value = varargin{k};
        return
    end
end
end
