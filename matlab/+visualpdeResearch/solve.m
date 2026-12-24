function sol = solve(ode, options)
%SOLVE Integrate a semi-discretised problem in time.
%   sol = visualpdeResearch.solve(ode) integrates the output of discretise. Each option
%   defaults to the spec's hint (solver, time), then to the default below:
%
%     method       "RK45" (the default, ode45; docs/decisions/0008), "BDF" (ode15s in its
%                  BDF mode), or one of
%                  the browser's fixed-step schemes "forwardEuler", "adamsBashforth2",
%                  "midpoint" and "rungeKutta4", or the exponential integrator "ETDRK4", for
%                  constant diffusion on boxes, or "symplectic", which takes fixed steps, for
%                  models that conserve an energy. These mean the same in every backend
%                  (docs/decisions/0005-run-directory.md, 0007, 0013 and 0016), or the name of another
%                  MATLAB ODE solver such as "ode23t". A problem with a mask that changes in
%                  time needs a fixed-step scheme, and one with white noise needs
%                  "forwardEuler"; they default to it (docs/decisions/0011). One whose
%                  equations use the time step dt needs a fixed-step scheme or "symplectic",
%                  and defaults to "rungeKutta4" (docs/decisions/0018).
%     tEnd         The end time. Required if the spec's time.end is null.
%     outputTimes  The times at which to record the solution, increasing and within the time
%                  span: the spec's outputTimes, or 101 equally spaced times if there are
%                  none or tEnd is given.
%     rtol, atol   Tolerances for adaptive methods (1e-6 and 1e-9).
%     dt           The time step for the fixed-step schemes: the spec's solver.dt, then the
%                  step the web used (provenance.web.dt). A step is shortened to land on
%                  each output time. The symplectic method instead divides the time between
%                  outputs into equal steps of at most dt, and by default chooses it from the
%                  model's fastest oscillation.
%
%     quantities   Numbers to compute at every output time: a struct with a field per quantity,
%                  each a struct with an expression and how to reduce it over the domain
%                  ("mean", "integral", "max", "min" or "std").
%
%   sol has fields t, grid, fields (each species' field with time along the last dimension)
%   options (the numerical choices that were used) and quantities (the values of each).

arguments
    ode (1,1) struct
    options.method string {mustBeScalarOrEmpty} = string.empty
    options.tEnd double {mustBeScalarOrEmpty} = []
    options.outputTimes double = []
    options.rtol double {mustBeScalarOrEmpty} = []
    options.atol double {mustBeScalarOrEmpty} = []
    options.dt double {mustBeScalarOrEmpty} = []
    options.quantities (1,1) struct = struct()
end

spec = ode.problem.spec;
hints = struct();
if isfield(spec, "solver")
    hints = spec.solver;
end
fixedSteps = ["forwardEuler" "adamsBashforth2" "midpoint" "rungeKutta4"];
default = "RK45";
if ~isempty(ode.noise) || ~isempty(ode.settle)
    default = "forwardEuler";
elseif ode.usesDt
    default = "rungeKutta4";
end
method = string(firstOf(options.method, hint(hints, "method"), default));
if ~isempty(ode.noise) && method ~= "forwardEuler"
    error("visualpdeResearch:solve", "White noise needs the method forwardEuler, not %s.", method);
end
if ~isempty(ode.settle) && ~any(method == fixedSteps)
    error("visualpdeResearch:solve", ...
        "A mask that changes in time needs a fixed-step method (%s), not %s.", ...
        strjoin(fixedSteps, ", "), method);
end
if ode.usesDt && ~any(method == [fixedSteps "symplectic"])
    error("visualpdeResearch:solve", ...
        "The equations use the time step dt, so they need a method with fixed steps (%s), not %s.", ...
        strjoin([fixedSteps "symplectic"], ", "), method);
end
times = options.outputTimes;
if isempty(times) && isempty(options.tEnd) && isfield(spec, "time") && isfield(spec.time, "outputTimes")
    times = spec.time.outputTimes;
end
if ode.space == "spectral" && method == "BDF"
    error("visualpdeResearch:solve", "BDF is too slow in spectral space: use ETDRK4 or RK45.");
end
tEnd = firstOf(options.tEnd, ode.tEnd);
if isempty(tEnd)
    error("visualpdeResearch:solve", "The spec's time.end is null (open-ended), so pass tEnd.");
end
if isempty(times)
    times = linspace(ode.t0, tEnd, 101);
end
times = times(:)';
if any(diff(times) <= 0) || times(1) < ode.t0 || times(end) > tEnd
    error("visualpdeResearch:solve", "Output times must increase within [%g, %g], not %s.", ...
        ode.t0, tEnd, mat2str(times));
end

% Compiled first, so that a mistake in one is found before the solve.
measures = struct();
for name = string(fieldnames(options.quantities))'
    q = options.quantities.(name);
    measures.(name) = ode.quantity(string(q.expression), string(q.reduce));
end
used = struct("method", method, "gridType", ode.gridType, "space", ode.space, ...
    "spacing", ode.grid.spacing);
if any(method == fixedSteps)
    webDt = [];
    if isfield(spec, "provenance") && isfield(spec.provenance, "web") && isfield(spec.provenance.web, "dt")
        webDt = spec.provenance.web.dt;
    end
    dt = firstOf(options.dt, hint(hints, "dt"), webDt);
    if isempty(dt)
        error("visualpdeResearch:solve", "%s needs a time step: pass dt.", method);
    end
    used.dt = dt;
    Y = fixedStep(ode, times, dt, method);
elseif method == "symplectic"
    [Y, used.dt] = visualpdeResearch.symplectic(ode, times, firstOf(options.dt, hint(hints, "dt")));
else
    used.rtol = firstOf(options.rtol, hint(hints, "rtol"), 1e-6);
    used.atol = firstOf(options.atol, hint(hints, "atol"), 1e-9);
    if method == "ETDRK4"
        Y = visualpdeResearch.exponential(ode, times, used.rtol, used.atol);
    else
        Y = adaptive(ode, times, tEnd, method, used);
    end
end
dt = [];
if isfield(used, "dt")
    dt = used.dt;
end
fields = struct();
names = ode.problem.speciesNames;
frames = cell(1, numel(times));
for k = 1:numel(times)
    frames{k} = ode.fields(times(k), Y(:, k), dt);
end
frames = [frames{:}];
for name = names
    fields.(name) = cat(ode.grid.dimension + 1, frames.(name));
end
quantities = struct();
for name = string(fieldnames(measures))'
    quantities.(name) = arrayfun(@(k) measures.(name)(times(k), Y(:, k), dt), 1:numel(times));
end
sol = struct("t", times, "grid", ode.grid, "fields", fields, "options", used, ...
    "quantities", quantities);
end

function Y = adaptive(ode, times, tEnd, method, used)
opts = odeset("RelTol", used.rtol, "AbsTol", used.atol);
if any(method == ["BDF" "ode15s" "ode23s" "ode23t" "ode23tb"])
    opts = odeset(opts, "JPattern", ode.jacSparsity());
end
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
% Given three times or more, the integrators interpolate the solution at them as they go. They
% would otherwise keep every step, which takes far more memory.
wanted = unique([ode.t0 times (ode.t0 + tEnd) / 2 tEnd]);
[reached, Y] = integrator(ode.rhs, wanted, ode.y0, opts);
if reached(end) < tEnd
    error("visualpdeResearch:solve", "%s failed after t = %g.", method, reached(end));
end
Y = Y(ismember(wanted, times), :).';
end

function Y = fixedStep(ode, times, dt, scheme)
if ~isempty(ode.noise)
    draw = ode.noise();
end
t = ode.t0;
y = ode.y0;
previous = {}; % AB2's slope and step from the last step
Y = zeros(numel(y), numel(times));
for k = 1:numel(times)
    target = times(k);
    % Shorten the last step before each output time to land on it exactly.
    while target - t > 1e-12 * max(1, abs(target))
        h = min(dt, target - t);
        f = @(t, y) ode.rhs(t, y, [], [], h);
        if isempty(ode.noise)
            k1 = f(t, y);
        else
            k1 = ode.rhs(t, y, draw(h), [], h);
        end
        switch scheme
            case "forwardEuler"
                y = y + h * k1;
            case "adamsBashforth2"
                % Variable-step AB2. For the first step, the browser takes the missing slope
                % at t - h from the initial state.
                if isempty(previous)
                    previous = {f(t - h, y), h};
                end
                r = h / (2 * previous{2});
                y = y + h * ((1 + r) * k1 - r * previous{1});
                previous = {k1, h};
            case "midpoint"
                y = y + h * f(t + h / 2, y + h / 2 * k1);
            case "rungeKutta4"
                k2 = f(t + h / 2, y + h / 2 * k1);
                k3 = f(t + h / 2, y + h / 2 * k2);
                k4 = f(t + h, y + h * k3);
                y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        end
        t = t + h;
        if ~isempty(ode.settle)
            y = ode.settle(t, y);
        end
        if ~all(isfinite(y))
            error("visualpdeResearch:solve", "%s blew up at t = %g: dt = %g may be too large to be stable.", ...
                scheme, t, dt);
        end
    end
    t = target; % so that rounding doesn't build up over many steps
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
