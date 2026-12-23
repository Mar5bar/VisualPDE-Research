function [Y, dt] = symplectic(ode, times, dt)
%SYMPLECTIC Integrate with a fourth-order symplectic method (docs/decisions/0016).
%   [Y, dt] = visualpdeResearch.symplectic(ode, times, dt) returns the unknowns at each of the
%   times, one column each. solve calls it for the method "symplectic". The time between outputs
%   is divided into equal steps of at most dt. If dt is empty, it is the time in which the
%   model's fastest oscillation turns by one radian.

groups = ode.separate();
if isempty(dt) && ode.usesDt
    error("visualpdeResearch:solve", ...
        "symplectic can't choose the time step of equations that use it: pass dt.");
end
if isempty(dt)
    dt = resolvingStep(ode, groups, times(end) - ode.t0);
end
% The method S6 of Blanes and Moan (2002, J. Comput. Appl. Math. 142, 313-330), as steps of the
% first group of species (drift) between those of the second (kick).
drift = [0.0792036964311957 0.353172906049774 -0.0420650803577195];
drift = [drift 1 - 2 * sum(drift) flip(drift)];
kick = [0.209515106613362 -0.143851773179818];
kick = [kick 0.5 - sum(kick) 0.5 - sum(kick) flip(kick)];
% Each group's rates depend on time as if it moved with the other group.
drifted = cumsum(drift);
kicked = cumsum(kick);
[first, second] = deal(groups.nodes);
t = ode.t0;
y = ode.y0;
Y = zeros(numel(y), numel(times));
for k = 1:numel(times)
    gap = times(k) - t;
    steps = 0;
    if gap > 1e-12 * max(1, abs(times(k)))
        steps = ceil(gap / dt - 1e-9);
    end
    h = gap / max(steps, 1);
    rate = ode.rhs(t, y, [], groups(1).species, h);
    for step = 1:steps
        start = t + (step - 1) * h;
        for s = 1:numel(kick)
            y(first) = y(first) + drift(s) * h * rate;
            y(second) = y(second) + ...
                kick(s) * h * ode.rhs(start + drifted(s) * h, y, [], groups(2).species, h);
            rate = ode.rhs(start + kicked(s) * h, y, [], groups(1).species, h);
        end
        % The next step starts with these rates, as the second group has stopped changing.
        y(first) = y(first) + drift(end) * h * rate;
        if ~all(isfinite(y))
            error("visualpdeResearch:solve", ...
                "symplectic blew up at t = %g: dt = %g may be too large to be stable.", ...
                start + h, dt);
        end
    end
    t = times(k);
    Y(:, k) = y;
end
end

function dt = resolvingStep(ode, groups, span)
% Near the initial state, u' = Av and v' = Bu for the two groups, so the fastest frequency is the
% root of the largest eigenvalue of BA, found by the power method.
v = sin((1:numel(groups(2).nodes))'.^2);
dt = span;
for k = 1:50
    v = change(ode, groups(2), groups(1), change(ode, groups(1), groups(2), v / max(abs(v))));
    growth = max(abs(v));
    if ~isfinite(growth)
        error("visualpdeResearch:solve", ...
            "The symplectic method can't choose a time step here: pass dt.");
    end
    if growth == 0
        dt = span;
        return
    end
    dt = min(span, 1 / sqrt(growth));
end
end

function rates = change(ode, to, of, direction)
% Differentiate the rates of one group along a change in the other.
largest = max(abs(direction));
if largest == 0
    rates = zeros(numel(to.nodes), 1);
    return
end
step = 1e-6 * max([1; abs(ode.y0)]) / largest;
moved = ode.y0;
moved(of.nodes) = moved(of.nodes) + step * direction;
rates = (ode.rhs(ode.t0, moved, [], to.species) - ode.rhs(ode.t0, ode.y0, [], to.species)) / step;
end
