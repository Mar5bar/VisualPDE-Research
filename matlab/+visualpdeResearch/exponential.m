function Y = exponential(ode, times, rtol, atol)
%EXPONENTIAL Integrate with ETDRK4 (Cox and Matthews, 2002), in the modes of the diffusion.
%   Y = visualpdeResearch.exponential(ode, times, rtol, atol) returns the unknowns at each of
%   the times, one column each. solve calls it for the method "ETDRK4" (docs/decisions/0013).
%
%   Each step is compared with two of half the length. Steps are the time between outputs
%   divided by a power of two, so that they land on the outputs and few lengths need
%   coefficients.

linear = ode.linear();
known = {}; % the latest step lengths and their coefficients
t = ode.t0;
y = ode.y0;
v = linear.toModes(y);
scale = atol + rtol * abs(y);
slope = sizeOf(ode.rhs(t, y), scale);
% The usual first step: one that changes the solution by a hundredth.
h = times(end) - t;
if slope > 0
    h = max(0.01 * sizeOf(y, scale) / slope, 1e-6 * h);
end
Y = zeros(numel(y), numel(times));
for k = 1:numel(times)
    start = t;
    gap = times(k) - t;
    if gap <= 1e-12 * max(1, abs(times(k)))
        Y(:, k) = y;
        continue
    end
    level = max(0, ceil(log2(gap / h)));
    done = 0; % steps of length gap / 2^level taken since the last output
    while done < 2^level
        h = gap / 2^level;
        t = start + done * h;
        n1 = rest(t, v);
        whole = step(t, v, h, n1);
        half = step(t, v, h / 2, n1);
        half = step(t + h / 2, half, h / 2, rest(t + h / 2, half));
        proposed = linear.fromModes(half);
        scale = atol + rtol * max(abs(y), abs(proposed));
        err = sizeOf(proposed - linear.fromModes(whole), scale) / 15;
        if ~(err <= 1) % or it isn't finite
            level = level + 1;
            done = 2 * done;
            if gap / 2^level < 1e-14 * max(abs(t), gap)
                error("visualpdeResearch:solve", ...
                    "ETDRK4 failed at t = %g: its steps became too small.", t);
            end
            continue
        end
        v = half;
        y = proposed;
        done = done + 1;
        % Twice the step makes about 32 times the error.
        if err < 1 / 64 && (level == 0 || mod(done, 2) == 0)
            h = 2 * h;
            if level > 0
                level = level - 1;
                done = done / 2;
            end
        end
    end
    t = times(k);
    Y(:, k) = y;
end

    function r = rest(t, v)
        % Everything but the linear part.
        r = linear.toModes(ode.rhs(t, linear.fromModes(v))) - linear.rates .* v;
    end

    function v = step(t, v, h, n1)
        c = coefficientsFor(h);
        a = c.e2 .* v + h * c.q .* n1;
        n2 = rest(t + h / 2, a);
        n3 = rest(t + h / 2, c.e2 .* v + h * c.q .* n2);
        n4 = rest(t + h, c.e2 .* a + h * c.q .* (2 * n3 - n1));
        v = c.e .* v + h * (c.f1 .* n1 + 2 * c.f2 .* (n2 + n3) + c.f3 .* n4);
    end

    function c = coefficientsFor(h)
        for m = 1:size(known, 1)
            % Outputs that are equally spaced but for rounding share their coefficients.
            if abs(known{m, 1} - h) <= 1e-11 * h
                c = known{m, 2};
                return
            end
        end
        c = coefficients(h * linear.rates);
        known = [{h, c}; known(1:min(end, 3), :)];
    end
end

function r = sizeOf(y, scale)
% With atol = 0, a value that stays zero has no scale, and no error either.
ratio = y ./ scale;
ratio(y == 0) = 0;
r = rms(ratio);
end

function c = coefficients(z)
% ETDRK4's coefficients for each z, the step length times a mode's rate. The formulae lose
% their accuracy to rounding near zero, so they are averaged over a circle around z instead
% (Kassam and Trefethen, 2005).
points = 32;
circle = exp(2i * pi * ((1:points) - 0.5) / points);
if isreal(z) % the lower half of the circle gives the conjugates
    points = points / 2;
    circle = circle(1:points);
end
c = struct("e", exp(z), "e2", exp(z / 2), "q", 0, "f1", 0, "f2", 0, "f3", 0);
for r = circle
    w = z + r;
    e = exp(w);
    c.q = c.q + (exp(w / 2) - 1) ./ w / points;
    c.f1 = c.f1 + (-4 - w + e .* (4 - 3 * w + w.^2)) ./ w.^3 / points;
    c.f2 = c.f2 + (2 + w + e .* (w - 2)) ./ w.^3 / points;
    c.f3 = c.f3 + (-4 - 3 * w - w.^2 + e .* (4 - w)) ./ w.^3 / points;
end
if isreal(z)
    for name = ["q" "f1" "f2" "f3"]
        c.(name) = real(c.(name));
    end
end
end
