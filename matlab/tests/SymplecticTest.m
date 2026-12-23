classdef SymplecticTest < matlab.unittest.TestCase
    %SYMPLECTICTEST Tests for the symplectic method, mirroring python/tests/test_symplectic.py.

    methods (Test)
        function theMethodIsFourthOrder(tc)
            forced = oscillator();
            forced.species(1).reaction = "v + cos(3*t)";
            forced.species(2).reaction = "-sin(u) + sin(2*t)";
            for spec = {oscillator() forced}
                ode = discretised(spec{1}, 0.5);
                exact = visualpdeResearch.solve(ode, outputTimes=[0 5], rtol=1e-12, atol=1e-13);
                steps = [0.5 0.25 0.125];
                errors = zeros(1, 3);
                for k = 1:3
                    sol = visualpdeResearch.solve(ode, method="symplectic", outputTimes=[0 5], dt=steps(k));
                    errors(k) = max(abs([sol.fields.u(:, end) - exact.fields.u(:, end); ...
                        sol.fields.v(:, end) - exact.fields.v(:, end)]));
                end
                tc.verifyEqual(log2(errors(1:2) ./ errors(2:3)), [4 4], "AbsTol", 0.4);
            end
        end

        function aWaveIsAccurateWithTheStepThatIsChosen(tc)
            for space = ["finiteDifference" "spectral"]
                ode = visualpdeResearch.discretise( ...
                    visualpdeResearch.problem(wave("0", 1)), 0.1, space=space);
                sol = visualpdeResearch.solve(ode, method="symplectic");
                frequency = 20 * sin(pi / 20);
                fastest = 20;
                if space == "spectral"
                    frequency = pi;
                    fastest = 10 * pi;
                end
                tc.verifyEqual(sol.options.dt, 1 / fastest, "RelTol", 0.1);
                exact = cos(pi * ode.grid.axes{1}(:)) .* cos(frequency * sol.t);
                tc.verifyEqual(sol.fields.u, exact, "AbsTol", 1e-5, space);
            end
        end

        function theEnergyOfAWaveDoesNotDrift(tc)
            ode = discretised(wave("0", 400), 0.1);
            sol = visualpdeResearch.solve(ode, method="symplectic", outputTimes=linspace(0, 400, 21));
            total = sum(diff(sol.fields.u).^2) / 0.1 + 0.1 * trapz(sol.fields.v.^2);
            tc.verifyLessThan(max(abs(total / total(1) - 1)), 1e-5);
        end

        function stepsDivideTheTimeBetweenOutputsEqually(tc)
            ode = discretised(oscillator(), 0.5);
            times = [0.1 0.35 2.9 5];
            sol = visualpdeResearch.solve(ode, method="symplectic", outputTimes=times, dt=0.1);
            exact = visualpdeResearch.solve(ode, outputTimes=times, rtol=1e-11, atol=1e-12);
            tc.verifyEqual(sol.fields.u, exact.fields.u, "AbsTol", 1e-5);
        end

        function onlyModelsWithTwoGroupsSuit(tc)
            ode = discretised(wave("0", 1), 0.1);
            groups = ode.separate();
            tc.verifyEqual([groups.species], [1 2]);
            tc.verifyEqual([groups.nodes], 1:numel(ode.y0));
            damped = discretised(wave("0.01", 1), 0.1);
            tc.verifyError(@() damped.separate(), "visualpdeResearch:notImplemented");
            try
                damped.separate();
            catch exc
                tc.verifySubstring(exc.message, "that of u, which diffuses with coefficient 0.01");
            end
            % Each drives the next, in a ring of three.
            ring = model({"u" "v" "1" "periodic"; "v" "w" "1" "periodic"; "w" "u" "1" "periodic"}, ...
                [0 1], repmat({'0'}, 3, 3), 1);
            ode = discretised(ring, 0.5);
            tc.verifyError(@() visualpdeResearch.solve(ode, method="symplectic"), ...
                "visualpdeResearch:notImplemented");
        end

        function tooLongAStepIsReported(tc)
            ode = discretised(wave("0", 100), 0.1);
            tc.verifyError(@() visualpdeResearch.solve(ode, method="symplectic", dt=1), ...
                "visualpdeResearch:solve");
        end
    end
end

function ode = discretised(spec, spacing)
ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacing);
end

function spec = oscillator()
spec = model({"u" "v" "1" "periodic"; "v" "-sin(u)" "0" "periodic"}, [0 1], ...
    repmat({'0'}, 2, 2), 5);
end

function spec = wave(damping, tEnd)
spec = model({"u" "v" "cos(pi*x)" "neumann"; "v" "0" "0" "neumann"}, [0 1], ...
    {char(damping) '0'; '1' '0'}, tEnd);
end

function spec = model(rows, bounds, diffusion, tEnd)
% A spec from a row for each species: its name, reaction, initial condition and the condition
% along each axis.
if iscell(bounds)
    dimension = numel(bounds);
else
    dimension = size(bounds, 1);
end
sides = ["left" "right"; "bottom" "top"];
for i = 1:size(rows, 1)
    conditions = struct();
    for d = 1:dimension
        condition = struct("type", rows{i, 4}(d));
        if condition.type ~= "periodic"
            condition.value = "0";
        end
        conditions.(sides(d, 1)) = condition;
        conditions.(sides(d, 2)) = condition;
    end
    species(i) = struct("name", rows{i, 1}, "kind", "dynamic", "timescale", "1", ...
        "reaction", rows{i, 2}, "initialCondition", rows{i, 3}, ...
        "boundaryConditions", conditions); %#ok<AGROW>
end
spec = struct("domain", struct("dimension", dimension, "shape", "box", "bounds", {bounds}), ...
    "species", species, "diffusion", {diffusion}, "time", struct("start", 0, "end", tEnd));
end
