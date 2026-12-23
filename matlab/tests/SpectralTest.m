classdef SpectralTest < matlab.unittest.TestCase
    %SPECTRALTEST Tests for spectral space and ETDRK4, mirroring python/tests/test_spectral.py.

    methods (Test)
        function derivativesOfModesAreExact(tc)
            for steps = [8 9]
                x = linspace(0, 2*pi, steps + 1)';
                h = x(2);
                cases = {"periodic", 2, @sin, @cos; "even", 1.5, @cos, @(s) -sin(s); "odd", 1.5, @sin, @cos};
                for k = 1:size(cases, 1)
                    [symmetry, m, f, df] = cases{k, :};
                    first = visualpdeResearch.spectral.derivative(f(m * x), 1, symmetry, h, 1);
                    second = visualpdeResearch.spectral.derivative(f(m * x)', 2, symmetry, h, 2);
                    tc.verifyEqual(first, m * df(m * x), "AbsTol", 1e-12, symmetry);
                    tc.verifyEqual(second, -m^2 * f(m * x)', "AbsTol", 1e-11, symmetry);
                end
            end
        end

        function transformsInvert(tc)
            u = rand(RandStream("twister", "Seed", 1), 6, 7);
            pairs = ["periodic" "even"; "odd" "periodic"; "even" "odd"];
            for k = 1:3
                modes = visualpdeResearch.spectral.toModes(u, pairs(k, :));
                back = visualpdeResearch.spectral.fromModes(modes, pairs(k, :));
                tc.verifyEqual(back, u, "AbsTol", 1e-13);
            end
        end

        function theHeatEquationIsExactOnACoarseGrid(tc)
            spec = model({"u" "0" "cos(2*pi*x)*sin(2*pi*y)" ["periodic" "dirichlet"]}, ...
                [0 1; 0 2], {{'0.1' '0.05'}}, 0.5);
            for method = ["RK45" "ETDRK4"]
                sol = solved(spec, 0.125, method, "spectral", 1e-10);
                c = sol.grid.coordinates;
                exact = exp(-4*pi^2 * 0.15 * 0.5) * cos(2*pi * c.x) .* sin(2*pi * c.y);
                tc.verifyEqual(sol.fields.u(:, :, end), exact, "AbsTol", 1e-9, method);
            end
        end

        function smoothPeriodicProblemsAreSolvedToTheTolerance(tc)
            % Diffusion that varies in space, then advection.
            spec = model({"u" "exp(-t)*(sin(x) + sin(2*x))" "sin(x)" "periodic"}, ...
                {{0 '2*pi'}}, {'2 + cos(x)'}, 0.5);
            sol = solved(spec, 0.4, "RK45", "spectral", 1e-10);
            tc.verifyEqual(sol.fields.u(:, end), exp(-0.5) * sin(sol.grid.axes{1}), "AbsTol", 1e-8);
            spec = model({"u" "-u_x + 0.1*u + 0.1*u_xx" "sin(x)" "periodic"}, {{0 '2*pi'}}, {'0'}, 0.5);
            sol = solved(spec, 0.4, "RK45", "spectral", 1e-10);
            tc.verifyEqual(sol.fields.u(:, end), sin(sol.grid.axes{1} - 0.5), "AbsTol", 1e-8);
        end

        function etdrk4AgreesWithRk45(tc)
            % The second and third matrices have cross-diffusion, and the third's eigenvalues
            % are complex.
            matrices = {{'0.05' '0'; '0' '0.5'}, {'1' '0.5'; '0.2' '0.4'}, {'1' '-2'; '2' '1'}};
            for k = 1:3
                spec = model({"u" "-u*v" "1 + cos(pi*x)" "neumann"; "v" "u - v" "cos(2*pi*x)" "neumann"}, ...
                    [0 1], matrices{k}, 0.1);
                for space = ["finiteDifference" "spectral"]
                    ours = solved(spec, 0.05, "ETDRK4", space, 1e-9);
                    theirs = solved(spec, 0.05, "RK45", space, 1e-9);
                    tc.verifyEqual(ours.fields.u, theirs.fields.u, "AbsTol", 1e-7);
                    tc.verifyEqual(ours.fields.v, theirs.fields.v, "AbsTol", 1e-7);
                end
            end
        end

        function totalMassIsConservedWhenTheReactionsCancel(tc)
            spec = model({"u" "-u^2*v + 0.1*v" "1 + 0.5*cos(pi*x)" "neumann"; ...
                "v" "u^2*v - 0.1*v" "1 + 0.3*cos(2*pi*x)" "neumann"}, ...
                [0 1], {'0.01' '0'; '0' '1'}, 5);
            mass = struct("mass", struct("expression", "u + v", "reduce", "integral"));
            for space = ["finiteDifference" "spectral"]
                ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.05, space=space);
                sol = visualpdeResearch.solve(ode, method="ETDRK4", quantities=mass);
                tc.verifyEqual(sol.quantities.mass, 2 * ones(1, 101), "RelTol", 1e-12);
            end
        end

        function etdrk4MeetsUnevenOutputTimesAndReportsABlowUp(tc)
            spec = model({"u" "u" "1" "periodic"}, [0 1], {'1'}, 3);
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.25, space="spectral");
            times = [0 0.1 0.35 2.9 3];
            sol = visualpdeResearch.solve(ode, method="ETDRK4", outputTimes=times, rtol=1e-9, atol=1e-9);
            tc.verifyEqual(sol.fields.u(1, :), exp(times), "RelTol", 1e-6);
            spec.species.reaction = "u^2";
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.25);
            tc.verifyError(@() visualpdeResearch.solve(ode, method="ETDRK4", tEnd=2), ...
                "visualpdeResearch:solve");
        end

        function checksSeePastGridsThatDoNotNest(tc)
            spec = model({"u" "0" "cos(3*pi*x)*cos(3*pi*y/1.05)" ["neumann" "neumann"]}, ...
                [0 1; 0 1.05], {'0.01'}, 0.1);
            result = visualpdeResearch.convergenceTest(visualpdeResearch.problem(spec), ...
                [0.1 0.05 0.025], space="spectral", method="ETDRK4");
            tc.verifyLessThan(result.differences.u, 1e-7);
        end

        function varyingDiffusionDampsTheFinestMode(tc)
            for kind = ["neumann" "periodic"]
                spec = model({"u" "0" "cos(16*pi*x)" kind}, [0 1], {'0.1*(1 + 0.5*cos(2*pi*x))'}, 0.5);
                sol = solved(spec, 1 / 16, "RK45", "spectral", 1e-8);
                tc.verifyLessThan(max(abs(sol.fields.u(:, end))), 1e-3);
            end
        end

        function exactZerosAndSteadyStatesAreKept(tc)
            spec = model({"u" "ind(v > 0) - u" "0" "neumann"; "v" "-v^1.5" "H(x - 0.5)" "neumann"}, ...
                [0 1], {'0.01' '0'; '0' '0'}, 0.5);
            sol = solved(spec, 1 / 16, "ETDRK4", "finiteDifference", 1e-8);
            reference = solved(spec, 1 / 16, "RK45", "finiteDifference", 1e-8);
            tc.verifyEqual(sol.fields.u, reference.fields.u, "AbsTol", 1e-6);
            tc.verifyEqual(sol.fields.v(1:8, end), zeros(8, 1));
            steady = solved(model({"u" "0" "1" "neumann"}, [0 1], {'1'}, 1), 0.25, "ETDRK4", "spectral", 1e-8);
            tc.verifyEqual(steady.fields.u(:, end), ones(5, 1), "AbsTol", 1e-12);
        end

        function problemsThatDoNotSuitAreRefused(tc)
            one = model({"u" "0" "1" "dirichlet"}, [0 1], {'1'}, 1);
            one.species.boundaryConditions.left.value = "1";
            backward = model({"u" "u_xb" "1" "periodic"}, [0 1], {'1'}, 1);
            for spec = {one backward}
                prob = visualpdeResearch.problem(spec{1});
                tc.verifyError(@() visualpdeResearch.discretise(prob, 0.1, space="spectral"), ...
                    "visualpdeResearch:notImplemented");
            end
            varying = model({"u" "0" "1" "periodic"}, [0 1], {'u'}, 1);
            defective = model({"u" "0" "1" "periodic"; "v" "0" "1" "periodic"}, [0 1], ...
                {'1' '1'; '0' '1'}, 1);
            for spec = {varying defective}
                ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec{1}), 0.1);
                tc.verifyError(@() visualpdeResearch.solve(ode, method="ETDRK4"), ...
                    "visualpdeResearch:notImplemented");
            end
        end
    end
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

function sol = solved(spec, spacing, method, space, tolerance)
ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacing, space=space);
sol = visualpdeResearch.solve(ode, method=method, outputTimes=[0 spec.time.end], ...
    rtol=tolerance, atol=tolerance);
end
