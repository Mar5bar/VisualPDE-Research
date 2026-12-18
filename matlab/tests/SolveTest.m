classdef SolveTest < matlab.unittest.TestCase
    %SOLVETEST Tests for discretise and solve, mirroring python/tests/test_solve.py.

    properties
        Root
    end

    methods (TestClassSetup)
        function findRoot(tc)
            tc.Root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
        end
    end

    methods (Test)
        function heatExampleConvergesAtSecondOrder(tc)
            spec = tc.example("heat-1d");
            exact = @(t, c) exp(-(2*pi)^2 * t) * cos(2*pi * c.x);
            errors = arrayfun(@(h) maxError(spec, "T", h, exact), [0.04 0.02 0.01]);
            tc.verifyEqual(log2(errors(end - 1) / errors(end)), 2, "AbsTol", 0.1);
        end

        function variableDiffusionWithMixedBoundaryDataConvergesAtSecondOrder(tc)
            % u = exp(-t) cos(x) solves u_t = ((1+x) u_x)_x + exp(-t) (sin(x) + x cos(x)).
            spec = spec1d("exp(-t)*(sin(x) + x*cos(x))", "1 + x", "cos(x)", ...
                struct("type", "dirichlet", "value", "exp(-t)"), ...
                struct("type", "neumann", "value", "-exp(-t)*sin(1)"));
            exact = @(t, c) exp(-t) * cos(c.x);
            errors = arrayfun(@(h) maxError(spec, "u", h, exact), [0.1 0.05 0.025]);
            tc.verifyEqual(log2(errors(end - 1) / errors(end)), 2, "AbsTol", 0.15);
        end

        function quadraticSolutionWithNeumannDataIsExact(tc)
            % u = x^2 + 2t has u_t = u_xx, and finite differences are exact for quadratics.
            spec = spec1d("0", "1", "x^2", struct("type", "neumann", "value", "0"), ...
                struct("type", "neumann", "value", "2"));
            tc.verifyLessThan(maxError(spec, "u", 0.1, @(t, c) c.x.^2 + 2*t), 1e-8);
        end

        function periodicAndDirichletIn2dConvergeAtSecondOrder(tc)
            spec = tc.example("gray-scott-2d");
            spec.domain.bounds = [0 1; 0 1];
            spec.species = spec.species(1);
            spec.species.reaction = '0';
            spec.species.initialCondition = 'cos(2*pi*x)*sin(pi*y)';
            spec.species.boundaryConditions.bottom = struct("type", "dirichlet", "value", "0");
            spec.species.boundaryConditions.top = struct("type", "dirichlet", "value", "0");
            spec.diffusion = {'1'};
            spec.time = struct("start", 0, "end", 0.02);
            exact = @(t, c) exp(-5*pi^2 * t) * cos(2*pi * c.x) .* sin(pi * c.y);
            errors = arrayfun(@(h) maxError(spec, "u", h, exact), [0.1 0.05 0.025]);
            tc.verifyEqual(log2(errors(end - 1) / errors(end)), 2, "AbsTol", 0.15);
        end

        function forwardEulerAgreesWithBdf(tc)
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(tc.example("heat-1d")), 0.05);
            euler = visualpdeResearch.solve(ode, method="forwardEuler", dt=1e-5);
            bdf = visualpdeResearch.solve(ode, rtol=1e-10, atol=1e-12);
            tc.verifyEqual(euler.fields.T, bdf.fields.T, "AbsTol", 1e-4);
            tc.verifyEqual(euler.options.dt, 1e-5);
        end

        function webSchemesConvergeAtTheirOrder(tc)
            % The steps don't divide the output intervals, so steps are shortened, which AB2
            % must allow for.
            exact = (cos(0.5) + sin(0.5) + exp(-0.5)) / 2;
            schemes = ["forwardEuler" "adamsBashforth2" "midpoint" "rungeKutta4"];
            expected = [1 2 2 4];
            for k = 1:numel(schemes)
                errors = arrayfun(@(dt) max(abs(forcedDecay(dt, schemes(k), linspace(0, 0.5, 8)) - exact)), ...
                    [0.03 0.015 0.0075]);
                tc.verifyEqual(log2(errors(end - 1) / errors(end)), expected(k), "AbsTol", 0.15, schemes(k));
            end
        end

        function adamsBashforthTakesItsFirstMissingSlopeBeforeTheStart(tc)
            % As in the browser: u1 = u0 + h (3/2 f(0, u0) - 1/2 f(-h, u0)), with f(t, u) = -u + cos t.
            h = 0.1;
            expected = 1 + h * (1.5 * (-1 + 1) - 0.5 * (-1 + cos(-h)));
            tc.verifyEqual(forcedDecay(h, "adamsBashforth2", [0 h]), repmat(expected, 5, 1), "RelTol", 1e-14);
        end

        function webGridEvaluatesTheBoundsWithItsShortenedSides(tc)
            neumann = struct("type", "neumann", "value", "0");
            spec = spec1d("0", "1", "0", neumann, neumann);
            spec.domain.bounds = {{'-L_x/2', '-L_x/2 + 1'}};
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.3, gridType="web");
            % L_x is 0.9 there, so the domain starts at -0.45, as in the browser.
            tc.verifyEqual(ode.grid.axes{1}, [-0.3; 0; 0.3], "AbsTol", 1e-12);
        end

        function webGridPutsNodesAtCellCentresAndShortensTheSides(tc)
            neumann = struct("type", "neumann", "value", "0");
            spec = spec1d("0", "1", "0", neumann, neumann);
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.3, gridType="web");
            tc.verifyEqual(ode.grid.axes{1}, [0.15; 0.45; 0.75], "AbsTol", 1e-12);
            tc.verifyEqual(ode.constants.L_x, 0.9, "AbsTol", 1e-12);
            periodic = struct("type", "periodic");
            spec.species.boundaryConditions = struct("left", periodic, "right", periodic);
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.3, gridType="web");
            tc.verifyEqual(ode.grid.axes{1}, [0.15; 0.45; 0.75; 1.05], "AbsTol", 1e-12);
        end

        function webGridConvergesAtSecondOrder(tc)
            periodic = struct("type", "periodic");
            spec = spec1d("0", "1", "cos(2*pi*x)", periodic, periodic);
            spec.time.end = 0.01;
            errors = zeros(1, 3);
            spacings = [0.05 0.025 0.0125];
            for k = 1:3
                ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacings(k), gridType="web");
                sol = visualpdeResearch.solve(ode, rtol=1e-11, atol=1e-13);
                exact = exp(-4*pi^2 * sol.t(end)) * cos(2*pi * ode.grid.axes{1});
                errors(k) = max(abs(sol.fields.u(:, end) - exact));
            end
            tc.verifyEqual(log2(errors(end - 1) / errors(end)), 2, "AbsTol", 0.1);
        end

        function anUnstableTimeStepIsReported(tc)
            ode = tc.heat(0.05);
            tc.verifyError(@() visualpdeResearch.solve(ode, method="forwardEuler", dt=0.01, tEnd=10), ...
                "visualpdeResearch:solve");
        end

        function unknownGridTypesAreRefused(tc)
            prob = visualpdeResearch.problem(tc.example("heat-1d"));
            tc.verifyError(@() visualpdeResearch.discretise(prob, [], gridType="mystery"), ...
                "MATLAB:validators:mustBeMember");
        end

        function jacobianSparsityCoversTheJacobian(tc)
            spec = tc.example("gray-scott-2d");
            spec.domain.bounds = [0 1; 0 1.2];
            spec.species(1).reaction = 'u*v_x + u_yy^2 + H(x - 0.5)';
            spec.species(2).reaction = 'u_x*v + Bump(0.5, 0.5, 0.3)';
            spec.species(1).boundaryConditions.bottom = struct("type", "dirichlet", "value", "v");
            spec.species(1).boundaryConditions.top = struct("type", "neumann", "value", "u*v");
            spec.species(2).boundaryConditions.left = struct("type", "neumann", "value", "1");
            spec.species(2).boundaryConditions.right = struct("type", "dirichlet", "value", "u");
            spec.species(2).boundaryConditions.top = struct("type", "robin", "value", "-v");
            spec.species(2).boundaryConditions.bottom = struct("type", "robin", "value", "-v");
            spec.species(2).initialCondition = 'x*y + sin(3*x)';
            spec.species(1).boundaryConditions.left = struct("type", "neumann", "value", "0");
            spec.species(1).boundaryConditions.right = struct("type", "neumann", "value", "0");
            spec.diffusion = {'1 + u^2', '0.1*v*u_x'; '0', '1'};
            tc.verifyEqual(entriesOutsidePattern(spec, 0.2), 0);
        end

        function jacobianSparsityCoversDerivativeCoefficientsNearDirichletEnds(tc)
            % u_y at a Dirichlet end reads the extrapolated ghost, two nodes inward.
            spec = tc.example("gray-scott-2d");
            spec.domain.bounds = [0 1; 0 1.2];
            for i = 1:2
                for side = ["left" "right" "bottom" "top"]
                    spec.species(i).boundaryConditions.(side) = struct("type", "neumann", "value", "0");
                end
            end
            spec.species(1).boundaryConditions.bottom = struct("type", "dirichlet", "value", "0");
            spec.species(1).initialCondition = 'x*y + sin(3*y)';
            spec.diffusion = {'1', '0'; '0', '1 + u_y^2 + u_yy'};
            tc.verifyEqual(entriesOutsidePattern(spec, 0.2), 0);
        end

        function outputTimesDefaultToTheWholeSpanWhenTEndIsGiven(tc)
            ode = tc.heat(0.1);
            tc.verifyEqual(visualpdeResearch.solve(ode).t, [0 0.025 0.05 0.075 0.1]);
            tc.verifyEqual(visualpdeResearch.solve(ode, tEnd=0.01).t, linspace(0, 0.01, 101), ...
                "AbsTol", 1e-15);
        end

        function invalidOutputTimesAreRefused(tc)
            ode = tc.heat(0.1);
            for times = {[0.05 0.01], [0 0.2]}
                tc.verifyError(@() visualpdeResearch.solve(ode, outputTimes=times{1}), ...
                    "visualpdeResearch:solve");
            end
        end

        function zeroToleranceIsNotReplacedByTheDefault(tc)
            % ode15s refuses a zero absolute tolerance, where SciPy accepts it.
            tc.verifyError(@() visualpdeResearch.solve(tc.heat(0.1), atol=0), ...
                "MATLAB:odearguments:AbsTolNotPos");
        end

        function rk45IsAPortableMethod(tc)
            ode = tc.heat(0.1);
            rk = visualpdeResearch.solve(ode, method="RK45", rtol=1e-8, atol=1e-10);
            bdf = visualpdeResearch.solve(ode, rtol=1e-8, atol=1e-10);
            tc.verifyEqual(rk.fields.T, bdf.fields.T, "AbsTol", 1e-6);
        end

        function gridStepsRoundHalvesUp(tc)
            spec = tc.example("heat-1d");
            spec.domain.bounds = [0 25];
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 2);
            tc.verifyNumElements(ode.grid.axes{1}, 14);
        end

        function numericEndTimeKeepsFullPrecision(tc)
            spec = tc.example("heat-1d");
            spec.time.end = 0.123456789;
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1);
            tc.verifyEqual(ode.tEnd, 0.123456789);
        end

        function fractionalPowerOfANegativeNumberIsNaN(tc)
            spec = tc.example("heat-1d");
            spec.parameters.k.value = '-8';
            spec.species.reaction = 'k^(1/3) + (T - 2)^0.5';
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1);
            tc.verifyTrue(all(isnan(ode.rhs(0, ode.y0))));
        end

        function speciesThatDisagreeOnPeriodicityAreRefused(tc)
            spec = tc.example("gray-scott-2d");
            spec.species(2).boundaryConditions.left = struct("type", "neumann", "value", "0");
            spec.species(2).boundaryConditions.right = struct("type", "neumann", "value", "0");
            tc.verifyError(@() visualpdeResearch.discretise(visualpdeResearch.problem(spec), 10), ...
                "visualpdeResearch:notImplemented");
        end

        function reversedBoundsAreRefused(tc)
            spec = tc.example("heat-1d");
            spec.domain.bounds = [1 0];
            tc.verifyError(@() visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1), ...
                "visualpdeResearch:domain");
        end

        function boundsMayReferToTheSideLengths(tc)
            spec = tc.example("heat-1d");
            spec.domain.bounds = {{'-L_x/2'; '(-L_x/2)+(4)'}};
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.5);
            tc.verifyEqual(ode.grid.axes{1}([1 end])', [-2 2], "AbsTol", 1e-12);
            tc.verifyEqual(ode.constants.L_x, 4);
        end

        function openEndedSpecNeedsAnEndTime(tc)
            spec = tc.example("gray-scott-2d");
            spec.time.end = [];
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 10);
            tc.verifyError(@() visualpdeResearch.solve(ode), "visualpdeResearch:solve");
        end

        function substitutionsAreExpanded(tc)
            spec = tc.example("heat-1d");
            spec.substitutions = struct("rate", "2*k", "decay", "rate*T");
            spec.species.reaction = '-decay';
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1);
            tc.verifyEqual(ode.rhs(0, ones(size(ode.y0))), -2 * ones(size(ode.y0)), "AbsTol", 1e-12);
        end

        function undefinedNamesAreReported(tc)
            spec = tc.example("heat-1d");
            spec.species.reaction = 'mystery*T';
            tc.verifyError(@() visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1), ...
                "visualpdeResearch:expression");
        end

        function portableFixturesTakeFiniteStepsAsInTheBrowser(tc)
            % ADR 0004: each portable fixture takes a few steps on the web's grid, scheme and step.
            files = dir(fullfile(tc.Root, "fixtures", "presets", "*.json"));
            tc.assumeNotEmpty(files, "Run scripts/sync_fixtures.sh first.");
            ran = 0;
            for k = 1:numel(files)
                spec = loadQuietly(fullfile(files(k).folder, files(k).name));
                if isfield(spec, "features") && ~isempty(spec.features)
                    continue
                end
                try
                    ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), [], gridType="web");
                catch err
                    if err.identifier == "visualpdeResearch:notImplemented"
                        continue
                    end
                    rethrow(err);
                end
                web = spec.provenance.web;
                stop = ode.t0 + 3 * web.dt;
                sol = visualpdeResearch.solve(ode, method=web.timesteppingScheme, dt=web.dt, ...
                    tEnd=stop, outputTimes=[ode.t0 stop]);
                values = struct2cell(sol.fields);
                tc.verifyTrue(all(cellfun(@(f) all(isfinite(f), "all"), values)), files(k).name);
                ran = ran + 1;
            end
            tc.verifyGreaterThanOrEqual(ran, 70);
        end
    end

    methods
        function spec = example(tc, name)
            spec = visualpdeResearch.loadSpec(fullfile(tc.Root, "spec", "examples", name + ".json"));
        end

        function ode = heat(tc, spacing)
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(tc.example("heat-1d")), spacing);
        end
    end
end

function spec = spec1d(reaction, diffusion, ic, left, right)
species = struct("name", 'u', "kind", 'dynamic', "timescale", '1', "reaction", reaction, ...
    "initialCondition", ic, "boundaryConditions", struct("left", left, "right", right));
spec = struct("specVersion", visualpdeResearch.specVersion(), ...
    "domain", struct("dimension", 1, "shape", "box", "bounds", [0 1]), ...
    "species", species, "diffusion", {{diffusion}}, "time", struct("start", 0, "end", 0.5));
end

function u = forcedDecay(dt, method, outputTimes)
% Solve u' = -u + cos(t), u(0) = 1, which stays uniform in space, to the last time.
neumann = struct("type", "neumann", "value", "0");
spec = spec1d("-u + cos(t)", "1", "1", neumann, neumann);
ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.25);
sol = visualpdeResearch.solve(ode, method=method, dt=dt, outputTimes=outputTimes);
u = sol.fields.u(:, end);
end

function e = maxError(spec, name, spacing, exact)
ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacing);
sol = visualpdeResearch.solve(ode, rtol=1e-11, atol=1e-13);
if ode.grid.dimension == 1
    final = sol.fields.(name)(:, end);
else
    final = sol.fields.(name)(:, :, end);
end
e = max(abs(final - exact(sol.t(end), ode.grid.coordinates)), [], "all");
end

function count = entriesOutsidePattern(spec, spacing)
ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacing);
y0 = ode.y0 + 0.1 * randn(RandStream("twister", "Seed", 0), size(ode.y0));
f0 = ode.rhs(0, y0);
jac = zeros(numel(f0), numel(y0));
for k = 1:numel(y0)
    dy = zeros(size(y0));
    dy(k) = 1e-6;
    jac(:, k) = (ode.rhs(0, y0 + dy) - f0) / 1e-6;
end
count = nnz(abs(jac) > 1e-8 & ~full(ode.jacSparsity));
end

function spec = loadQuietly(f)
s = warning("off", "visualpdeResearch:features");
restore = onCleanup(@() warning(s));
spec = visualpdeResearch.loadSpec(f);
end
