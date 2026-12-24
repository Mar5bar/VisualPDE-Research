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

        function biharmonicThroughAnAlgebraicSpeciesConvergesAtSecondOrder(tc)
            % u_t = -w_xx with w = u_xx, so cos(kx) decays at the rate k^4.
            periodic = struct("type", "periodic");
            spec = system1d([species("u", "0", "cos(2*pi*x)", periodic) ...
                species("w", "0", "0", periodic, "algebraic")], {'0' '-1'; '1' '0'}, 5e-4);
            exact = @(t, c) exp(-(2*pi)^4 * t) * cos(2*pi * c.x);
            errors = arrayfun(@(h) maxError(spec, "u", h, exact), [0.1 0.05 0.025]);
            tc.verifyEqual(log2(errors(end - 1) / errors(end)), 2, "AbsTol", 0.1);
        end

        function algebraicSpeciesAreEvaluatedInTheOrderTheyDependOnEachOther(tc)
            % a needs b, which is listed after it. b's timescale divides its equation.
            b = species("b", "4*u", "0", neumann(), "algebraic");
            b.timescale = '2';
            spec = system1d([species("u", "-a", "1", neumann()) ...
                species("a", "b + 1", "0", neumann(), "algebraic") b], repmat({'0'}, 3), 1);
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.25);
            tc.verifyEqual(ode.fields(0, ode.y0).a, 3 * ones(5, 1), "AbsTol", 1e-12);
            tc.verifyEqual(ode.rhs(0, ode.y0), -3 * ones(5, 1), "AbsTol", 1e-12);
        end

        function algebraicSpeciesThatDependOnEachOtherInACycleAreRefused(tc)
            spec = system1d([species("u", "-a", "1", neumann()) ...
                species("a", "b", "0", neumann(), "algebraic") ...
                species("b", "a_x", "0", neumann(), "algebraic")], repmat({'0'}, 3), 1);
            tc.verifyError(@() visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.25), ...
                "visualpdeResearch:algebraic");
        end

        function periodicSpeciesForcedByOneThatIsNotConvergesAtSecondOrder(tc)
            % u_t = u_xx + c with c = x, whose Fourier series jumps where u joins up.
            spec = system1d([species("u", "c", "0", struct("type", "periodic")) ...
                species("c", "0", "x", neumann())], {'1' '0'; '0' '0'}, 0.05);
            errors = arrayfun(@(h) maxError(spec, "u", h, @forcedByX), [0.1 0.05 0.025]);
            tc.verifyEqual(log2(errors(end - 1) / errors(end)), 2, "AbsTol", 0.1);
        end

        function webGridWrapsAPeriodicSpeciesBesideOneThatIsNot(tc)
            others = {neumann() struct("type", "periodic")};
            rates = zeros(10, 2);
            for k = 1:2
                spec = system1d([species("u", "u_x", "sin(2*pi*x) + x", struct("type", "periodic")) ...
                    species("c", "0", "0", others{k})], {'1 + u' '0'; '0' '0'}, 1);
                ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1, gridType="web");
                tc.assertNumElements(ode.y0, 20);
                rate = ode.rhs(0, ode.y0);
                rates(:, k) = rate(1:10);
            end
            tc.verifyEqual(rates(:, 1), rates(:, 2), "RelTol", 1e-12);
        end

        function maskThatCutsABoxGivesTheSmallerBox(tc)
            % Nodes are 0.1 apart. Neumann and Robin conditions act on the last node inside, and
            % Dirichlet values on the first node outside, so each mask gives the box [0, 0.5].
            % Coefficients aren't read outside, so only a uniform one matches exactly there.
            cases = {"neumann" "1 + t" '1 + u' "x < 0.55"
                "robin" "1 - u" '1 + u' "0.55 - x"
                "dirichlet" "2 + t" '3' "x < 0.45"};
            for k = 1:size(cases, 1)
                side = struct("type", cases{k, 1}, "value", cases{k, 2});
                spec = system1d(species("u", "u*u_x", "2 + x", side), cases(k, 3), 0.1);
                whole = visualpdeResearch.solve(visualpdeResearch.discretise( ...
                    visualpdeResearch.problem(masked(spec, cases{k, 4})), 0.1), rtol=1e-9);
                spec.domain.bounds = [0 0.5];
                half = visualpdeResearch.solve(visualpdeResearch.discretise( ...
                    visualpdeResearch.problem(spec), 0.1), rtol=1e-9);
                tc.verifyEqual(whole.fields.u(1:6, :), half.fields.u, "RelTol", 1e-7, cases{k, 1});
            end
        end

        function neumannMaskOneNodeWideBalancesTheTwoFluxes(tc)
            % A single node is a cell of width h, gaining (g_left + g_right)/h.
            u = species("u", "0", "5", struct("type", "neumann", "value", "1"));
            u.boundaryConditions.right.value = "2";
            spec = masked(system1d(u, {'3'}, 1), "abs(x - 0.5) < 0.05");
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1);
            tc.verifyEqual(ode.rhs(0, ode.y0), 3 * (1 + 2) / 0.1, "RelTol", 1e-12);
        end

        function constantDiffusionOnAMaskIsTheSameInFluxForm(tc)
            for side = {neumann(), struct("type", "dirichlet", "value", "1")}
                spec = disk(side{1}, "0", "x*y + sin(3*x)");
                rates = cell(1, 2);
                for k = 1:2
                    coefficients = ["2" "2 + 0*x"];
                    spec.diffusion = {char(coefficients(k))};
                    ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1);
                    rates{k} = ode.rhs(0, ode.y0);
                end
                tc.verifyEqual(rates{1}, rates{2}, "RelTol", 1e-10, "AbsTol", 1e-10);
            end
        end

        function outputTimesChangeAnAdaptiveSolutionByLessThanItsTolerance(tc)
            % MATLAB takes a first step no longer than the gap before the first output.
            ode = tc.heat(0.05);
            for method = ["RK45" "BDF"]
                every = visualpdeResearch.solve(ode, method=method, tEnd=0.1);
                last = visualpdeResearch.solve(ode, method=method, tEnd=0.1, outputTimes=0.1);
                tc.verifyEqual(last.fields.T, every.fields.T(:, end), "AbsTol", 1e-8);
            end
        end

        function insulatedMaskedDiskKeepsAUniformState(tc)
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(disk(neumann(), "0", "1")), 0.1);
            tc.verifyEqual(ode.rhs(0, ode.y0), zeros(size(ode.y0)));
            u = ode.fields(0, ode.y0).u;
            tc.verifyEqual(sum(u, "all"), numel(ode.y0));
            tc.verifyEqual(u(1, 1), 0);
        end

        function masksMayUseASpeciesThatNeverChanges(tc)
            spec = system1d([species("u", "0", "1", struct("type", "dirichlet", "value", "0")) ...
                species("w", "0", "H(x - 0.5)", struct("type", "dirichlet", "value", "w"))], ...
                {'1' '0'; '0' '0'}, 1);
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(masked(spec, "w < 0.4")), 0.1);
            fields = ode.fields(0, ode.y0);
            tc.verifyEqual(fields.u', [0 1 1 1 1 0 0 0 0 0 0], "AbsTol", 1e-12);
            tc.verifyEqual(fields.w', [0 0 0 0 0 0.5 1 1 1 1 1], "AbsTol", 1e-12);
        end

        function unsupportedMasksAreRefused(tc)
            uneven = species("u", "-u", "1", struct("type", "dirichlet", "value", "0"));
            uneven.boundaryConditions.right = neumann();
            insulated = species("u", "-u", "1", neumann());
            cases = {insulated "u_x < 2" "notImplemented"
                species("u", "-u", "1", struct("type", "periodic")) "x < 0.5" "notImplemented"
                uneven "x" "notImplemented"
                insulated "-1" "domain"};
            for k = 1:size(cases, 1)
                spec = masked(system1d(cases{k, 1}, {'1'}, 1), cases{k, 2});
                tc.verifyError(@() visualpdeResearch.discretise(visualpdeResearch.problem(spec), 0.1), ...
                    "visualpdeResearch:" + cases{k, 3});
            end
        end

        function jacobianSparsityCoversAlgebraicSpeciesAndMixedPeriodicity(tc)
            spec = tc.example("gray-scott-2d");
            spec.domain.bounds = [0 1; 0 1.2];
            spec.species = reshape(spec.species, 1, []);
            w = spec.species(1);
            [w.name, w.kind, w.reaction] = deal('w', 'algebraic', 'u_x*v');
            [spec.species.reaction] = deal('w_y*v + x', 'u*w');
            [spec.species.initialCondition] = deal('x*y + sin(3*x)', '1 + x*y^2');
            for side = ["left" "right"]
                spec.species(2).boundaryConditions.(side) = struct("type", "robin", "value", "u - v");
                w.boundaryConditions.(side) = struct("type", "neumann", "value", "u");
            end
            spec.species(3) = w;
            spec.diffusion = {'1' '0' 'u'; '0.1*w' '1' '0'; '1' 'v' '0'};
            tc.verifyEqual(entriesOutsidePattern(spec, 0.2), 0);
        end

        function jacobianSparsityCoversAMaskedDomain(tc)
            spec = disk(struct("type", "robin", "value", "-u^2"), "u*u_x", "1 + x*y");
            spec.diffusion = {'1 + u_y^2'};
            tc.verifyEqual(entriesOutsidePattern(spec, 0.2), 0);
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

        function supportedFixturesTakeFiniteStepsAsInTheBrowser(tc)
            % ADR 0004: each supported fixture takes a few steps on the web's grid, scheme and step.
            files = dir(fullfile(tc.Root, "fixtures", "presets", "*.json"));
            tc.assumeNotEmpty(files, "Run scripts/sync_fixtures.sh first.");
            ran = 0;
            for k = 1:numel(files)
                spec = loadQuietly(fullfile(files(k).folder, files(k).name));
                if endsWith(files(k).name, "Conway.json")
                    continue % a cellular automaton, not a PDE: v is given by its own last value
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
            tc.verifyGreaterThanOrEqual(ran, 224);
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

function side = neumann()
side = struct("type", "neumann", "value", "0");
end

function s = species(name, reaction, ic, side, kind)
% A species with the same condition on both sides.
arguments
    name
    reaction
    ic
    side
    kind = 'dynamic'
end
s = struct("name", char(name), "kind", char(kind), "timescale", '1', "reaction", reaction, ...
    "initialCondition", ic, "boundaryConditions", struct("left", side, "right", side));
end

function spec = system1d(species, diffusion, tEnd)
spec = struct("specVersion", visualpdeResearch.specVersion(), ...
    "domain", struct("dimension", 1, "shape", "box", "bounds", [0 1]), ...
    "species", species, "diffusion", {diffusion}, "time", struct("start", 0, "end", tEnd));
end

function spec = masked(spec, indicator)
spec.domain.shape = "mask";
spec.domain.mask = struct("indicator", indicator);
end

function spec = disk(side, reaction, ic)
spec = system1d(species("u", reaction, ic, side), {'1'}, 0.5);
spec.species.boundaryConditions.bottom = side;
spec.species.boundaryConditions.top = side;
spec.domain.dimension = 2;
spec.domain.bounds = [-1 1; -1 1];
spec = masked(spec, "0.64 - x^2 - y^2");
end

function u = forcedByX(t, c)
n = 1:1999;
rate = (2*pi*n).^2;
u = t/2 - sum(sin(2*pi*c.x*n) ./ (pi*n) .* (1 - exp(-rate*t)) ./ rate, 2);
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
count = nnz(abs(jac) > 1e-8 & ~full(ode.jacSparsity()));
end

function spec = loadQuietly(f)
s = warning("off", "visualpdeResearch:features");
restore = onCleanup(@() warning(s));
spec = visualpdeResearch.loadSpec(f);
end
