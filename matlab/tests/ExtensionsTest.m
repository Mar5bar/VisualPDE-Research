classdef ExtensionsTest < matlab.unittest.TestCase
    %EXTENSIONSTEST The extensions a spec may list in features (docs/decisions/0011).

    methods (Test)
        function randomFieldsAreTheSeededMersenneTwister(tc)
            % These are np.random.RandomState(7).random_sample(5), as in Python.
            spec = single("0", "RAND");
            spec.discretisation = struct("spacing", 0.25);
            spec.random = struct("seed", 7);
            tc.verifyEqual(initial(spec, 0.25)', [0.07630828937395717 0.7799187922401146 ...
                0.4384092314408935 0.7234651778309412 0.9779895119966027], "AbsTol", 1e-15);
        end

        function numberedRandomFieldsAreIndependent(tc)
            first = initial(single("0", "RANDN - RANDN_1"), 0.001);
            tc.verifyEqual(first, zeros(1001, 1));
            u = initial(single("0", "RANDN"), 0.001);
            v = initial(single("0", "RANDN_2"), 0.001);
            tc.verifyEqual(std(v), 1, "AbsTol", 0.1);
            tc.verifyLessThan(abs(mean(u .* v)), 0.15);
        end

        function refiningTheGridKeepsTheRandomInitialCondition(tc)
            spec = single("0", "RANDN");
            spec.discretisation = struct("spacing", 0.1);
            coarse = initial(spec, 0.1);
            fine = initial(spec, 0.05);
            tc.verifyEqual(fine(1:2:end), coarse, "AbsTol", 1e-12);
            tc.verifyEqual(fine(2:2:end), (coarse(2:end) + coarse(1:end - 1)) / 2, "AbsTol", 1e-9);
        end

        function whatCantBeUsedIsRefused(tc)
            cases = {single("RAND", "0") single("I_T", "0") single("0", "dt") single("0", "Int(x)")};
            for k = 1:numel(cases)
                tc.verifyError(@() rate(cases{k}, 0.1), "visualpdeResearch:notImplemented");
            end
        end

        function imagesAreSampledAtTheNearestPixel(tc)
            % Red and green above blue (transparent) and grey.
            f = string(tempname) + ".png";
            cleanup = onCleanup(@() delete(f));
            pixels = uint8(cat(3, [255 0; 0 51], [0 255; 0 51], [0 0; 255 51]));
            imwrite(pixels, f, "Alpha", uint8([255 255; 0 255]));
            fid = fopen(f);
            bytes = fread(fid, Inf, "*uint8");
            fclose(fid);
            spec = in2d(single("0", "I_S"));
            spec.images = struct("I_S", "data:image/png;base64," + matlab.net.base64encode(bytes'));
            u = initial(spec, 0.5);
            tc.verifyEqual(u([1 end], 1)', [1/3 0.2], "AbsTol", 1e-12);
            tc.verifyEqual(u([1 end], end)', [1/3 1/3], "AbsTol", 1e-12);
            spec.species.initialCondition = 'I_SR + 2*I_SG + 4*I_SB + 8*I_SA';
            u = initial(spec, 0.5);
            tc.verifyEqual(u([1 end], end)', [9 10], "AbsTol", 1e-12);
            tc.verifyEqual(u([1 end], 1)', [4 0.2*7 + 8], "AbsTol", 1e-12);
            % Points off the image take its edge.
            spec.species.initialCondition = 'I_SR(x - 10, y + 10)';
            tc.verifyEqual(initial(spec, 0.5), ones(5, 3));
            % Undefined ones are undefined.
            spec.species.initialCondition = 'I_SR(sqrt(x - 0.4), y)';
            u = initial(spec, 0.5);
            tc.verifyTrue(all(isnan(u(1, :))) && ~any(isnan(u(2:end, :)), "all"));
        end

        function aSavedStateIsInterpolatedBetweenTheCentresOfItsCells(tc)
            spec = in2d(single("0", "7"));
            [x, y] = ndgrid(0.125:0.25:1.875, 0.125:0.25:0.875);
            bytes = typecast(cast(x(:) + 10*y(:), "single"), "uint8");
            spec.initialState = struct("points", [8; 4], ...
                "values", struct("u", matlab.net.base64encode(bytes)));
            spec.features = {'initialStateFile'};
            tc.verifyEqual(initial(spec, 0.25, "web"), x + 10*y, "AbsTol", 1e-6);
            [x, y] = ndgrid([0.125 0.5 1 1.5 1.875], [0.125 0.5 0.875]);
            tc.verifyEqual(initial(spec, 0.5), x + 10*y, "AbsTol", 1e-6);
            spec = rmfield(spec, "initialState");
            tc.verifyError(@() initial(spec, 0.5), "visualpdeResearch:notImplemented");
        end

        function integralOfAQuadraticIsTheTrapeziumRule(tc)
            % On the web grid it is the midpoint rule. A periodic axis counts its end node once.
            tc.verifyEqual(rate(single("Int(u^2)", "x"), 0.1), ones(11, 1) * (1 + 0.01/2)/3, "RelTol", 1e-12);
            tc.verifyEqual(rate(single("Int(u^2)", "x"), 0.1, "web"), ones(10, 1) * (1 - 0.01/4)/3, "RelTol", 1e-12);
            tc.verifyEqual(rate(single("Int(u)", "2", periodic()), 0.1, "web"), 2 * ones(10, 1), "RelTol", 1e-12);
        end

        function integralsCoverOnlyTheInsideOfAMask(tc)
            spec = masked(single("Int(1)", "1", dirichlet("0")), "x < 0.45");
            tc.verifyEqual(rate(spec, 0.1), 0.45 * ones(4, 1), "RelTol", 1e-12);
        end

        function nonlocalLogisticGrowthMatchesItsExactSolution(tc)
            spec = single("u*(1 - Int(u)/L_x)", "0.1");
            spec.diffusion = {'1'};
            spec.time.end = 2;
            for method = ["RK45" "BDF"]
                sol = visualpdeResearch.solve(discretised(spec, 0.05), method=method, rtol=1e-8, atol=1e-10);
                tc.verifyEqual(sol.fields.u(:, end), ones(21, 1) / (1 + 9*exp(-2)), "RelTol", 1e-5);
            end
        end

        function valuesElsewhereWrapOrStopAtTheEnds(tc)
            x = (0:19)' * 0.05;
            wave = rate(single("u[x + 2*dx, y] - u[x - 0.25, y]", "sin(2*pi*x)", periodic()), 0.05);
            tc.verifyEqual(wave, sin(2*pi*(x + 0.1)) - sin(2*pi*(x - 0.25)), "AbsTol", 1e-12);
            tc.verifyEqual(rate(single("u[x + 5, y]", "x"), 0.1), ones(11, 1), "AbsTol", 1e-12);
            tc.verifyEqual(rate(single("u[x/2, y]", "3*x"), 0.1), 1.5 * linspace(0, 1, 11)', "AbsTol", 1e-12);
        end

        function valuesElsewhereReadBothAxes(tc)
            spec = in2d(single("u[L_x - x, L_y - y]", "x + 10*y"));
            u = reshape(rate(spec, 0.25), 9, 5);
            [x, y] = ndgrid(linspace(0, 2, 9), linspace(0, 1, 5));
            tc.verifyEqual(u, 2 - x + 10*(1 - y), "AbsTol", 1e-12);
        end

        function valuesElsewhereAreTheSameAtPointsThatCouldMove(tc)
            for points = ["x + dx" "x - 0.3*L_x" "2*x"]
                still = rate(single("u[" + points + ", 0]", "sin(3*x)"), 0.1);
                moving = rate(single("u[" + points + " + t, 0]", "sin(3*x)"), 0.1);
                tc.verifyEqual(still, moving, "AbsTol", 1e-14);
            end
        end

        function oneSidedDerivativesOfAQuadratic(tc)
            % They are exact half a step away.
            x = linspace(0, 1, 11)';
            back = rate(single("u_xb", "x^2"), 0.1);
            forward = rate(single("u_xf", "x^2"), 0.1);
            tc.verifyEqual(back(2:end - 1), 2*(x(2:end - 1) - 0.05), "AbsTol", 1e-12);
            tc.verifyEqual(forward(2:end - 1), 2*(x(2:end - 1) + 0.05), "AbsTol", 1e-12);
        end

        function ghostValuesReplaceTheNodeBeyondTheEnd(tc)
            spec = single("3*dx", "1", struct("type", "ghost", "value", "3"));
            spec.diffusion = {'1'};
            tc.verifyEqual(rate(spec, 0.5), [9.5; 1.5; 9.5], "AbsTol", 1e-12);
        end

        function whiteNoiseHasTheVarianceOfAnOrnsteinUhlenbeckProcess(tc)
            % The mean over the domain obeys dm = -m dt + dW, as the noise has unit intensity.
            spec = single("-u + WhiteNoise", "0", periodic());
            spec.time.end = 2000;
            ode = discretised(spec, 0.25);
            sol = visualpdeResearch.solve(ode, dt=0.02, outputTimes=10:2:1998);
            tc.verifyEqual(sol.options.method, "forwardEuler");
            u = reshape(sol.fields.u, 5, []);
            tc.verifyEqual(var(mean(u(1:4, :), 1)), 0.5, "RelTol", 0.2);
            tc.verifyError(@() visualpdeResearch.solve(ode, method="RK45"), "visualpdeResearch:solve");
            tc.verifyError(@() visualpdeResearch.convergenceTest(ode.problem, [0.2 0.1]), ...
                "visualpdeResearch:convergence");
        end

        function aGrowingMaskStartsNewNodesFromTheValuesOutside(tc)
            % The boundary passes a node every 0.1. u = 2 outside, and grows at rate 1 inside.
            ode = discretised(masked(single("1", "0", dirichlet("2")), "x < 0.35 + t"), 0.1);
            sol = visualpdeResearch.solve(ode, dt=0.01, outputTimes=[0 0.2]);
            u = reshape(sol.fields.u, 11, 2);
            tc.verifyEqual(u(:, 1)', [2 0 0 0 2 2 2 2 2 2 2], "AbsTol", 1e-12);
            tc.verifyEqual(u(2:4, 2)', [0.2 0.2 0.2], "AbsTol", 1e-12);
            tc.verifyTrue(u(5, 2) > 2.1 && u(5, 2) < 2.2 && u(6, 2) > 2 && u(6, 2) < 2.1);
            tc.verifyEqual(u(7:end, 2)', 2 * ones(1, 5), "AbsTol", 1e-12);
            tc.verifyError(@() visualpdeResearch.solve(ode, method="BDF"), "visualpdeResearch:solve");
        end

        function undefinedPointsGiveUndefinedValues(tc)
            for side = {struct("type", "neumann", "value", "0"), periodic()}
                tc.verifyTrue(all(isnan(rate(single("u[sqrt(u - 2), y]", "0", side{1}), 0.1))));
            end
        end

        function malformedPointsAreRefused(tc)
            for text = ["u[x]" "u[x, y, x]" "u[u[x, y], y]"]
                tc.verifyError(@() rate(single(text, "0"), 0.1), "visualpdeResearch:expression");
            end
        end

        function gridSpacingAndTheOutermostNodesHaveNames(tc)
            tc.verifyEqual(rate(single("dx + exterior - interior", "0"), 0.25)', ...
                [1.25 -0.75 -0.75 -0.75 1.25], "AbsTol", 1e-12);
        end

        function whiteNoiseInsideAnIntegralIsStillNoise(tc)
            ode = discretised(single("Int(WhiteNoise)", "0", periodic()), 0.1);
            draw = ode.noise();
            drawn = draw(0.1);
            tc.verifyEqual(ode.rhs(0, ode.y0, drawn), ...
                0.1 * sum(drawn.WhiteNoise(1:end - 1)) * ones(10, 1), "RelTol", 1e-12);
        end

        function parametersMayReferToLaterOnes(tc)
            spec = single("a", "0");
            spec.parameters = struct("a", struct("value", "2*b"), "b", struct("value", "3"));
            tc.verifyEqual(rate(spec, 0.5), 6 * ones(3, 1));
            spec.parameters.b.value = "a";
            tc.verifyError(@() rate(spec, 0.5), "visualpdeResearch:expression");
        end
    end
end

function spec = single(reaction, ic, side)
% One species without diffusion on [0, 1].
arguments
    reaction
    ic
    side = struct("type", "neumann", "value", "0")
end
spec = struct("specVersion", visualpdeResearch.specVersion(), ...
    "domain", struct("dimension", 1, "shape", "box", "bounds", [0 1]), ...
    "species", struct("name", 'u', "kind", 'dynamic', "timescale", '1', ...
    "reaction", char(reaction), "initialCondition", char(ic), ...
    "boundaryConditions", struct("left", side, "right", side)), ...
    "diffusion", {{'0'}}, "time", struct("start", 0, "end", 1));
end

function spec = in2d(spec)
spec.domain.dimension = 2;
spec.domain.bounds = [0 2; 0 1];
spec.species.boundaryConditions.bottom = spec.species.boundaryConditions.left;
spec.species.boundaryConditions.top = spec.species.boundaryConditions.left;
end

function side = periodic()
side = struct("type", "periodic");
end

function side = dirichlet(value)
side = struct("type", "dirichlet", "value", value);
end

function spec = masked(spec, indicator)
spec.domain.shape = "mask";
spec.domain.mask = struct("indicator", indicator);
end

function ode = discretised(spec, spacing, gridType)
arguments
    spec
    spacing
    gridType = "vertex"
end
ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacing, gridType=gridType);
end

function u = initial(spec, varargin)
ode = discretised(spec, varargin{:});
fields = ode.fields(ode.t0, ode.y0);
u = fields.u;
end

function dydt = rate(spec, varargin)
ode = discretised(spec, varargin{:});
dydt = ode.rhs(ode.t0, ode.y0);
end
