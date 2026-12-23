classdef DerivativesTest < matlab.unittest.TestCase
    %DERIVATIVESTEST Derivatives of expressions, and equations that use the time step
    %   (docs/decisions/0018), mirroring python/tests/test_derivatives.py.

    methods (Test)
        function waysOfWritingADerivativeAgree(tc)
            pairs = ["(u)_x" "u_x"; "(u)_xx" "u_xx"; "(u)_xf" "u_xf"; "(u)_xb" "u_xb"; ...
                "(u)_xf2" "u_xf2"; "(u_x)_x" "(u)_xx"; "((u)_xf)_xb" "u_xx"; ...
                "(3*u + x)_x" "3*u_x + 1"; "(sin(x))_x" "sin(dx/2)/(dx/2)*cos(x)"; ...
                "sin(x)_x" "(sin(x))_x"; "(u_xx)_xx" "u_xxxx"];
            for side = {neumann("0") struct("type", "periodic") dirichlet("1")}
                for grid = ["vertex" "web"]
                    for k = 1:size(pairs, 1)
                        spec = single(pairs(k, 1) + " - (" + pairs(k, 2) + ")", ...
                            "cos(2*pi*x) + x*(1 - x)", side{1});
                        tc.verifyLessThan(max(abs(rate(spec, 0.1, grid))), 1e-8, pairs(k, 1));
                    end
                end
            end
        end

        function theFluxFormIsThatOfDiffusion(tc)
            spec = single("((1 + x)*u_x)_x", "2 + cos(2*pi*x)");
            solved = single("0", "2 + cos(2*pi*x)");
            solved.diffusion = {'1 + x'};
            difference = rate(spec, 0.0125) - rate(solved, 0.0125);
            tc.verifyLessThan(max(abs(difference(2:end - 1))), 1e-9);
        end

        function secondOrderOneSidedDerivativesAreExactForQuadraticsUpToTheEnds(tc)
            x = linspace(0, 1, 11)';
            for name = ["u_xf2" "u_xb2"]
                spec = single(name, "x^2");
                spec.species.boundaryConditions.right = neumann("2");
                tc.verifyEqual(rate(spec, 0.1), 2 * x, "AbsTol", 1e-12);
                % Dirichlet values are extrapolated quadratically. v reads u's derivative.
                both = single("0", "x^2", dirichlet("0"));
                both.species.boundaryConditions.right = dirichlet("1");
                both.species(2) = spec.species;
                both.species(2).name = 'v';
                both.species(2).initialCondition = '0';
                both.diffusion = {'0' '0'; '0' '0'};
                dydt = rate(both, 0.1);
                tc.verifyEqual(dydt(10:end), 2 * x, "AbsTol", 1e-11);
            end
        end

        function mixedDerivativesAreRightAtSidesAndCorners(tc)
            exact = rate(quadraticIn2d("4*x*y"), 0.25);
            tc.verifyEqual(rate(quadraticIn2d("u_xy"), 0.25), exact, "AbsTol", 1e-10);
            tc.verifyEqual(rate(quadraticIn2d("(u_y)_x"), 0.25), exact, "AbsTol", 1e-10);
            % A periodic axis meets another condition at its corners.
            spec = quadraticIn2d("u_xy - sin(pi/4)*4*2*y*cos(pi*x)");
            spec.species.initialCondition = 'sin(pi*x)*y^2';
            periodic = struct("type", "periodic");
            spec.species.boundaryConditions = struct("left", periodic, "right", periodic, ...
                "bottom", neumann("0"), "top", neumann("2*y*sin(pi*x)"));
            tc.verifyLessThan(max(abs(rate(spec, 0.25))), 1e-10);
        end

        function derivativesMirrorAtTheEdgeOfAMask(tc)
            % The domain ends at the node at 0.4, where u = x^2 has slope 0.8.
            spec = single("u_xf2 - 2*x", "x^2");
            spec.species.boundaryConditions.right = neumann("0.8");
            spec.domain.shape = "mask";
            spec.domain.mask = struct("indicator", "x < 0.45");
            tc.verifyLessThan(max(abs(rate(spec, 0.1))), 1e-12);
        end

        function derivativesReadOnlyTheInsideOfAMask(tc)
            % A disc has nodes whose diagonal neighbour alone is outside, where the field is zero.
            spec = quadraticIn2d("abs(u_xy) + abs((u)_xxyy)");
            spec.species.initialCondition = '5';
            for side = ["left" "right" "bottom" "top"]
                spec.species.boundaryConditions.(side) = neumann("0");
            end
            spec.domain.shape = "mask";
            spec.domain.mask = struct("indicator", "0.2 - (x - 1)^2 - (y - 0.5)^2");
            tc.verifyLessThan(max(abs(rate(spec, 0.1))), 1e-9);
        end

        function derivativesMoveTheCoordinatesWithinFunctions(tc)
            x = linspace(0, 1, 11)';
            f = @(x) exp(-(x - 0.5).^2);
            expected = (f(x + 0.05) - f(x - 0.05)) / 0.1;
            tc.verifyEqual(rate(single("(exp(-(x - 0.5)^2))_x", "0"), 0.1), expected, "AbsTol", 1e-12);
            % An initial condition may use them too, and so may a substitution.
            ode = discretised(single("0", "(exp(-(x - 0.5)^2))_x"), 0.1);
            tc.verifyEqual(ode.y0, expected, "AbsTol", 1e-12);
            spec = single("(f)_x", "0");
            spec.substitutions = struct("f", "Bump(0.5, 0, 0.4)");
            slope = rate(spec, 0.1);
            tc.verifyEqual(slope, -flip(slope), "AbsTol", 1e-12);
            tc.verifyGreaterThan(max(abs(slope)), 1);
            % A value elsewhere is read elsewhere again, and an integral is the same everywhere.
            elsewhere = rate(single("(u[x/2, y])_x", "x"), 0.1);
            tc.verifyEqual(elsewhere(2:end - 1), 0.5 * ones(9, 1), "AbsTol", 1e-12);
            tc.verifyEqual(rate(single("(x*Int(u))_x", "2"), 0.1), 2 * ones(11, 1), "AbsTol", 1e-12);
        end

        function jacobianPatternCoversDerivativesOfExpressions(tc)
            spec = quadraticIn2d("(u*(u_xx)_y)_x + u_yf2");
            spec.diffusion = {'1 + (u*u_x)_y'};
            ode = discretised(spec, 0.125);
            y = sin((1:numel(ode.y0))'.^2);
            base = ode.rhs(0, y);
            jac = zeros(numel(y), numel(y));
            for k = 1:numel(y)
                moved = y;
                moved(k) = moved(k) + 1e-6;
                jac(:, k) = ode.rhs(0, moved) - base;
            end
            tc.verifyLessThan(nnz(ode.jacSparsity()), 0.9 * numel(y)^2);
            tc.verifyFalse(any(jac ~= 0 & ~full(ode.jacSparsity()), "all"));
        end

        function whatHasNoDerivativeIsRefused(tc)
            for text = ["(WhiteNoise)_x" "(u)_y" "u_xy" "(u))_x" "(mystery)_x"]
                tc.verifyError(@() rate(single(text, "0"), 0.1), "visualpdeResearch:expression", text);
            end
            tc.verifyError(@() rate(single("0", "0", neumann("(u^2)_x")), 0.1), ...
                "visualpdeResearch:expression");
            for text = ["(u^2)_x" "u_xf2" "u_xxx"]
                prob = visualpdeResearch.problem(single(text, "0"));
                tc.verifyError(@() visualpdeResearch.discretise(prob, 0.1, space="spectral"), ...
                    "visualpdeResearch:notImplemented", text);
            end
        end

        function dtIsTheLengthOfEachStep(tc)
            % u' = dt adds h^2 in a step of length h. The outputs shorten some steps.
            ode = discretised(single("dt", "0"), 0.5);
            for method = ["forwardEuler" "midpoint" "rungeKutta4"]
                sol = visualpdeResearch.solve(ode, method=method, dt=0.1, outputTimes=[0.25 1]);
                tc.verifyEqual(sol.fields.u(1, :), [0.1^2*2 + 0.05^2, 0.1^2*9 + 0.05^2*2], "RelTol", 1e-9);
            end
        end

        function onlyFixedStepsSolveEquationsThatUseThem(tc)
            ode = discretised(single("-u/dt", "1"), 0.1);
            tc.verifyTrue(ode.usesDt);
            sol = visualpdeResearch.solve(ode, dt=0.1);
            tc.verifyEqual(sol.options.method, "rungeKutta4");
            for method = ["RK45" "BDF" "ETDRK4"]
                tc.verifyError(@() visualpdeResearch.solve(ode, method=method), "visualpdeResearch:solve");
            end
            tc.verifyError(@() ode.rhs(0, ode.y0), "visualpdeResearch:solve");
            % A boundary value has no step.
            tc.verifyError(@() rate(single("0", "0", neumann("dt")), 0.1), ...
                "visualpdeResearch:notImplemented");
        end

        function symplecticStepsHaveALengthButMustBeGivenIt(tc)
            spec = single("v", "1");
            spec.species(2) = spec.species;
            spec.species(2).name = 'v';
            spec.species(2).reaction = '-u*(1 + dt)';
            spec.species(2).initialCondition = '0';
            spec.diffusion = {'0' '0'; '0' '0'};
            ode = discretised(spec, 0.5);
            sol = visualpdeResearch.solve(ode, method="symplectic", dt=0.01, outputTimes=1);
            tc.verifyEqual(sol.fields.u(:, end), cos(sqrt(1.01)) * ones(3, 1), "RelTol", 1e-8);
            tc.verifyError(@() visualpdeResearch.solve(ode, method="symplectic"), "visualpdeResearch:solve");
        end

        function outputsCanUseDtWhenTheStepsAreFixed(tc)
            ode = discretised(single("0", "1"), 0.5);
            wanted = struct("scaled", struct("expression", "u/dt", "reduce", "mean"));
            sol = visualpdeResearch.solve(ode, method="forwardEuler", dt=0.1, outputTimes=1, quantities=wanted);
            tc.verifyEqual(sol.quantities.scaled, 10, "RelTol", 1e-12);
            tc.verifyError(@() visualpdeResearch.solve(ode, outputTimes=1, quantities=wanted), ...
                "visualpdeResearch:solve");
        end
    end
end

function side = neumann(value)
side = struct("type", "neumann", "value", value);
end

function side = dirichlet(value)
side = struct("type", "dirichlet", "value", value);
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

function spec = quadraticIn2d(reaction)
% A model of u = x^2 y^2 + x on [0, 2] by [0, 1], with its own normal derivatives on each side.
spec = single(reaction, "x^2*y^2 + x");
spec.domain.dimension = 2;
spec.domain.bounds = [0 2; 0 1];
spec.species.boundaryConditions = struct( ...
    "left", neumann("-(2*x*y^2 + 1)"), "right", neumann("2*x*y^2 + 1"), ...
    "bottom", neumann("-2*x^2*y"), "top", neumann("2*x^2*y"));
end

function ode = discretised(spec, spacing, gridType)
arguments
    spec
    spacing
    gridType = "vertex"
end
ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacing, gridType=gridType);
end

function dydt = rate(spec, varargin)
ode = discretised(spec, varargin{:});
dydt = ode.rhs(ode.t0, ode.y0);
end
