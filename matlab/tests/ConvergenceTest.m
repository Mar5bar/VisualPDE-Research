classdef ConvergenceTest < matlab.unittest.TestCase
    %CONVERGENCETEST Tests for convergenceTest, mirroring python/tests/test_convergence.py.

    properties
        Root
    end

    methods (TestClassSetup)
        function findRoot(tc)
            tc.Root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
        end
    end

    methods (Test)
        function theHeatEquationConvergesAtSecondOrder(tc)
            result = visualpdeResearch.convergenceTest(tc.heat(), [0.04 0.02 0.01], ...
                rtol=1e-11, atol=1e-13);
            tc.verifySize(result.differences.T, [1 2]);
            tc.verifyEqual(result.orders.T, 2, "AbsTol", 0.1);
            tc.verifyLessThanOrEqual(result.rmsDifferences.T, result.differences.T);
            tc.verifyEqual(result.rmsOrders.T, 2, "AbsTol", 0.1);
        end

        function gridsNeedntNest(tc)
            % The vertex grids have 33, 67, 133 and 267 steps, so no grid's nodes contain
            % another's. Interpolating between them adds noise to the coarser orders.
            result = visualpdeResearch.convergenceTest(tc.heat(), [0.03 0.015 0.0075 0.00375], ...
                rtol=1e-12, atol=1e-14);
            tc.verifyEqual(cellfun(@(s) numel(s.grid.axes{1}) - 1, result.solutions), [33 67 133 267]);
            tc.verifyEqual(result.orders.T(end), 2, "AbsTol", 0.05);
        end

        function rectanglesConvergeAtSecondOrder(tc)
            % A rectangle, so that swapping the axes anywhere would fail.
            spec = tc.example("heat-1d");
            spec.domain = struct("dimension", 2, "shape", "box", "bounds", [0 1; 0 2]);
            spec.species(1).initialCondition = 'cos(m*pi*x/L_x)*cos(pi*y/L_y)';
            neumann = struct("type", "neumann", "value", "0");
            spec.species(1).boundaryConditions = struct("left", neumann, "right", neumann, ...
                "bottom", neumann, "top", neumann);
            result = visualpdeResearch.convergenceTest(visualpdeResearch.problem(spec), ...
                [0.1 0.05 0.025], rtol=1e-11, atol=1e-13);
            tc.verifySize(result.solutions{1}.fields.T, [11 21 numel(result.solutions{1}.t)]);
            tc.verifyEqual(result.orders.T, 2, "AbsTol", 0.1);
        end

        function webGridsRefineTheSpecsSpacingExactly(tc)
            % Measured from the nodes, 0.2 on [0, 5] is 0.20000000000000004, and refining that
            % would give 49 and 99 cells.
            spec = tc.example("heat-1d");
            spec.domain.bounds = [0 5];
            spec.discretisation.spacing = 0.2;
            result = visualpdeResearch.convergenceTest(visualpdeResearch.problem(spec), ...
                gridType="web", rtol=1e-8, atol=1e-10);
            tc.verifyEqual(cellfun(@(s) numel(s.grid.axes{1}), result.solutions), [25 50 100]);
        end

        function fixedStepSchemesScaleDtWithTheSquareOfTheSpacing(tc)
            result = visualpdeResearch.convergenceTest(tc.heat(), [0.04 0.02 0.01], ...
                method="forwardEuler", dt=4e-4);
            tc.verifyEqual(cellfun(@(s) s.options.dt, result.solutions), [4e-4 1e-4 2.5e-5], ...
                "RelTol", 1e-12);
            tc.verifyEqual(result.orders.T, 2, "AbsTol", 0.1);
        end

        function spacingsDefaultToTheSpecsHalvedTwice(tc)
            spec = tc.example("heat-1d");
            spec.discretisation.spacing = 0.05;
            result = visualpdeResearch.convergenceTest(visualpdeResearch.problem(spec), ...
                rtol=1e-8, atol=1e-10);
            tc.verifyEqual(result.spacings, [0.05 0.025 0.0125], "RelTol", 1e-12);
        end

        function spacingsMustDecrease(tc)
            for spacings = {0.1, [0.05 0.1], [0.1 0], [0.1 0.1]}
                tc.verifyError(@() visualpdeResearch.convergenceTest(tc.heat(), spacings{1}), ...
                    "visualpdeResearch:convergence");
            end
        end

        function solutionsMustEndTogether(tc)
            ode = visualpdeResearch.discretise(tc.heat(), 0.1);
            early = visualpdeResearch.solve(ode, tEnd=0.05);
            late = visualpdeResearch.solve(ode, tEnd=0.1);
            tc.verifyError(@() visualpdeResearch.compareSolutions(ode.problem, {early, late}), ...
                "visualpdeResearch:convergence");
        end

        function anExactSolutionHasNoDifferences(tc)
            % With k = 1, u = x^2 + 2t is exact for second-order finite differences, so every
            % difference is zero.
            spec = tc.example("heat-1d");
            spec.species(1).initialCondition = 'x^2';
            spec.species(1).boundaryConditions.right.value = '2';
            result = visualpdeResearch.convergenceTest(visualpdeResearch.problem(spec), ...
                [0.1 0.05 0.025], rtol=1e-12, atol=1e-14);
            tc.verifyLessThan(result.differences.T, 1e-9);
        end
    end

    methods
        function spec = example(tc, name)
            spec = visualpdeResearch.loadSpec(fullfile(tc.Root, "spec", "examples", name + ".json"));
        end

        function prob = heat(tc)
            prob = visualpdeResearch.problem(tc.example("heat-1d"));
        end
    end
end
