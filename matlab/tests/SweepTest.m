classdef SweepTest < matlab.unittest.TestCase
    %SWEEPTEST Quantities and parameter sweeps, mirroring python/tests/test_sweeps.py.

    properties
        Spec
        Directory
    end

    methods (TestMethodSetup)
        function makeDirectory(tc)
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
            tc.Spec = fullfile(root, "spec", "examples", "heat-1d.json");
            tc.Directory = string(tempname);
            mkdir(tc.Directory);
            tc.addTeardown(@() rmdir(tc.Directory, "s"));
        end
    end

    methods (Test)
        function quantitiesReduceAnExpressionOverTheDomain(tc)
            % T = cos(2 pi x) at the start, so T^2 has mean 1/2.
            ode = tc.heat(0.05);
            value = @(expression, reduce) feval(ode.quantity(expression, reduce), ode.t0, ode.y0);
            tc.verifyEqual(value("3*x", "integral"), 1.5, "AbsTol", 1e-12);
            tc.verifyEqual(value("T^2", "mean"), 0.5, "AbsTol", 1e-12);
            tc.verifyEqual(value("T", "max"), 1, "AbsTol", 1e-12);
            tc.verifyEqual(value("T_x", "min"), -sin(2*pi*0.05)/0.05, "RelTol", 1e-12);
            tc.verifyEqual(value("2", "mean"), 2, "AbsTol", 1e-12);
            tc.verifyEqual(value("T", "std"), sqrt(0.5), "AbsTol", 1e-12);
            tc.verifyError(@() ode.quantity("T", "median"), "visualpdeResearch:quantity");
            tc.verifyError(@() ode.quantity("mystery", "mean"), "visualpdeResearch:expression");
        end

        function solveMeasuresQuantitiesAtEveryOutputTime(tc)
            sol = visualpdeResearch.solve(tc.heat(0.05), quantities=peak());
            tc.verifyEqual(sol.quantities.peak, max(sol.fields.T, [], 1), "AbsTol", 1e-14);
        end

        function aRunCanChangeValuesAndKeepOnlyTheFinalState(tc)
            copyfile(tc.Spec, fullfile(tc.Directory, "spec.json"));
            options = struct("spacing", 0.05, "parameters", struct("k", 0.1), ...
                "quantities", peak(), "fields", "final");
            writelines(jsonencode(options), fullfile(tc.Directory, "run.json"));
            visualpdeResearch.run(tc.Directory);
            path = fullfile(tc.Directory, "result.h5");
            sol = visualpdeResearch.readResult(path);
            [t, quantities] = visualpdeResearch.readQuantities(path);
            tc.verifySize(sol.fields.T, [21 1]);
            tc.verifyEqual(sol.t, t(end));
            tc.verifySize(quantities.peak, size(t));
            tc.verifyEqual(quantities.peak(end), exp(-0.1 * (2*pi)^2 * t(end)), "AbsTol", 3e-3);
        end

        function gridSamplesVaryTheLastParameterFastest(tc)
            samples = visualpdeResearch.gridSamples(["k" "m"], {[0.5 1], [1 2 3]});
            tc.verifyEqual(samples.samples, [0.5 1; 0.5 2; 0.5 3; 1 1; 1 2; 1 3]);
            tc.verifyEqual(samples.design.shape, [2 3]);
            one = visualpdeResearch.gridSamples("k", {[1 2]});
            tc.verifyEqual(one.samples, [1; 2]);
        end

        function aSweepSolvesEveryCombination(tc)
            tc.write(visualpdeResearch.gridSamples(["k" "m"], {[0.5 1], [1 2 3]}), struct("spacing", 0.02));
            visualpdeResearch.sweep(tc.Directory, workers=0);
            result = visualpdeResearch.readSweep(tc.Directory);
            tc.verifyEqual(result.parameters, ["k" "m"]);
            k = result.samples(:, 1);
            m = result.samples(:, 2);
            tc.verifyEqual(result.quantities.peak, exp(-k .* (m*pi).^2 .* result.t), "AbsTol", 2e-3);
            tc.verifyEqual(result.errors, strings(1, 6));
            status = jsondecode(fileread(fullfile(tc.Directory, "status.json")));
            tc.verifyEqual(status, struct("state", 'done', "failed", 0));
        end

        function aFailedRunLeavesAGapAndRunningAgainSolvesOnlyWhatIsMissing(tc)
            % Forward Euler is unstable for the larger k.
            options = struct("spacing", 0.1, "method", "forwardEuler", "dt", 4e-3, ...
                "tEnd", 20, "outputTimes", {{20}});
            tc.write(visualpdeResearch.gridSamples("k", {[1000 1]}), options);
            visualpdeResearch.sweep(tc.Directory, workers=0);
            result = visualpdeResearch.readSweep(tc.Directory);
            tc.verifySubstring(result.errors(1), "blew up");
            tc.verifyEqual(result.errors(2), "");
            tc.verifyEqual(isnan(result.quantities.peak), [true; false]);

            kept = fullfile(tc.Directory, "runs", "0002", "result.h5");
            before = dir(kept).datenum;
            pause(1.1);
            tc.write(visualpdeResearch.gridSamples("k", {[0.5 1]}), options);
            visualpdeResearch.sweep(tc.Directory, workers=0);
            tc.verifyEqual(visualpdeResearch.readSweep(tc.Directory).errors, ["" ""]);
            tc.verifyEqual(dir(kept).datenum, before);
        end

        function mistakesInASweepAreReported(tc)
            tc.write(visualpdeResearch.gridSamples("mystery", {1}), struct());
            tc.verifyError(@() visualpdeResearch.sweep(tc.Directory), "visualpdeResearch:sweep");
            ofTime = struct("t", struct("expression", "T", "reduce", "max"));
            visualpdeResearch.writeSweep(tc.Directory, tc.Spec, ...
                visualpdeResearch.gridSamples("k", {[1 2]}), ofTime);
            tc.verifyError(@() visualpdeResearch.sweep(tc.Directory), "visualpdeResearch:quantity");
            tc.write(visualpdeResearch.gridSamples("k", {[1 2]}), struct("method", "mystery"));
            tc.verifyError(@() visualpdeResearch.sweep(tc.Directory, workers=0), "visualpdeResearch:sweep");
            status = jsondecode(fileread(fullfile(tc.Directory, "status.json")));
            tc.verifyEqual(status.state, 'failed');
        end
    end

    methods
        function ode = heat(tc, spacing)
            spec = visualpdeResearch.loadSpec(tc.Spec);
            ode = visualpdeResearch.discretise(visualpdeResearch.problem(spec), spacing);
        end

        function write(tc, samples, options)
            visualpdeResearch.writeSweep(tc.Directory, tc.Spec, samples, peak(), options);
        end
    end
end

function quantities = peak()
quantities = struct("peak", struct("expression", "T", "reduce", "max"));
end
