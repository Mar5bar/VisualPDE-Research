classdef RunTest < matlab.unittest.TestCase
    %RUNTEST Tests for visualpdeResearch.run, mirroring python/tests/test_run_directory.py.

    properties
        Root
        Directory
    end

    methods (TestClassSetup)
        function findRoot(tc)
            tc.Root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
        end
    end

    methods (TestMethodSetup)
        function makeDirectory(tc)
            tc.Directory = string(tempname);
            mkdir(tc.Directory);
            tc.addTeardown(@() rmdir(tc.Directory, "s"));
        end
    end

    methods (Test)
        function runWritesTheSolutionStatusAndProgress(tc)
            tc.writeText("spec.json", tc.heat());
            tc.write("run.json", struct("backend", "matlab", "spacing", 0.05));
            visualpdeResearch.run(tc.Directory);

            tc.verifyEqual(tc.read("status.json"), struct("state", 'done'));
            lines = splitlines(strtrim(string(fileread(fullfile(tc.Directory, "progress.jsonl")))));
            last = jsondecode(lines(end));
            tc.verifyEqual(last.t, 0.1, "AbsTol", 1e-12);
            tc.verifyEqual(last.fraction, 1, "AbsTol", 1e-12);
            result = fullfile(tc.Directory, "result.h5");
            T = h5read(result, "/species/T");
            tc.verifySize(T, [21 5]);
            tc.verifySize(h5read(result, "/x"), [21 1]);
            tc.verifyEqual(string(h5readatt(result, "/", "method")), "RK45");
            tc.verifyEqual(string(h5readatt(result, "/", "backend")), "matlab");

            spec = visualpdeResearch.loadSpec(fullfile(tc.Directory, "spec.json"));
            direct = visualpdeResearch.solve(visualpdeResearch.discretise( ...
                visualpdeResearch.problem(spec), 0.05));
            tc.verifyEqual(T, direct.fields.T, "AbsTol", 1e-12);
        end

        function runSaysWhatItSolvesAndHowItWent(tc)
            tc.writeText("spec.json", tc.heat());
            tc.write("run.json", struct("spacing", 0.05));
            lines = splitlines(strtrim(string(evalc("visualpdeResearch.run(tc.Directory)"))));
            spec = jsondecode(tc.heat());
            tc.verifyTrue(startsWith(lines(1), ...
                "Solving " + spec.title + " on a grid of 21 nodes, with the MATLAB"));
            tc.verifyTrue(startsWith(lines(end), "Solved from t = 0 to 0.1 in "));
            tc.verifyTrue(endsWith(lines(end), ...
                " s, with method RK45, gridType vertex, space finiteDifference, spacing 0.05, " + ...
                "rtol 1e-06, atol 1e-09."));
        end

        function twoDimensionalFieldsKeepASingleOutputTime(tc)
            spec = strrep(tc.example("gray-scott-2d"), "[[0, 100], [0, 100]]", "[[0, 40], [0, 20]]");
            tc.writeText("spec.json", spec);
            tc.write("run.json", struct("spacing", 1, "tEnd", 1, "outputTimes", {{1}}));
            visualpdeResearch.run(tc.Directory);
            info = h5info(fullfile(tc.Directory, "result.h5"), "/species/v");
            tc.verifyEqual(info.Dataspace.Size, [41 21 1]);
        end

        function readResultMatchesTheSolve(tc)
            tc.writeText("spec.json", tc.heat());
            tc.write("run.json", struct("spacing", 0.1, "gridType", "web", "method", "rungeKutta4", ...
                "dt", 1e-3, "tEnd", 0.02, "outputTimes", []));
            visualpdeResearch.run(tc.Directory);
            [sol, meta] = visualpdeResearch.readResult(fullfile(tc.Directory, "result.h5"));
            tc.verifyEqual(sol.t(end), 0.02, "AbsTol", 1e-12);
            tc.verifySize(sol.fields.T, [10 101]);
            tc.verifyEqual(sol.grid.axes{1}, (0.05:0.1:0.95)', "AbsTol", 1e-12);
            tc.verifyEqual(sol.options.method, "rungeKutta4");
            tc.verifyEqual(sol.options.gridType, "web");
            tc.verifyEqual(sol.options.dt, 1e-3);
            tc.verifyEqual(meta.backend, "matlab");
            tc.verifyEqual(meta.specVersion, visualpdeResearch.specVersion());
        end

        function failedRunRecordsTheError(tc)
            tc.writeText("spec.json", strrep(tc.heat(), '"end": 0.1', '"end": null'));
            tc.verifyError(@() visualpdeResearch.run(tc.Directory), "visualpdeResearch:solve");
            status = tc.read("status.json");
            tc.verifyEqual(status.state, 'failed');
            tc.verifySubstring(status.error, "tEnd");
            tc.verifyFalse(isfile(fullfile(tc.Directory, "result.h5")));
        end

        function unknownRunOptionsAreRefused(tc)
            tc.writeText("spec.json", tc.heat());
            tc.write("run.json", struct("mystery", 1));
            tc.verifyError(@() visualpdeResearch.run(tc.Directory), "visualpdeResearch:run");
        end
    end

    methods
        function text = heat(tc)
            text = tc.example("heat-1d");
        end

        function text = example(tc, name)
            % The spec's text: decoding and re-encoding would flatten its nested arrays.
            text = fileread(fullfile(tc.Root, "spec", "examples", name + ".json"));
        end

        function write(tc, name, content)
            tc.writeText(name, jsonencode(content));
        end

        function writeText(tc, name, text)
            fid = fopen(fullfile(tc.Directory, name), "w");
            fwrite(fid, text);
            fclose(fid);
        end

        function content = read(tc, name)
            content = jsondecode(fileread(fullfile(tc.Directory, name)));
        end
    end
end
