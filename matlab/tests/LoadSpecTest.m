classdef LoadSpecTest < matlab.unittest.TestCase
    %LOADSPECTEST Tests for visualpdeResearch.loadSpec.
    %   Run from the repository root with:  matlab -batch "addpath('matlab'); runtests('matlab/tests')"

    properties
        Root
    end

    methods (TestClassSetup)
        function findRoot(tc)
            tc.Root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
        end
    end

    methods (Test)
        function grayScottExample(tc)
            spec = visualpdeResearch.loadSpec(fullfile(tc.Root, "spec", "examples", "gray-scott-2d.json"));
            tc.verifyEqual(spec.domain.dimension, 2);
            tc.verifyEqual(string({spec.species.name}), ["u" "v"]);
            tc.verifySize(spec.diffusion, [2 2]);
            tc.verifyEqual(spec.diffusion{2, 2}, '0.04/D');
        end

        function singleSpeciesExample(tc)
            spec = visualpdeResearch.loadSpec(fullfile(tc.Root, "spec", "examples", "heat-1d.json"));
            tc.verifySize(spec.diffusion, [1 1]);
            tc.verifyEqual(spec.species(1).boundaryConditions.left.type, 'neumann');
        end

        function everyPresetFixtureLoads(tc)
            files = dir(fullfile(tc.Root, "fixtures", "presets", "*.json"));
            tc.assumeNotEmpty(files, "Run scripts/sync_fixtures.sh first.");
            for k = 1:numel(files)
                f = fullfile(files(k).folder, files(k).name);
                spec = tc.verifyWarningFree(@() loadQuietly(f), files(k).name); %#ok<NASGU>
            end
        end

        function anisotropicAndMixedSpecies(tc)
            spec = jsondecode(fileread(fullfile(tc.Root, "spec", "examples", "gray-scott-2d.json")));
            spec.diffusion = {{'1', '0'}; {{'2'; '3'}, '0.5'}};
            % Only the second species has the optional timescale field.
            sp = num2cell(spec.species);
            sp{2}.timescale = '2';
            spec.species = sp;
            f = [tempname '.json'];
            cleanup = onCleanup(@() delete(f));
            fid = fopen(f, 'w'); fwrite(fid, jsonencode(spec)); fclose(fid);
            out = visualpdeResearch.loadSpec(f);
            tc.verifyEqual(out.diffusion{1, 1}, '1');
            tc.verifyEqual(out.diffusion{2, 1}, ["2" "3"]);
            tc.verifyEqual(out.diffusion{2, 2}, '0.5');
            tc.verifyEqual({out.species.timescale}, {'1', '2'});
        end

        function rejectsAParameterNamedLikeASubstitution(tc)
            spec = jsondecode(fileread(fullfile(tc.Root, "spec", "examples", "gray-scott-2d.json")));
            spec.substitutions = struct("a", "2");
            f = [tempname '.json'];
            cleanup = onCleanup(@() delete(f));
            fid = fopen(f, 'w'); fwrite(fid, jsonencode(spec)); fclose(fid);
            tc.verifyError(@() visualpdeResearch.loadSpec(f), "visualpdeResearch:names");
        end

        function rejectsUnknownVersion(tc)
            f = [tempname '.json'];
            cleanup = onCleanup(@() delete(f));
            txt = fileread(fullfile(tc.Root, "spec", "examples", "heat-1d.json"));
            fid = fopen(f, 'w'); fwrite(fid, strrep(txt, '"0.1.2"', '"0.3.0"')); fclose(fid);
            tc.verifyError(@() visualpdeResearch.loadSpec(f), "visualpdeResearch:version");
        end

        function rejectsMissingSide(tc)
            f = [tempname '.json'];
            cleanup = onCleanup(@() delete(f));
            spec = jsondecode(fileread(fullfile(tc.Root, "spec", "examples", "heat-1d.json")));
            spec.species.boundaryConditions = rmfield(spec.species.boundaryConditions, "right");
            fid = fopen(f, 'w'); fwrite(fid, jsonencode(spec)); fclose(fid);
            tc.verifyError(@() visualpdeResearch.loadSpec(f), "visualpdeResearch:sides");
        end
    end
end

function spec = loadQuietly(f)
s = warning("off", "visualpdeResearch:features");
restore = onCleanup(@() warning(s));
spec = visualpdeResearch.loadSpec(f);
end
