classdef CodeAnalyzerTest < matlab.unittest.TestCase
    %CODEANALYZERTEST Fail on any Code Analyzer issue in the package or the tests.
    %   Requires R2022b or later (codeIssues).

    methods (Test)
        function noIssues(tc)
            here = string(fileparts(mfilename("fullpath")));
            result = codeIssues([fullfile(here, "..", "+visualpdeResearch"), here]);
            issues = result.Issues;
            report = strjoin(compose("%s:%d %s", string(issues.FullFilename), ...
                issues.LineStart, string(issues.Description)), newline);
            tc.verifyEmpty(issues, report);
        end
    end
end
