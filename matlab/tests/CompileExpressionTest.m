classdef CompileExpressionTest < matlab.unittest.TestCase
    %COMPILEEXPRESSIONTEST Tests for compileExpression and the web's functions, mirroring
    %   python/tests/test_expressions.py.

    methods (Test)
        function caretIsPowerAndOperatorsAreElementwise(tc)
            u = [1 2];
            v = [3 4];
            tc.verifyEqual(evaluate("-u*v^2 + 0.037*(1.0 - u)", "u", u, "v", v), ...
                -u .* v.^2 + 0.037 * (1 - u), "AbsTol", 1e-14);
        end

        function wholePowersKeepTheirPrecedence(tc)
            u = [-1.5 0.5 2];
            tc.verifyEqual(evaluate("-u^3 + 2*(u - 1)^4 + sin(u)^5", "u", u), ...
                -u.^3 + 2 * (u - 1).^4 + sin(u).^5, "RelTol", 1e-13);
            tc.verifyEqual(evaluate("2^u^3 + u^3^2", "u", u), (2.^u).^3 + u.^6, "RelTol", 1e-13);
        end

        function partsThatNeverChangeAreKept(tc)
            x = [1 2 3];
            kept = struct("isFixed", @(names) names == "x", "keep", @keep);
            held = struct("v_u", 2);
            fn = visualpdeResearch.compileExpression("u*sin(x) + (u + x*(x + 1))", ["u" "x"], ...
                dictionary(string.empty, string.empty), @(~, ~, ~) "", [0 0], kept);
            tc.verifyEqual(numel(fieldnames(held)), 3);
            held.v_x = x;
            tc.verifyEqual(fn(held), 2 * sin(x) + 2 + x .* (x + 1), "AbsTol", 1e-14);

            function field = keep(~, evaluate)
                field = "kept" + numel(fieldnames(held));
                held.("v_" + field) = evaluate(struct("v_x", x));
            end
        end

        function userNamesShadowConstants(tc)
            tc.verifyEqual(evaluate("e + 1", "e", 2), 3);
            tc.verifyEqual(evaluate("e + pi"), exp(1) + pi, "AbsTol", 1e-14);
        end

        function substitutionsExpandInPlace(tc)
            subs = dictionary(["a" "b"], ["2*x" "a + 1"]);
            fn = visualpdeResearch.compileExpression("b^2", "x", subs);
            tc.verifyEqual(fn(struct("v_x", 3)), 49);
        end

        function cyclicSubstitutionsAreRefused(tc)
            subs = dictionary(["a" "b"], ["b" "a"]);
            tc.verifyError(@() visualpdeResearch.compileExpression("a", "x", subs), ...
                "visualpdeResearch:expression");
        end

        function unknownNamesAndSymbolsAreRefused(tc)
            tc.verifyError(@() visualpdeResearch.compileExpression("mystery", "x"), ...
                "visualpdeResearch:expression");
            tc.verifyError(@() visualpdeResearch.compileExpression("x ? 1", "x"), ...
                "visualpdeResearch:expression");
        end

        function heavisideIsTheWebSmoothstep(tc)
            s = [-1 -0.01 0 0.005 0.01 1];
            tc.verifyEqual(evaluate("H(s)", "s", s), [0 0 0.5 0.84375 1 1], "AbsTol", 1e-14);
            tc.verifyEqual(evaluate("H(s, 1)", "s", s + 1), evaluate("H(s)", "s", s), "AbsTol", 1e-14);
        end

        function clampSmoothstepAndAtanAreThoseOfGlsl(tc)
            s = [-1 0 0.25 0.5 1 2];
            tc.verifyEqual(evaluate("clamp(s, 0, 0.5)", "s", s), [0 0 0.25 0.5 0.5 0.5]);
            tc.verifyEqual(evaluate("smoothstep(0, 1, s)", "s", s), [0 0 0.15625 0.5 1 1], "AbsTol", 1e-14);
            s = [-2.5 -0.4 0.5 1.7 NaN];
            tc.verifyEqual(evaluate("step(0.5, s)", "s", s), [0 0 1 1 NaN]);
            tc.verifyEqual(evaluate("round(s)", "s", s), [-3 0 1 2 NaN]);
            tc.verifyEqual(evaluate("trunc(s)", "s", s), [-2 0 0 1 NaN]);
            tc.verifyEqual(evaluate("mix(2, 4, s)", "s", s), 2 + 2*s, "AbsTol", 1e-14);
            tc.verifyEqual(evaluate("log2(exp2(s)) + asinh(sinh(s))", "s", s), 2*s, "AbsTol", 1e-13);
            tc.verifyEqual(evaluate("atanh(tanh(s)) + acosh(cosh(s))", "s", s), s + abs(s), "AbsTol", 1e-12);
            tc.verifyEqual(evaluate("inversesqrt(exp2(s))^2", "s", s), 2.^-s, "RelTol", 1e-14);
            tc.verifyEqual(evaluate("atan(y, x) + atan(1)", "x", -1, "y", 1), pi, "AbsTol", 1e-14);
        end

        function powAndFractAreThoseOfGlsl(tc)
            tc.verifyEqual(evaluate("pow(s, 2)", "s", [1 2 3]), [1 4 9], "AbsTol", 1e-14);
            tc.verifyEqual(evaluate("fract(s)", "s", [-0.25 0 1.5]), [0.75 0 0.5], "AbsTol", 1e-14);
        end

        function bracketsNestDeeperThanMatlabAllows(tc)
            nested = "s";
            for k = 1:70
                nested = "min(" + nested + ", " + k + " + s*(1 - (0)))";
            end
            tc.verifyEqual(evaluate(nested + " + (" + nested + ")", "s", [1 2 3]), [2 4 6]);
            brackets = join(repmat("(", 1, 70), "") + "s" + join(repmat(" + 1)", 1, 70), "");
            tc.verifyEqual(evaluate("2*" + brackets, "s", [1 2 3]), 2 * [71 72 73]);
        end

        function indicatorAndMinMaxBroadcast(tc)
            x = [0 0.5 1];
            tc.verifyEqual(evaluate("ind(x > 0.25)", "x", x), [0 1 1]);
            tc.verifyEqual(evaluate("ind(x == 0.5) + ind(x != 0)", "x", x), [0 2 1]);
            tc.verifyEqual(evaluate("min(x, 0.6) + max(x, 0.2, 0.4)", "x", x), [0.4 1 1.6], ...
                "AbsTol", 1e-14);
        end

        function logicalOperatorsBindAsOnTheWeb(tc)
            % && binds tighter than ||, and both more loosely than comparisons.
            x = [0 1 2 3];
            tc.verifyEqual(evaluate("ind(x < 1 || x > 1 && x < 3)", "x", x), [1 0 1 0]);
            tc.verifyEqual(evaluate("ind((x < 1 || x > 1) && x < 2)", "x", x), [1 0 0 0]);
            tc.verifyEqual(evaluate("max(ind(x > 0 && a > 0), 0.5)", "x", x, "a", 1), [0.5 1 1 1]);
        end

        function bumpIsOneAtTheCentreAndZeroOutside(tc)
            x = [1 1.5 3];
            expected = [1 exp(1 - 4/3) 0];
            tc.verifyEqual(evaluate("Bump(1, 1, 1)", "x", x, "y", ones(1, 3)), expected, "AbsTol", 1e-14);
            % The two-argument form centres in y at L_y/2; in 1D the y offset vanishes.
            tc.verifyEqual(evaluate("Bump(1, 1)", "x", x, "y", ones(1, 3), "L_y", 2), expected, "AbsTol", 1e-14);
            tc.verifyEqual(evaluate("Bump(1, 5, 1)", "x", x), expected, "AbsTol", 1e-14);
        end

        function gaussMatchesTheBivariateNormalDensity(tc)
            [sx, sy, rho] = deal(0.5, 0.8, 0.3);
            zx = 0.3 / sx;
            zy = -0.2 / sy;
            density = exp(-(zx^2 - 2*rho*zx*zy + zy^2) / (2*(1 - rho^2))) / ...
                (2*pi*sx*sy*sqrt(1 - rho^2));
            tc.verifyEqual(evaluate("Gauss(0, 0, 0.5, 0.8, 0.3)", "x", 0.3, "y", -0.2), density, ...
                "RelTol", 1e-12);
        end
    end
end

function r = evaluate(text, varargin)
% Evaluate text with the given name-value pairs as its fields.
names = reshape(string(varargin(1:2:end)), 1, []);
env = struct();
for k = 1:numel(names)
    env.("v_" + names(k)) = varargin{2*k};
end
fn = visualpdeResearch.compileExpression(text, names);
r = fn(env);
end
