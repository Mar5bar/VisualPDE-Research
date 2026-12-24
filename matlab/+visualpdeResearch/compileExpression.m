function [fn, used] = compileExpression(text, allowed, substitutions, special, shift, kept)
%COMPILEEXPRESSION Compile a web-syntax expression into a function of named fields.
%   [fn, used] = visualpdeResearch.compileExpression(text, allowed, substitutions) translates
%   text (spec/README.md) into fn = @(v) ..., which reads each name n from the field v.v_n,
%   and returns the names it uses. The prefix keeps every name a valid field name.
%
%   allowed lists the names the expression may use. They shadow the constants pi and e.
%   substitutions maps names to expressions that are expanded in place.
%
%   special, if given, handles what can't be evaluated node by node, by naming a field that
%   holds its value. special("Int", f) is Int(f), special(u, [a b]) is u[a, b] or, for an
%   image, u(a, b), and special(name, []) is a name that isn't in allowed; it returns "" for
%   one it doesn't know.
%
%   Derivatives of expressions, such as (D*u_x)_x, are differences of the expression evaluated
%   some half steps away along each axis (docs/decisions/0018). There, special takes the shift as
%   its last argument, also for names in allowed, and returns "" for one that is the same
%   everywhere. shift evaluates the whole expression that far away.
%
%   kept, if given, computes the parts of the expression that never change once and for all
%   (docs/decisions/0019). It has fields isFixed, a function that says which of some names have
%   values that never change, and keep: keep(code, evaluate) names a field that holds the value
%   of a part, evaluate(v), or returns "" if it isn't worth keeping.

arguments
    text (1,1) string
    allowed (1,:) string
    substitutions dictionary = dictionary(string.empty, string.empty)
    special function_handle = @(~, ~, ~) ""
    shift (1,2) double = [0 0]
    kept struct = struct([])
end

[code, used] = translate(text, allowed, substitutions, special, 0, shift);
code = "visualpdeResearch.web.nanIfComplex(" + code + ")";
if ~isempty(kept)
    code = withKeptParts(char(code), kept);
end
fn = asFunction(code);
end

function code = withKeptParts(text, kept)
% Replace the largest bracketed parts that read only fields that never change.
[starts, names] = regexp(text, 'v\.v_(\w+)', "start", "tokens");
code = string(text);
if isempty(starts)
    return
end
changing = zeros(1, numel(text));
changing(starts(~kept.isFixed(string([names{:}])))) = 1;
changesBefore = cumsum(changing);
depth = cumsum((text == '(') - (text == ')'));
code = "";
next = 1;
for open = find(text == '(')
    if open < next
        continue
    end
    closing = open - 1 + find(depth(open:end) < depth(open), 1);
    if changesBefore(closing) > changesBefore(open)
        continue
    end
    name = regexp(text(max(1, open - 60):open - 1), '[A-Za-z][\w.]*$', "match", "once");
    first = open - numel(name);
    part = string(text(first:closing));
    if endsWith(name, "web.moved") || ~contains(part, ["v.v_" "(v,"])
        continue
    end
    field = kept.keep(part, @(v) feval(asFunction(part), v));
    if field ~= ""
        code = code + text(next:first - 1) + "v.v_" + field;
        next = closing + 1;
    end
end
code = code + text(next:end);
end

function fn = asFunction(code)
% The function of v that evaluates translated code. MATLAB nests brackets at most 32 deep, so
% deeper brackets, such as those of min(min(min(...))), are split into functions of their own.
deepest = 30;
text = char(code);
depth = cumsum((text == '(') - (text == ')'));
if max(depth) <= deepest
    fn = str2func("@(v) " + code);
    return
end
level = deepest / 2;
parts = {};
outer = "";
next = 1;
for open = find(text == '(' & depth == level)
    closing = open - 1 + find(depth(open:end) < level, 1);
    if max(depth(open:closing)) <= deepest
        continue
    end
    % A function's name goes with its brackets, which may hold several arguments.
    name = regexp(text(1:open - 1), '[A-Za-z][\w.]*$', "match", "once");
    first = open - numel(name);
    parts{end + 1} = asFunction(string(text(first:closing))); %#ok<AGROW>
    outer = outer + text(next:first - 1) + "parts{" + numel(parts) + "}(v)";
    next = closing + 1;
end
whole = str2func("@(v, parts) " + outer + text(next:end));
fn = @(v) whole(v, parts);
end

function [code, used] = translate(text, allowed, substitutions, special, depth, shift)
if depth > numEntries(substitutions)
    error("visualpdeResearch:expression", ...
        "The substitutions refer to each other in a cycle: %s", strjoin(keys(substitutions), ", "));
end
tokens = regexp(text, '\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?|[A-Za-z_]\w*|<=|>=|==|!=|&&|\|\||\S', "match");
parts = strings(1, numel(tokens));
used = string.empty;
k = 1;
while k <= numel(tokens)
    tok = tokens(k);
    [suffix, last] = derivativeSuffix(tokens, k);
    if suffix ~= ""
        operand = strjoin(tokens(k:last - 1), " ");
        [parts(k), inner] = differentiated(operand, suffix);
        used = [used inner]; %#ok<AGROW>
        k = last + 1;
        continue
    end
    if ~isempty(regexp(tok, "^[A-Za-z_]", "once"))
        next = "";
        if k < numel(tokens)
            next = tokens(k + 1);
        end
        isImage = ~any(tok == allowed) && ~isempty(regexp(tok, "^I_[ST][RGBA]?$", "once"));
        if next == "[" || (next == "(" && (tok == "Int" || isImage))
            [args, last] = bracketed(tokens, k + 1, text);
            if next == "[" && (numel(args) ~= 2 || any(contains(args, ["[" ","])))
                error("visualpdeResearch:expression", ...
                    "Write a value elsewhere as %s[X, Y], without brackets or commas inside: %s", ...
                    tok, text);
            end
            name = special(tok, args, shift);
            if name == ""
                error("visualpdeResearch:expression", "Can't evaluate %s%s...) in %s", tok, next, text);
            end
            parts(k) = "v.v_" + name;
            used(end + 1) = name; %#ok<AGROW>
            k = last;
        elseif next == "("
            parts(k) = functionName(tok, text);
            if any(tok == ["Bump" "Gauss"])
                % These read the coordinates from the fields as well as their arguments.
                fields = "v";
                if any(shift)
                    fields = "visualpdeResearch.web.moved(v," + mat2str(shift) + ")";
                end
                parts(k) = parts(k) + "(" + fields + ",";
                k = k + 1;
            end
        elseif any(tok == allowed) && any(shift) && any(tok == ["x" "y"])
            parts(k) = compose("(v.v_%s+(%g)*v.v_d%s)", tok, shift(tok == ["x" "y"]) / 2, tok);
            used = [used tok "d" + tok]; %#ok<AGROW>
        elseif any(tok == allowed)
            name = tok;
            if any(shift)
                moved = special(tok, [], shift);
                if moved ~= ""
                    name = moved;
                end
            end
            parts(k) = "v.v_" + name;
            used(end + 1) = name; %#ok<AGROW>
        elseif numEntries(substitutions) > 0 && isKey(substitutions, tok)
            [inner, innerUsed] = translate(substitutions(tok), allowed, substitutions, special, depth + 1, shift);
            parts(k) = "(" + inner + ")";
            used = [used innerUsed]; %#ok<AGROW>
        elseif tok == "pi"
            parts(k) = "pi";
        elseif tok == "e"
            parts(k) = "exp(1)";
        else
            name = special(tok, [], shift);
            if name == ""
                error("visualpdeResearch:expression", "Undefined name %s in %s", tok, text);
            end
            parts(k) = "v.v_" + name;
            used(end + 1) = name; %#ok<AGROW>
        end
    elseif ~isempty(regexp(tok, "^[\d.]", "once"))
        parts(k) = tok;
    elseif tok == "^" && k < numel(tokens) && ~isempty(regexp(tokens(k + 1), "^[3-8]$", "once")) ...
            && operandStart(tokens, k) > 0
        first = operandStart(tokens, k);
        parts(first) = "visualpdeResearch.web.wholePower(" + parts(first);
        parts(k) = "," + tokens(k + 1) + ")";
        k = k + 1;
    else
        parts(k) = operator(tok, text);
    end
    k = k + 1;
end
code = join(parts, "");
used = reshape(unique(used), 1, []); % a row, for callers to loop over

    function [total, names] = differentiated(operand, suffix)
        % The difference that approximates a derivative of an expression.
        axisNames = ["x" "y"];
        [offsets, weights, orders] = visualpdeResearch.nodeWeights(suffix, [0 0], true);
        missing = axisNames(orders > 0 & ~ismember(axisNames, allowed));
        if ~isempty(missing)
            error("visualpdeResearch:expression", "The domain has no %s, in %s", missing(1), text);
        end
        terms = strings(1, numel(weights));
        names = "d" + axisNames(orders > 0);
        for j = 1:numel(weights)
            [term, reads] = translate( ...
                operand, allowed, substitutions, special, depth, shift + offsets(j, :));
            terms(j) = compose("(%.17g).*(%s)", weights(j), term);
            names = [names reads]; %#ok<AGROW>
        end
        if any(startsWith(names, ["RAND" "WhiteNoise"]))
            error("visualpdeResearch:expression", ...
                "Random fields have no derivatives, in %s", text);
        end
        steps = compose("v.v_d%s.^%d", axisNames(:), orders(:));
        total = "((" + strjoin(terms, "+") + ")./(" + strjoin(steps(orders > 0), ".*") + "))";
    end
end

function first = operandStart(tokens, k)
% The token at which the operand of the power at token k starts, or 0 if it isn't a name or a
% bracket, or is itself a power, as MATLAB's powers associate from the left.
first = k - 1;
if first > 0 && tokens(first) == ")"
    depth = cumsum((tokens == "(") - (tokens == ")"));
    first = find(tokens == "(" & depth == depth(k) + 1 & (1:numel(tokens)) < k, 1, "last");
    if first > 1 && ~isempty(regexp(tokens(first - 1), "^[A-Za-z]", "once"))
        first = first - 1;
    end
elseif first == 0 || isempty(regexp(tokens(first), "^[A-Za-z]", "once"))
    first = 0;
end
if any(tokens(max(first - 2, 1):max(first - 1, 0)) == "^")
    first = 0;
end
end

function [suffix, last] = derivativeSuffix(tokens, first)
% The suffix of a derivative of an expression that starts at a token, as in (D*u_x)_x or
% sin(u)_x, and where it is. The suffix is "" if there is none.
suffix = "";
last = first;
open = first;
if tokens(first) ~= "("
    open = first + 1;
    isCall = open <= numel(tokens) && tokens(open) == "(" && ...
        ~isempty(regexp(tokens(first), "^[A-Za-z]", "once"));
    if ~isCall
        return
    end
end
depth = cumsum((tokens == "(") - (tokens == ")"));
closing = find(depth < depth(open) & (1:numel(tokens)) > open, 1);
if isempty(closing) || closing == numel(tokens)
    return
end
if ~isempty(regexp(tokens(closing + 1), "^_([xy]([fb]2?)?)+$", "once"))
    last = closing + 1;
    suffix = extractAfter(tokens(last), 1);
end
end

function [args, last] = bracketed(tokens, first, text)
% The arguments in the brackets that open at a token, and the token that closes them.
depth = cumsum(ismember(tokens, ["(" "["]) - ismember(tokens, [")" "]"]));
last = find(depth < depth(first) & (1:numel(tokens)) > first, 1);
if isempty(last)
    error("visualpdeResearch:expression", "Unclosed bracket in %s", text);
end
commas = find(tokens == "," & depth == depth(first));
edges = [first commas(commas > first & commas < last) last];
args = strings(1, numel(edges) - 1);
for k = 1:numel(args)
    args(k) = strjoin(tokens(edges(k) + 1:edges(k + 1) - 1), " ");
end
end

function name = functionName(tok, text)
builtin = ["sin" "cos" "tan" "asin" "acos" "exp" "log" "sqrt" "sinh" "cosh" "tanh" ...
    "abs" "sign" "floor" "ceil" "mod" "round" "log2" "asinh" "acosh" "atanh"];
% The web's own functions; min and max take any number of arguments, unlike MATLAB's.
web = dictionary( ...
    ["H" "ind" "Bump" "Gauss" "fract" "pow" "min" "max" "atan" "clamp" "smoothstep" "step" "mix" "inversesqrt"], ...
    ["H" "ind" "Bump" "Gauss" "fract" "pow" "minimum" "maximum" "atan" "clamp" "smoothstep" "step" "mix" "inversesqrt"]);
renamed = dictionary(["trunc" "exp2"], ["fix" "pow2"]);
if any(tok == builtin)
    name = tok;
elseif isKey(renamed, tok)
    name = renamed(tok);
elseif isKey(web, tok)
    name = "visualpdeResearch.web." + web(tok);
else
    error("visualpdeResearch:expression", "Unknown function %s in %s", tok, text);
end
end

function op = operator(tok, text)
translated = dictionary(["*" "/" "^" "!=" "&&" "||"], [".*" "./" ".^" "~=" "&" "|"]);
if isKey(translated, tok)
    op = translated(tok);
elseif any(tok == ["+" "-" "(" ")" "," "<" ">" "<=" ">=" "=="])
    op = tok;
else
    error("visualpdeResearch:expression", "Unsupported symbol %s in %s", tok, text);
end
end
