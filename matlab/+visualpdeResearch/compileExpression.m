function [fn, used] = compileExpression(text, allowed, substitutions, special)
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

arguments
    text (1,1) string
    allowed (1,:) string
    substitutions dictionary = dictionary(string.empty, string.empty)
    special function_handle = @(~, ~) ""
end

[code, used] = translate(text, allowed, substitutions, special, 0);
fn = str2func("@(v) visualpdeResearch.web.nanIfComplex(" + code + ")");
end

function [code, used] = translate(text, allowed, substitutions, special, depth)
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
            name = special(tok, args);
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
                parts(k) = parts(k) + "(v,";
                k = k + 1;
            end
        elseif any(tok == allowed)
            parts(k) = "v.v_" + tok;
            used(end + 1) = tok; %#ok<AGROW>
        elseif numEntries(substitutions) > 0 && isKey(substitutions, tok)
            [inner, innerUsed] = translate(substitutions(tok), allowed, substitutions, special, depth + 1);
            parts(k) = "(" + inner + ")";
            used = [used innerUsed]; %#ok<AGROW>
        elseif tok == "pi"
            parts(k) = "pi";
        elseif tok == "e"
            parts(k) = "exp(1)";
        else
            name = special(tok, []);
            if name == ""
                error("visualpdeResearch:expression", "Undefined name %s in %s", tok, text);
            end
            parts(k) = "v.v_" + name;
            used(end + 1) = name; %#ok<AGROW>
        end
    elseif ~isempty(regexp(tok, "^[\d.]", "once"))
        parts(k) = tok;
    else
        parts(k) = operator(tok, text);
    end
    k = k + 1;
end
code = join(parts, "");
used = reshape(unique(used), 1, []); % a row, for callers to loop over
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
builtin = ["sin" "cos" "tan" "asin" "acos" "atan" "exp" "log" "sqrt" "sinh" "cosh" "tanh" ...
    "abs" "sign" "floor" "ceil" "mod"];
% The web's own functions; min and max take any number of arguments, unlike MATLAB's.
web = dictionary(["H" "ind" "Bump" "Gauss" "fract" "pow" "min" "max"], ...
    ["H" "ind" "Bump" "Gauss" "fract" "pow" "minimum" "maximum"]);
if any(tok == builtin)
    name = tok;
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
