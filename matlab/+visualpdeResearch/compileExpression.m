function [fn, used] = compileExpression(text, allowed, substitutions)
%COMPILEEXPRESSION Compile a web-syntax expression into a function of named fields.
%   [fn, used] = visualpdeResearch.compileExpression(text, allowed, substitutions) translates
%   text (spec/README.md) into fn = @(v) ..., which reads each name n from the field v.v_n,
%   and returns the names it uses. The prefix keeps every name a valid field name.
%
%   allowed lists the names the expression may use. They shadow the constants pi and e.
%   substitutions maps names to expressions that are expanded in place.

arguments
    text (1,1) string
    allowed (1,:) string
    substitutions dictionary = dictionary(string.empty, string.empty)
end

[code, used] = translate(text, allowed, substitutions, 0);
fn = str2func("@(v) visualpdeResearch.web.nanIfComplex(" + code + ")");
end

function [code, used] = translate(text, allowed, substitutions, depth)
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
        if k < numel(tokens) && tokens(k + 1) == "("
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
            [inner, innerUsed] = translate(substitutions(tok), allowed, substitutions, depth + 1);
            parts(k) = "(" + inner + ")";
            used = [used innerUsed]; %#ok<AGROW>
        elseif tok == "pi"
            parts(k) = "pi";
        elseif tok == "e"
            parts(k) = "exp(1)";
        elseif any(tok == ["interior" "exterior"])
            error("visualpdeResearch:notImplemented", ...
                "The web's interior and exterior are not supported: %s", text);
        else
            error("visualpdeResearch:expression", "Undefined name %s in %s", tok, text);
        end
    elseif ~isempty(regexp(tok, "^[\d.]", "once"))
        parts(k) = tok;
    else
        parts(k) = operator(tok, text);
    end
    k = k + 1;
end
code = join(parts, "");
used = unique(used);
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
