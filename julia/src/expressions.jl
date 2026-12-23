# Parsing the VisualPDE expression language, and compiling it. See spec/README.md.
#
# A parsed expression is a Float64, a Symbol (a name) or an Expr(:call, f, args...), where f
# names a function in the module Web. Integrals, Expr(:call, :Int, f), values elsewhere,
# Expr(:call, :At, u, x, y), and derivatives of expressions, Expr(:call, :_xf2, f) for (f)_xf2,
# can't be evaluated node by node.

const Parsed = Union{Float64,Symbol,Expr}

const TOKEN =
    r"\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?|[A-Za-z]\w*|_\w+|<=|>=|==|!=|&&|\|\||\S"
const FUNCTIONS = Set(
    split(
        "sin cos tan asin acos atan exp log sqrt sinh cosh tanh abs sign floor ceil fract pow " *
        "min max mod clamp smoothstep step mix round trunc exp2 log2 inversesqrt asinh acosh " *
        "atanh H ind Bump Gauss Int",
    ),
)
const CONSTANTS = Dict("pi" => Float64(pi), "e" => exp(1.0))
const IMAGE_NAME = r"^(I_[ST])([RGBA]?)$"
# Binary operators, from the loosest binding to the tightest.
const OPERATORS = (
    Dict("||" => :either),
    Dict("&&" => :both),
    Dict(
        "<" => :less,
        "<=" => :less_equal,
        ">" => :greater,
        ">=" => :greater_equal,
        "==" => :equal,
        "!=" => :not_equal,
    ),
    Dict("+" => :+, "-" => :-),
    Dict("*" => :*, "/" => :/),
)
const COMPARISONS = 3

mutable struct Tokens
    const text::String
    const list::Vector{String}
    const names::Set{String}
    next::Int
end

peek_token(s::Tokens) = get(s.list, s.next, "")

function next!(s::Tokens)
    s.next += 1
    return get(s.list, s.next - 1, "")
end

fail(s::Tokens, problem) = throw(ArgumentError("Could not parse \"$(s.text)\": $problem"))

function expect!(s::Tokens, token)
    found = next!(s)
    found == token || fail(s, "expected \"$token\", not \"$found\"")
end

"""
    parse_expression(text, names=String[])

Parse an expression in the web's syntax. The user's `names` (species, parameters and
substitutions) shadow the constants `pi` and `e`.
"""
function parse_expression(text::AbstractString, names=String[])
    s = Tokens(text, [m.match for m in eachmatch(TOKEN, text)], Set{String}(names), 1)
    parsed = binary!(s, 1)
    s.next > length(s.list) || fail(s, "unexpected \"$(peek_token(s))\"")
    return parsed
end

function binary!(s::Tokens, level)
    level > length(OPERATORS) && return unary!(s)
    left = binary!(s, level + 1)
    while haskey(OPERATORS[level], peek_token(s))
        left = Expr(:call, OPERATORS[level][next!(s)], left, binary!(s, level + 1))
        level == COMPARISONS && break
    end
    return left
end

function unary!(s::Tokens)
    if peek_token(s) in ("+", "-")
        negative = next!(s) == "-"
        operand = unary!(s)
        negative || return operand
        return operand isa Float64 ? -operand : Expr(:call, :-, operand)
    end
    base = atom!(s)
    peek_token(s) == "^" || return base
    next!(s)
    return Expr(:call, :pow, base, unary!(s))
end

function atom!(s::Tokens)
    token = next!(s)
    if token == "("
        inner = binary!(s, 1)
        expect!(s, ")")
        return differentiated(s, inner)
    elseif occursin(r"^[\d.]", token) && token != "."
        return parse(Float64, token)
    elseif !occursin(r"^[A-Za-z]", token)
        fail(s, isempty(token) ? "it ends too soon" : "unexpected \"$token\"")
    end
    next = peek_token(s)
    if next == "["
        at = arguments!(s, "]")
        if length(at) != 2 || any(a -> uses_call(a, :At), at)
            fail(s, "write a value elsewhere as $token[X, Y], without brackets inside")
        end
        return Expr(:call, :At, Symbol(token), at...)
    elseif next == "(" && !(token in s.names) && occursin(IMAGE_NAME, token)
        return differentiated(s, Expr(:call, :At, Symbol(token), arguments!(s, ")")...))
    elseif next == "("
        (token in FUNCTIONS && !(token in s.names)) || fail(s, "unknown function $token")
        return differentiated(s, call(s, Symbol(token), arguments!(s, ")")))
    elseif haskey(CONSTANTS, token) && !(token in s.names)
        return CONSTANTS[token]
    end
    return Symbol(token)
end

"""Apply the derivative that may follow a closing bracket, as in `(f)_x`."""
function differentiated(s::Tokens, parsed)
    suffix = peek_token(s)
    startswith(suffix, "_") || return parsed
    occursin(r"^_(?:[xyz](?:[fb]2?)?)+$", suffix) || fail(s, "unknown derivative $suffix")
    return Expr(:call, Symbol(next!(s)), parsed)
end

is_derivative(f::Symbol) = startswith(string(f), "_")

function arguments!(s::Tokens, close)
    next!(s)
    args = Parsed[binary!(s, 1)]
    while peek_token(s) == ","
        next!(s)
        push!(args, binary!(s, 1))
    end
    expect!(s, close)
    return args
end

function call(s::Tokens, f::Symbol, args)
    allowed = if f == :Int
        length(args) == 1
    elseif f == :Bump
        length(args) in (2, 3)
    elseif f == :Gauss
        length(args) in 2:5
    else
        hasmethod(getproperty(Web, f), NTuple{length(args),Float64})
    end
    allowed || fail(s, "$f can't take $(length(args)) argument(s)")
    return Expr(:call, f, args...)
end

uses_call(parsed, f::Symbol) = false
uses_call(parsed::Expr, f::Symbol) =
    parsed.args[1] == f || any(a -> uses_call(a, f), parsed.args[2:end])

"""The names in a parsed expression, without those of its functions."""
names_in(parsed::Float64) = Set{Symbol}()
names_in(parsed::Symbol) = Set([parsed])
names_in(parsed::Expr) = mapreduce(names_in, union, parsed.args[2:end])

"""Replace names in a parsed expression by the expressions they stand for."""
substitute(parsed::Float64, by) = parsed
substitute(parsed::Symbol, by) = get(by, parsed, parsed)
substitute(parsed::Expr, by) =
    Expr(:call, parsed.args[1], (substitute(a, by) for a in parsed.args[2:end])...)

"""
Make the coordinates in `Bump` and `Gauss` explicit, filling defaults as the web does.

The default centre in y is `L_y/2`. In 1D the y offset is zero.
"""
expand_spatial_functions(parsed::Union{Float64,Symbol}, dimension) = parsed
function expand_spatial_functions(parsed::Expr, dimension)
    f = parsed.args[1]
    args = Parsed[expand_spatial_functions(a, dimension) for a in parsed.args[2:end]]
    f in (:Bump, :Gauss) || return Expr(:call, f, args...)
    if length(args) == 2
        insert!(args, 2, dimension > 1 ? Expr(:call, :/, :L_y, 2.0) : 0.0)
    end
    # Evaluating at the centre makes the y offset vanish in 1D.
    y = dimension > 1 ? :y : args[2]
    f == :Bump && return Expr(:call, :bump, :x, y, args...)
    length(args) == 3 && push!(args, args[3])
    length(args) == 4 && push!(args, 0.0)
    return Expr(:call, :gauss, :x, y, args...)
end

"""Evaluate a parsed expression from the values of its names."""
evaluate(parsed::Float64, values) = parsed
evaluate(parsed::Symbol, values) = values[parsed]::Float64
function evaluate(parsed::Expr, values)
    args = (evaluate(a, values) for a in parsed.args[2:end])
    return Float64(getproperty(Web, parsed.args[1])(args...))
end

"""An expression compiled into a loop over nodes, and the names of the fields it reads."""
struct Compiled
    parsed::Parsed
    loop::Any
    args::Vector{Symbol}
end

value_at(field::Float64, i) = field
Base.@propagate_inbounds value_at(field::Array{Float64}, i) = field[i]

function Compiled(parsed::Parsed)
    args = sort!(collect(names_in(parsed)))
    fields = [Symbol(:field_, a) for a in args]
    reads = [:($(local_name(a)) = value_at($f, i)) for (a, f) in zip(args, fields)]
    loop = :(function (out, nodes, $(fields...))
        @inbounds @simd for k in eachindex(nodes)
            i = nodes[k]
            $(reads...)
            out[k] = $(code(parsed))
        end
        return nothing
    end)
    return Compiled(parsed, @RuntimeGeneratedFunction(loop), args)
end

# The prefix keeps the user's names apart from Julia's.
local_name(name::Symbol) = Symbol(:value_, name)

code(parsed::Float64) = parsed
code(parsed::Symbol) = local_name(parsed)
function code(parsed::Expr)
    f, args... = parsed.args
    # Julia multiplies out a power with a literal whole number.
    if f == :pow && args[2] isa Float64 && isinteger(args[2]) && abs(args[2]) <= 16
        return Expr(:call, :^, code(args[1]), Int(args[2]))
    end
    return Expr(:call, Expr(:., :Web, QuoteNode(f)), map(code, args)...)
end

"""A coefficient: a number if it never changes, or an expression to evaluate at the nodes."""
const Coefficient = Union{Float64,Compiled}

"""
Evaluate a coefficient at some nodes, given as linear indices.

Return it as it is if it is a number, and otherwise `out` with its values.
"""
evaluate!(out, c::Float64, values, nodes) = c
function evaluate!(out, c::Compiled, values, nodes)
    c.loop(out, nodes, (values[a] for a in c.args)...)
    return out
end

"""Set `out` to the values of a coefficient at some nodes."""
fill_values!(out, c::Float64, values, nodes) = fill!(out, c)
fill_values!(out, c::Compiled, values, nodes) = evaluate!(out, c, values, nodes)
