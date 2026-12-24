# Fields that expressions use, computed from others: derivatives, integrals, and the values of
# species and images at other points. Each is computed at most once per state.

abstract type Computed end

struct Derivative <: Computed
    reads::Vector{Symbol}
    species::Int
    axis::Int
    which::String
end

"""A species' values elsewhere, `u[X, Y]`."""
struct Elsewhere <: Computed
    reads::Vector{Symbol}
    species::Symbol
    points::Vector{Coefficient}
    scratch::Vector{Array{Float64}}
    grid::Grid
    periods::Vector{Int}
end

"""
A species' values at points that never change.

`terms` holds nodes, and the weights by which to multiply their values before adding them up.
"""
struct FixedElsewhere <: Computed
    reads::Vector{Symbol}
    terms::Vector{Tuple{Vector{Int},Vector{Float64}}}
end

"""An image's values, with its lowest corner and lengths in the domain's coordinates."""
struct ImageValues <: Computed
    reads::Vector{Symbol}
    pixels::Matrix{Float64}
    points::Vector{Coefficient}
    scratch::Vector{Array{Float64}}
    lows::Vector{Float64}
    lengths::Vector{Float64}
end

struct Integral <: Computed
    reads::Vector{Symbol}
    integrand::Coefficient
    scratch::Array{Float64}
    weights::Array{Float64}
end

at_points(c, values) =
    Tuple(evaluate!(out, p, values, eachindex(out)) for (out, p) in zip(c.scratch, c.points))

"""Set `out` to the values that a computed field takes, given those it reads."""
compute!(out, c::Elsewhere, values, mask) =
    interpolate!(out, c.grid, values[c.species], at_points(c, values), c.periods)
function compute!(out, c::FixedElsewhere, values, mask)
    fill!(out, 0.0)
    foreach(((nodes, weights),) -> add_weighted!(out, values[c.reads[1]], nodes, weights), c.terms)
    return out
end
compute!(out, c::ImageValues, values, mask) =
    sample!(out, c.pixels, c.lows, c.lengths, at_points(c, values)...)
function compute!(out, c::Integral, values, mask)
    f = evaluate!(c.scratch, c.integrand, values, eachindex(c.scratch))
    inside(i) = isnothing(mask) || mask.inside[i]
    return sum(i -> inside(i) ? value_at(f, i) * c.weights[i] : 0.0, eachindex(c.weights))
end

function add_weighted!(out, field, nodes, weights)
    checkbounds(field, nodes)
    @inbounds @simd for k in eachindex(out, nodes, weights)
        out[k] += weights[k] * field[nodes[k]]
    end
end

function sample!(out, pixels, lows, lengths, x, y=lows[end])
    for k in eachindex(out)
        across = (value_at(x, k) - lows[1]) / lengths[1]
        out[k] = pixel(pixels, across, (value_at(y, k) - lows[end]) / lengths[end])
    end
    return out
end

"""
What an expression in a problem may name, and how to compile it.

`values` holds what never changes. Random fields and images join it as expressions need them, and
the rest of what they need joins `computed`.
"""
struct Scope
    read::Function
    spec::Dict{String,Any}
    grid::Grid
    constants::Dict{Symbol,Float64}
    values::Dict{Symbol,Any}
    computed::Dict{Symbol,Computed}
    # The names given to the parts of expressions that are computed fields.
    given::Dict{Expr,Symbol}
    species::Vector{Symbol}
    periods::Matrix{Int} # [species, axis]
    lows::Vector{Float64}
    weights::Array{Float64}
    is_spectral::Bool
end

"""
Compile an expression that may use the names `allowed` as well as those that never change.

`keep_fixed` says whether to keep the values of its parts that never change, a field for each.
"""
function compile(scope::Scope, expression, allowed::Set{Symbol}; keep_fixed=false)
    here = zeros(Int, dimension(scope.grid))
    written = moved(scope, scope.read(expression), here, allowed)
    parsed = name_computed(scope, written, allowed)
    used = names_in(parsed)
    # The user's names start with a letter, unlike those of computed fields.
    is_known(name) = name in allowed || haskey(scope.values, name) || startswith(string(name), "__")
    unknown = sort!([string(name) for name in used if !is_known(name)])
    unsupported = filter(name -> name == "dt" || occursin(RANDOM_NAME, name), unknown)
    if !isempty(unsupported)
        throw(
            UnsupportedError(
                "$(join(unsupported, ", ")) can't be used in $expression: the time step dt " *
                "can only be used in the equations, and random fields only in initial " *
                "conditions (use WhiteNoise elsewhere)",
            ),
        )
    elseif !isempty(unknown)
        throw(ArgumentError("Undefined name(s) $(join(unknown, ", ")) in $expression"))
    end
    is_number(name) = !(name in scope.species) && get(scope.values, name, nothing) isa Float64
    all(is_number, used) && return evaluate(parsed, scope.values)
    return Compiled(keep_fixed ? name_fixed(scope, parsed) : parsed)
end

"""
Name the parts of an expression that never change, and find their values once.

A part made of sums and products is left, as computing it is no slower than reading it, unless it is
a number.
"""
name_fixed(scope::Scope, parsed::Union{Float64,Symbol}) = parsed
function name_fixed(scope::Scope, parsed::Expr)
    haskey(scope.given, parsed) && return scope.given[parsed]
    used = names_in(parsed)
    is_fixed = all(name -> haskey(scope.values, name) && !(name in scope.species), used)
    is_number = is_fixed && all(name -> scope.values[name] isa Float64, used)
    if !(is_number || (is_fixed && is_costly(parsed)))
        return Expr(:call, parsed.args[1], (name_fixed(scope, a) for a in parsed.args[2:end])...)
    end
    name = Symbol("__", length(scope.given))
    scope.values[name] = if is_number
        evaluate(parsed, scope.values)
    else
        out = zeros(size(scope.grid))
        evaluate!(out, Compiled(parsed), scope.values, eachindex(out))
    end
    return scope.given[parsed] = name
end

is_costly(parsed) = false
is_costly(parsed::Expr) = !(parsed.args[1] in (:+, :-, :*)) || any(is_costly, parsed.args[2:end])

"""Replace the parts of an expression that are computed fields by names for them."""
name_computed(scope::Scope, parsed::Float64, allowed) = parsed
function name_computed(scope::Scope, parsed::Symbol, allowed)
    is_image = occursin(IMAGE_NAME, string(parsed))
    (!is_image || parsed in allowed || haskey(scope.values, parsed)) && return parsed
    here = [Symbol(AXIS_NAMES[d]) for d in 1:dimension(scope.grid)]
    return name_computed(scope, Expr(:call, :At, parsed, here...), allowed)
end
function name_computed(scope::Scope, parsed::Expr, allowed)
    f, args... = parsed.args
    if !(f in (:At, :Int))
        named = Expr(:call, f)
        for a in args
            push!(named.args, name_computed(scope, a, allowed))
        end
        return named
    end
    haskey(scope.given, parsed) && return scope.given[parsed]
    field = f == :Int ? integral(scope, args[1], allowed) : elsewhere(scope, args..., allowed)
    name = Symbol("__", length(scope.given))
    # Even a constant's integral waits for the mask to be known.
    if f == :At && issubset(field.reads, keys(scope.values))
        scope.values[name] = compute!(zeros(size(scope.grid)), field, scope.values, nothing)
    else
        scope.computed[name] = field
    end
    scope.given[parsed] = name
    return name
end

function integral(scope::Scope, integrand, allowed)
    f = compile(scope, integrand, allowed)
    return Integral(names_read(f), f, zeros(size(scope.grid)), scope.weights)
end

function elsewhere(scope::Scope, field, args...)
    (; grid, species, constants) = scope
    at, allowed = args[1:(end-1)], args[end]
    axes = 1:dimension(grid)
    if length(at) < length(axes)
        throw(ArgumentError("$field needs a point with $(length(axes)) coordinates"))
    end
    points = Coefficient[compile(scope, at[d], allowed) for d in axes]
    reads = unique!(reduce(vcat, names_read.(points)))
    scratch = [zeros(size(grid)) for _ in axes]
    i = findfirst(==(field), species)
    if !isnothing(i) && field in allowed
        if scope.is_spectral
            throw(
                UnsupportedError(
                    "Spectral methods can't use values elsewhere, $field[...], which are " *
                    "interpolated linearly",
                ),
            )
        end
        periods = scope.periods[i, :]
        if issubset(reads, keys(scope.values)) && isdisjoint(reads, species)
            at_nodes = Tuple(
                evaluate!(out, p, scope.values, eachindex(out)) for
                (out, p) in zip(scratch, points)
            )
            return FixedElsewhere([field], interpolation(grid, at_nodes, periods))
        end
        return Elsewhere([reads; field], field, points, scratch, grid, periods)
    end
    image = match(IMAGE_NAME, string(field))
    isnothing(image) && throw(ArgumentError("$field[...] needs a species before the bracket"))
    uri = get(get(scope.spec, "images", Dict()), image[1], nothing)
    if isnothing(uri)
        throw(UnsupportedError("The spec doesn't include the image $(image[1]) that it uses"))
    end
    sides = [constants[Symbol("L_", AXIS_NAMES[d])] for d in axes]
    return ImageValues(reads, image_channel(uri, image[2]), points, scratch, scope.lows, sides)
end

names_read(::Float64) = Symbol[]
names_read(c::Compiled) = c.args

"""Return the given names and all those they are computed from."""
function reached(names, computed)
    found = Set{Symbol}()
    stack = collect(Symbol, names)
    while !isempty(stack)
        name = pop!(stack)
        name in found && continue
        push!(found, name)
        haskey(computed, name) && append!(stack, computed[name].reads)
    end
    return found
end
