# Derivatives of whole expressions, such as (D*u_x)_x, and of species, such as u_xy.
#
# They mean the same as on the web (docs/decisions/0018). A centred derivative is the difference
# over half a step either side, (E)_x = (E|x+dx/2 - E|x-dx/2)/dx, where a species between two nodes
# is the mean of its values at them. So (u)_x is u_x, and (D*u_x)_x is the conservative flux form.
# Offsets are counted in half steps, so that they are whole numbers.

const SPECIES_SUFFIX = r"^(?:[xyz]+|[xyz][fb]2?)$"
# Each kind of difference, as offsets in half steps and their weights over the spacing.
const DIFFERENCES = Dict(
    "" => (-1 => -1.0, 1 => 1.0),
    "f" => (0 => -1.0, 2 => 1.0),
    "b" => (-2 => -1.0, 0 => 1.0),
    "f2" => (0 => -1.5, 2 => 2.0, 4 => -0.5),
    "b2" => (-4 => 0.5, -2 => -2.0, 0 => 1.5),
)

"""Split a name such as `u_xy` into a species and the suffix of its derivative, if it is one."""
function species_derivative(name, species)
    for u in species
        start = "$(u)_"
        startswith(name, start) || continue
        suffix = chopprefix(name, start)
        occursin(SPECIES_SUFFIX, suffix) && return u, suffix
    end
    return nothing
end

"""The weights of the difference for a suffix such as `xyf`, by offset in half steps."""
function difference_weights(suffix, h)
    weights = Dict(zeros(Int, length(h)) => 1.0)
    for part in eachmatch(r"([xyz])((?:[fb]2?)?)", suffix)
        d = findfirst(==(part[1]), AXIS_NAMES)
        if d > length(h)
            throw(ArgumentError("The domain is $(length(h))D, so it has no $(part[1])"))
        end
        combined = Dict{Vector{Int},Float64}()
        for (at, w) in weights, (step, v) in DIFFERENCES[part[2]]
            moved = copy(at)
            moved[d] += step
            combined[moved] = get(combined, moved, 0.0) + w * v / h[d]
        end
        weights = combined
    end
    return weights
end

"""
Write the derivatives in an expression as differences, and evaluate it `shift` half steps away.

Those that [`derivatives`](@ref) names are left as they are when the shift is zero.
"""
moved(scope, parsed::Float64, shift, allowed) = parsed
function moved(scope, parsed::Symbol, shift, allowed)
    name = string(parsed)
    here = all(==(0), shift)
    d = findfirst(==(name), AXIS_NAMES[eachindex(shift)])
    if parsed in scope.species
        return here ? parsed : difference_of(scope, parsed, "", shift, allowed)
    elseif !isnothing(d)
        offset = shift[d] / 2 * grid_spacing(scope.grid)[d]
        return shift[d] == 0 ? parsed : Expr(:call, :+, parsed, offset)
    elseif haskey(scope.constants, parsed)
        return parsed
    end
    found = species_derivative(name, scope.species)
    if !isnothing(found)
        here && haskey(scope.computed, parsed) && return parsed
        return difference_of(scope, found..., shift, allowed)
    elseif !here && occursin(IMAGE_NAME, name)
        coordinates = Symbol.(AXIS_NAMES[eachindex(shift)])
        return Expr(:call, :At, parsed, (moved(scope, x, shift, allowed) for x in coordinates)...)
    elseif !here && !(parsed in allowed || haskey(scope.values, parsed))
        # It would cancel out of the difference, and never be missed.
        throw(ArgumentError("Undefined name $name in a derivative"))
    end
    return parsed
end
function moved(scope, parsed::Expr, shift, allowed)
    f, args... = parsed.args
    # An integral is the same everywhere, and its integrand is compiled by itself.
    f == :Int && return parsed
    is_derivative(f) && return differentiated(scope, args[1], string(f)[2:end], shift, allowed)
    # The place of a species or an image moves, but not its name. In 1D, the point's y is ignored.
    fixed = f == :At ? args[1:1] : []
    moving = f == :At ? args[2:min(end, 1+length(shift))] : args
    result = Expr(:call, f, fixed...)
    for a in moving
        push!(result.args, moved(scope, a, shift, allowed))
    end
    return result
end

function differentiated(scope, operand, suffix, shift, allowed)
    is_built_in(name) = !haskey(scope.constants, name) && !(name in scope.species)
    is_random(name) =
        is_built_in(name) && (haskey(NOISE, name) || occursin(RANDOM_NAME, string(name)))
    random = filter(is_random, names_in(operand))
    if !isempty(random)
        names = join(sort!(string.(collect(random))), ", ")
        throw(ArgumentError("Random fields have no derivatives, unlike $names with _$suffix"))
    end
    operand in scope.species && return difference_of(scope, operand, suffix, shift, allowed)
    weights = difference_weights(suffix, grid_spacing(scope.grid))
    return weighted_sum(
        w => moved(scope, operand, offset .+ shift, allowed) for (offset, w) in weights
    )
end

"""Write a species' derivative, or its value for an empty suffix, `shift` half steps away."""
function difference_of(scope, u::Symbol, suffix, shift, allowed)
    if !(u in allowed && Symbol(u, "_x") in allowed)
        throw(ArgumentError("The derivatives of $u can't be used here"))
    elseif scope.is_spectral
        throw(
            UnsupportedError(
                "Spectral methods can't use one-sided derivatives, those of expressions, or any " *
                "of a species but $(u)_x and $(u)_xx and their like",
            ),
        )
    end
    nodes = Dict{Vector{Int},Float64}()
    weights = difference_weights(suffix, grid_spacing(scope.grid))
    for (offset, w) in weights
        # An odd offset lies between two nodes.
        sides = [unique((fld(s, 2), cld(s, 2))) for s in offset .+ shift]
        around = Iterators.product(sides...)
        for node in around
            at = collect(node)
            nodes[at] = get(nodes, at, 0.0) + w / length(around)
        end
    end
    # What is left of the weights that cancel.
    negligible = 1e-12 * maximum(abs, values(weights))
    return weighted_sum(w => shifted(scope, u, at) for (at, w) in nodes if abs(w) > negligible)
end

function weighted_sum(terms)
    products = Parsed[Expr(:call, :*, w, term) for (w, term) in terms]
    return isempty(products) ? 0.0 : Expr(:call, :+, products...)
end

"""
A species' values some nodes away along each axis.

It is found from `source`, which already has the offsets along the axes after `axis`. So beyond a
corner, the ghosts across y are found first, and those across x from them.
"""
struct Shifted <: Computed
    reads::Vector{Symbol}
    species::Int
    axis::Int
    offset::Vector{Int}
    source::Symbol
end

"""Name a species' values `offset` nodes away."""
function shifted(scope, u::Symbol, offset)
    axis = findfirst(!=(0), offset)
    isnothing(axis) && return u
    name = Symbol("__", u, "_", join(offset, "_"))
    if !haskey(scope.computed, name)
        rest = copy(offset)
        rest[axis] = 0
        source = shifted(scope, u, rest)
        i = findfirst(==(u), scope.species)
        scope.computed[name] = Shifted([source], i, axis, offset, source)
    end
    return name
end

"""
The value `m` nodes beyond a boundary, from those `inner(0)`, `inner(1)`, ... at it and inside.

`last` is the furthest one inside. The kinds of boundary condition are those of [`ghosts!`](@ref).
"""
function beyond(inner, m, last, kind, g, h)
    if kind == "dirichlet"
        # Quadratic extrapolation.
        return (m + 1) * (m + 2) / 2 * inner(0) - m * (m + 2) * inner(1) +
               m * (m + 1) / 2 * inner(2)
    end
    return kind == "ghost" ? g : inner(min(m, last)) + 2 * m * h * g
end

"""
Set `out` to the values `offset` nodes along an axis from every node.

`g(e, k)` gives the boundary data at place `k` along end `e`, and `period` is the number of nodes in
a period, or 0. Away from the ends, only `nodes` are set, or every node without them.
"""
function along!(out, u, line::Line, offset, kind, g, period, nodes=nothing)
    s = line.step
    n = (first(line.highs) - first(line.lows)) ÷ s + 1
    # Right except near the ends, where the node that far along is on another line.
    moved = offset * s
    if isnothing(nodes)
        count = max(0, length(u) - abs(moved))
        copyto!(out, max(1, 1 - moved), u, max(1, 1 + moved), count)
    else
        @inbounds @simd ivdep for i in nodes
            # Those too close to an end are set below.
            out[i] = u[clamp(i + moved, 1, length(u))]
        end
    end
    e = offset > 0 ? 2 : 1
    ends, inwards = (line.lows, line.highs)[e], e == 1 ? s : -s
    for (k, edge) in enumerate(ends), p in 0:min(abs(offset), n-1)
        inner(m) = u[edge+m*inwards]
        node, m = edge + p * inwards, abs(offset) - p
        out[node] = if period > 0
            place = e == 1 ? p : n - 1 - p
            u[line.lows[k]+mod(place+offset, period)*s]
        elseif m == 0
            inner(0)
        else
            beyond(inner, m, n - 1, kind[e], g(e, k), line.h)
        end
    end
    return out
end

"""
Set `out` to the values `offset` nodes along an axis on a masked domain, with Neumann or Robin
ghosts, whose normal derivatives are `g`.

The boundary passes through the last node before the first one that isn't `inside`. Where the domain
is too thin to mirror, the ghost is extrapolated from that node.
"""
function masked_along!(out, u, line::Line, offset, g, inside)
    s, way, size = line.step, sign(offset), abs(offset)
    n = (first(line.highs) - first(line.lows)) ÷ s
    for start in line.lows, p in 0:n
        within(q) = 0 <= p + q <= n && inside[start+(p+q)*s]
        value(q) = u[start+(p+q)*s]
        # The first node on the way that is outside.
        k = within(0) ? findfirst(q -> !within(way * q), 1:size) : nothing
        out[start+p*s] = if isnothing(k)
            0 <= p + offset <= n ? value(offset) : 0.0
        else
            m = size - k + 1
            flux = line.h * value_at(g, start + p * s)
            mirror = way * (k - 1 - m)
            within(mirror) ? value(mirror) + 2 * m * flux : value(way * (k - 1)) + m * flux
        end
    end
    return out
end

"""
The boundary data at place `k + offset` along a side, extrapolated quadratically past its ends, or
wrapped if the side has a `period`.
"""
continued(g::Float64, k, offset, period) = g
function continued(g, k, offset, period)
    period > 0 && return g[mod1(k + offset, period)]
    nearest = clamp(k + offset, 1, length(g))
    m = abs(k + offset - nearest)
    m == 0 && return g[nearest]
    return beyond(q -> g[nearest-sign(offset)*q], m, length(g) - 1, "dirichlet", 0.0, 0.0)
end
