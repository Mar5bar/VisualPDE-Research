# Numbers that sum up a solution, such as the largest value of a species (docs/decisions/0012).

const REDUCTIONS = ("mean", "integral", "max", "min", "std")

"""An expression reduced over the domain to a number. Made by [`quantity`](@ref)."""
struct Quantity
    ode::SemiDiscrete
    expression::Coefficient
    reduce::String
    uses_dt::Bool
end

"""
    quantity(ode, expression, reduce)

Return a function `q(t, y; dt=nothing)` that reduces an expression in the spec's language to a
number: its `"mean"`, `"integral"`, `"max"`, `"min"` or `"std"` (standard deviation) over the
domain.

An expression or model that uses the time step needs `dt`, its length.
"""
function quantity(ode::SemiDiscrete, expression, reduce)
    if !(reduce in REDUCTIONS)
        known = join(REDUCTIONS, ", ")
        throw(ArgumentError("A quantity's reduce must be one of $known, not $reduce"))
    end
    (; scope, values, constants) = ode
    compiled = compile(scope, expression, nameable(scope))
    needed = reached(names_read(compiled), scope.computed)
    make_room!(values, scope, needed)
    return Quantity(ode, compiled, reduce, :dt in needed && !haskey(constants, :dt))
end

function (q::Quantity)(t, y; dt=nothing)
    set_state!(q.ode, t, y, dt)
    return reduced(q, dt)
end

"""Reduce a quantity's expression in the current state."""
function reduced(q::Quantity, dt)
    if q.uses_dt && isnothing(dt)
        throw(ArgumentError("A quantity uses the time step dt, so it needs a fixed-step method"))
    end
    (; scope, mask, values, coefficient) = q.ode
    foreach(name -> resolve!(q.ode, name), names_read(q.expression))
    f = evaluate!(coefficient, q.expression, values, eachindex(coefficient))
    nodes = isnothing(mask) ? collect(eachindex(coefficient)) : findall(vec(mask.inside))
    # A moving mask can leave nothing inside.
    isempty(nodes) && return NaN
    q.reduce == "max" && return maximum(i -> value_at(f, i), nodes)
    q.reduce == "min" && return minimum(i -> value_at(f, i), nodes)
    total(g) = sum(i -> g(value_at(f, i)) * scope.weights[i], nodes)
    q.reduce == "integral" && return total(identity)
    volume = total(one)
    mean = total(identity) / volume
    q.reduce == "mean" && return mean
    return sqrt(total(v -> (v - mean)^2) / volume)
end
