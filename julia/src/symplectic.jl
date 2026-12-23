# A symplectic method, for models that conserve an energy (docs/decisions/0016).

# The method S6 of Blanes and Moan (2002, J. Comput. Appl. Math. 142, 313-330), as steps of the
# first group of species (DRIFT) between those of the second (KICK).
const DRIFT = let a = (0.0792036964311957, 0.353172906049774, -0.0420650803577195)
    (a..., 1 - 2 * sum(a), reverse(a)...)
end
const KICK = let b = (0.209515106613362, -0.143851773179818)
    (b..., 0.5 - sum(b), 0.5 - sum(b), reverse(b)...)
end

"""Some of the dynamic species, by index, and where their unknowns are in `y`."""
struct Group
    species::Vector{Int}
    nodes::Vector{Int}
end

"""
Split the species into two groups, each driven only by the other, by what changes each one's rate.

The rates are compared at a few states and times, as a dependence in the equations may vanish: a
coefficient may be zero, or two terms cancel.
"""
function separate(ode::SemiDiscrete)
    (; dynamic, blocks, y0, t0) = ode
    drives = Dict(i => Set{Int}() for i in dynamic) # the species that change each one's rate
    wave = [sin(Float64(k)^2) for k in eachindex(y0)]
    scale = max(1.0, maximum(abs, y0))
    span = something(ode.t_end, t0 + 1) - t0
    same(a, b) = all(((p, q),) -> p == q || (isnan(p) && isnan(q)), zip(a, b))
    for (k, size) in enumerate((0.1, 1, 10))
        t = t0 + (k - 1) * span / 2
        y = @. y0 + size * scale * wave
        before = rhs!(similar(y), ode, t, y; dt=1.0)
        for j in dynamic
            changed = copy(y)
            changed[blocks[j]] .+= size .* scale .* reverse(wave)[blocks[j]]
            after = rhs!(similar(y), ode, t, changed; dt=1.0)
            for i in dynamic
                same(view(before, blocks[i]), view(after, blocks[i])) || push!(drives[i], j)
            end
        end
    end
    for i in dynamic
        i in drives[i] || continue
        entry = ode.problem.spec["diffusion"][i][i]
        coefficient = join(unique(entry isa AbstractString ? [entry] : entry), " and ")
        diffuses = any(!=(0), ode.equations[i].diffusion[i, :])
        throw(
            UnsupportedError(
                "A symplectic method needs each species' rate of change to depend only on other " *
                "species, unlike that of $(ode.names[i])" *
                (diffuses ? ", which diffuses with coefficient $coefficient" : ""),
            ),
        )
    end
    # Species that drive each other, in either direction, must be in different groups.
    side = Dict{Int,Int}()
    clash = false
    for start in dynamic
        get!(side, start, 1)
        stack = [start]
        while !isempty(stack)
            i = pop!(stack)
            for j in dynamic
                (j in drives[i] || i in drives[j]) || continue
                if !haskey(side, j)
                    side[j] = 3 - side[i]
                    push!(stack, j)
                end
                clash |= side[j] == side[i]
            end
        end
    end
    if clash || !(2 in values(side))
        throw(
            UnsupportedError(
                "A symplectic method needs two groups of species, each driven only by the other",
            ),
        )
    end
    return map((1, 2)) do which
        species = [i for i in dynamic if side[i] == which]
        Group(species, reduce(vcat, collect.(blocks[species])))
    end
end

"""
Return the time in which the model's fastest oscillation turns by one radian.

Near the initial state, u' = Av and v' = Bu for the two groups, so the fastest frequency is the root
of the largest eigenvalue of BA, found by the power method.
"""
function resolving_step(ode::SemiDiscrete, (first_group, second_group), span)
    (; t0, y0) = ode
    # The change in one group's rates along a change in the other.
    function change(to::Group, of::Group, direction)
        size = maximum(abs, direction)
        size == 0 && return zeros(length(to.nodes))
        step = 1e-6 * max(1.0, maximum(abs, y0)) / size
        moved = copy(y0)
        moved[of.nodes] .+= step .* direction
        rates = [rhs!(similar(y0), ode, t0, y; species=to.species)[to.nodes] for y in (moved, y0)]
        return (rates[1] .- rates[2]) ./ step
    end
    v = [sin(Float64(k)^2) for k in eachindex(second_group.nodes)]
    growth = 0.0
    for _ in 1:50
        v = change(first_group, second_group, v ./ maximum(abs, v))
        v = change(second_group, first_group, v)
        growth = maximum(abs, v)
        if !isfinite(growth)
            throw(ArgumentError("The symplectic method can't choose a time step here: pass dt"))
        end
        growth == 0 && return span
    end
    return min(span, 1 / sqrt(growth))
end

"""Integrate with the symplectic method, in equal steps of at most `dt` between outputs."""
function symplectic(f::RightHandSide, (first_group, second_group), times, dt)
    t, y = f.ode.t0, copy(f.ode.y0)
    first_rates, second_rates = zero(y), zero(y)
    states = Vector{Float64}[]
    for target in times
        gap = target - t
        steps = gap > 1e-12 * max(1.0, abs(target)) ? max(1, ceil(Int, gap / dt - 1e-9)) : 0
        h = gap / max(steps, 1)
        # Each group's rates depend on time as if it moved with the other group.
        f(first_rates, y, nothing, t; dt=h, species=first_group.species)
        for k in 0:(steps-1)
            start = t + k * h
            drifted, kicked = 0.0, 0.0
            for (drift, kick) in zip(DRIFT, KICK)
                advance!(y, first_group, drift * h, first_rates)
                drifted += drift
                at = start + drifted * h
                f(second_rates, y, nothing, at; dt=h, species=second_group.species)
                advance!(y, second_group, kick * h, second_rates)
                kicked += kick
                at = start + kicked * h
                f(first_rates, y, nothing, at; dt=h, species=first_group.species)
            end
            # The next step starts with these rates, as the second group has stopped changing.
            advance!(y, first_group, DRIFT[end] * h, first_rates)
            if !all(isfinite, y)
                error(
                    "symplectic blew up at t = $(start + h): dt = $dt may be too large to be " *
                    "stable",
                )
            end
        end
        t = target
        push!(states, copy(y))
    end
    return states
end

function advance!(y, group::Group, step, rates)
    for i in group.nodes
        y[i] += step * rates[i]
    end
end
