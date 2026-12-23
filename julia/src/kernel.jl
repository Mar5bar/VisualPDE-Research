# One loop for the whole right-hand side, for models that suit it (docs/decisions/0019).
#
# The general method makes several passes over whole fields for each term of each equation, which
# spends most of its time moving memory. The equations of many models read only the species at a
# node and at others nearby, so one loop can find every species' rate there straight from the
# unknowns. It covers the nodes for which all of those are unknowns. The few others, near the ends
# of an axis, take their neighbours from the fields and ghosts of the general method.

"""
A diffusion coefficient that varies in space, and its values at the nodes.

`faces` are those halfway to each neighbour of the edge nodes, [node, side].
"""
struct Varying
    coefficient::Compiled
    never_changes::Bool
    values::Array{Float64}
    faces::Matrix{Float64}
end

"""
The loop for the inner nodes, the one for the edges, and what they need.

`args` are the names whose values both read, and `numbers` the coefficients of the diffusion and the
spacings. The unknown of species `j` at row `r` and column `c` of the grid is number
`bases[j] + strides[j] * c + r`.
"""
struct Kernel
    inner::Any
    edge::Any
    args::Vector{Symbol}
    numbers::Vector{Float64}
    rows::UnitRange{Int}
    columns::UnitRange{Int}
    bases::Vector{Int}
    strides::Vector{Int}
    # The nodes that the inner loop leaves, and for each axis their neighbours down and up it, or
    # minus the places of the ghosts that stand for them.
    edges::Vector{Int}
    sides::Vector{NTuple{2,Vector{Int}}}
    # Each edge node's value and neighbours, [node, which, species], and rates, [node, species].
    near::Array{Float64,3}
    rates::Matrix{Float64}
    # For each species, the edge nodes that are unknowns, as places in `edges` and in the unknowns.
    written::Vector{NTuple{2,Vector{Int}}}
    # And the unknowns close enough to the ends for the edge loop, as nodes and as places.
    close::Vector{NTuple{2,Vector{Int}}}
    # The species' values elsewhere that the edge loop takes from the general method, each after its
    # source, and the nodes at which it needs them.
    shifted::Vector{Symbol}
    band::Vector{Int}
    varying::Vector{Varying}
    # For each side of an edge node, the two nodes whose mean is the coefficient halfway there.
    halfway::Vector{NTuple{2,Vector{Int}}}
end

"""Return the [`Kernel`](@ref) of a model, or `nothing` if it doesn't suit one."""
function kernel(scope::Scope, equations, dynamic, mask, repeated, noisy, nodes, blocks, lines)
    needed = reached(reduce(vcat, names_read.(equations)), scope.computed)
    computed = [scope.computed[a] for a in needed if haskey(scope.computed, a)]
    # Whether the species agree on which axes are periodic.
    agree = all(column -> allequal(iszero.(column)), eachcol(scope.periods))
    suits =
        isnothing(mask) &&
        !scope.is_spectral &&
        isempty(noisy) &&
        agree &&
        length(dynamic) == length(equations) &&
        all(field -> field isa Union{Derivative,Shifted}, computed) &&
        !any(isempty, nodes)
    suits || return nothing

    shape = size(scope.grid)
    grid = CartesianIndices((shape[1], prod(shape[2:end])))
    boxes = [(grid[first(n)], grid[last(n)]) for n in nodes]
    shifted = filter!(a -> get(scope.computed, a, nothing) isa Shifted, collect(needed))
    sort!(shifted; by=a -> count(!=(0), scope.computed[a].offset))
    furthest = maximum(a -> maximum(abs, scope.computed[a].offset), shifted; init=1)
    inner = map(1:2) do d
        reach = d <= length(shape) ? furthest : 0
        (maximum(b[1][d] for b in boxes)+reach):(minimum(b[2][d] for b in boxes)-reach)
    end
    strides = [b[2][1] - b[1][1] + 1 for b in boxes]
    bases = [
        first(block) - b[1][1] - stride * b[1][2] for
        (block, b, stride) in zip(blocks, boxes, strides)
    ]
    is_inner(node) = grid[node][1] in inner[1] && grid[node][2] in inner[2]
    outer = filter(!is_inner, 1:length(grid))
    is_unknown = falses(length(grid))
    foreach(n -> is_unknown[n] .= true, nodes)
    edges = filter(node -> is_unknown[node], outer)
    place = Dict(node => k for (k, node) in enumerate(edges))
    written = map(zip(nodes, blocks)) do (of_species, block)
        found = filter(k -> !is_inner(of_species[k]), eachindex(of_species))
        ([place[of_species[k]] for k in found], block[found])
    end
    # The edge loop covers up to `furthest + 1` nodes from an end, and a source is read further in.
    is_within(node, depth) =
        any(d -> !(depth < grid[node][d] <= shape[d] - depth), eachindex(shape))
    halfway = NTuple{2,Vector{Int}}[]
    for (d, line) in enumerate(lines), up in (false, true)
        is_periodic = !iszero(scope.periods[1, d])
        pairs = [halfway_nodes(node, line, up, is_periodic, repeated[d]) for node in edges]
        push!(halfway, (first.(pairs), last.(pairs)))
    end

    coefficients = [c for e in equations for c in e.diffusion if c isa Compiled]
    varying = map(unique(c -> c.parsed, coefficients)) do c
        is_fixed = all(a -> haskey(scope.values, a) && !(a in scope.species), c.args)
        found = Varying(c, is_fixed, zeros(shape), zeros(length(edges), 2 * length(lines)))
        if is_fixed
            evaluate!(found.values, c, scope.values, eachindex(found.values))
            set_faces!(found, halfway)
        end
        found
    end
    is_close(node) = any(v -> !v.never_changes, varying) || is_within(node, 3 * furthest + 1)
    close = map(zip(nodes, blocks)) do (of_species, block)
        found = filter(k -> is_close(of_species[k]), eachindex(of_species))
        (of_species[found], block[found])
    end
    sides = map(lines) do line
        low = Dict(node => k for (k, node) in enumerate(line.lows))
        high = Dict(node => k for (k, node) in enumerate(line.highs))
        neighbour(ends, node, step) = haskey(ends, node) ? -ends[node] : node + step
        (neighbour.(Ref(low), edges, -line.step), neighbour.(Ref(high), edges, line.step))
    end

    args = sort!([a for a in needed if !haskey(scope.computed, a) && !(a in scope.species)])
    numbers = Float64[]
    numbered = Dict(v.coefficient.parsed => m for (m, v) in enumerate(varying))
    body = kernel_body(scope, equations, needed, [line.h for line in lines], numbered, numbers)
    return Kernel(
        inner_loop(scope, shifted, args, body, length(numbers), length(varying)),
        edge_loop(scope, [args; shifted], body, length(numbers), length(varying)),
        args,
        numbers,
        inner...,
        bases,
        strides,
        edges,
        sides,
        zeros(length(edges), 1 + 2 * length(lines), length(equations)),
        zeros(length(edges), length(equations)),
        written,
        close,
        shifted,
        filter(node -> is_within(node, 2 * furthest + 1), 1:length(grid)),
        varying,
        halfway,
    )
end

"""
Return the two nodes whose mean is the coefficient halfway from `node` to its neighbour up or down
an axis.

At an end that isn't periodic, a node has half a cell. There the fluxes of
[`add_end_divergence!`](@ref) come to those with the coefficient at the node itself on the outside,
and at its neighbour on the inside.
"""
function halfway_nodes(node, line::Line, up, is_periodic, repeated)
    step = up ? line.step : -line.step
    outer, inner = up ? (line.highs, line.lows) : (line.lows, line.highs)
    if node in outer
        is_periodic || return (node, node)
        other = inner[findfirst(==(node), outer)]
        return repeated ? (other, other + step) : (node, other)
    end
    return node in inner && !is_periodic ? (node + step, node + step) : (node, node + step)
end

const NEIGHBOURS = (("down_1", "up_1"), ("down_2", "up_2"))
neighbour_name(which, u) = Symbol(which, "_", u)

"""
Return the code that sets `rate_1`, `rate_2`, ... at a node, from the values at it and next to it.

Numbers go into `numbers` rather than the code, so that a sweep doesn't compile each run again.
"""
function kernel_body(scope::Scope, equations, needed, spacings, coefficients, numbers)
    number(x) = (push!(numbers, x); Symbol(:number_, length(numbers)))
    around(u, d) = map(which -> neighbour_name(which, u), NEIGHBOURS[d])
    lines = Expr[]
    for name in sort!(collect(needed))
        field = get(scope.computed, name, nothing)
        field isa Derivative || continue
        u, h = scope.species[field.species], spacings[field.axis]
        (down, up), here = around(u, field.axis), local_name(u)
        value = if field.which == ""
            :(($up - $down) * $(number(1 / 2h)))
        elseif field.which == "b"
            :(($here - $down) * $(number(1 / h)))
        elseif field.which == "f"
            :(($up - $here) * $(number(1 / h)))
        else
            :(($up - 2 * $here + $down) * $(number(1 / h^2)))
        end
        push!(lines, :($(local_name(name)) = $value))
    end
    written(c::Float64) = number(c)
    written(c::Compiled) = code(c.parsed)
    for (i, equation) in enumerate(equations)
        rate = written(equation.reaction)
        for (j, u) in enumerate(scope.species), d in eachindex(spacings)
            equation.diffusion[j, d] isa Compiled || continue
            m = coefficients[equation.diffusion[j, d].parsed]
            here, (down, up) = local_name(u), around(u, d)
            above, below = face_name(m, 2d), face_name(m, 2d - 1)
            fluxes = :($above * ($up - $here) - $below * ($here - $down))
            rate = :($rate + $(number(1 / spacings[d]^2)) * $fluxes)
        end
        for (j, u) in enumerate(scope.species)
            constants = [D isa Float64 ? D : 0.0 for D in equation.diffusion[j, :]]
            scales = constants ./ spacings .^ 2
            all(==(0), scales) && continue
            for (d, scale) in enumerate(scales)
                down, up = around(u, d)
                rate = :($rate + $(number(scale)) * ($up + $down))
            end
            rate = :($rate - $(number(2 * sum(scales))) * $(local_name(u)))
        end
        equation.timescale === 1.0 || (rate = :(($rate) / $(written(equation.timescale))))
        push!(lines, :($(Symbol(:rate_, i)) = $rate))
    end
    return lines
end

read_args(args) = [:($(local_name(a)) = value_at($(Symbol(:field_, a)), i)) for a in args]
read_numbers(count) = [:($(Symbol(:number_, k)) = numbers[$k]) for k in 1:count]

face_name(m, side) = Symbol(:face_, m, "_", side)

function inner_loop(scope::Scope, shifted, args, body, count, varying_count)
    (; species, grid) = scope
    from(j) = Symbol(:from_, j)
    stride(j) = Symbol(:stride_, j)
    # A look-up within the loop would keep it from using vector instructions.
    looked_up = [:($(stride(j)) = strides[$j]) for j in eachindex(species)]
    starts = [:($(from(j)) = bases[$j] + $(stride(j)) * c) for j in eachindex(species)]
    reads = Expr[]
    for (j, u) in enumerate(species)
        push!(reads, :($(local_name(u)) = y[$(from(j))+r]))
        for (d, step) in zip(1:dimension(grid), (1, stride(j)))
            down, up = map(which -> neighbour_name(which, u), NEIGHBOURS[d])
            push!(reads, :($down = y[$(from(j))+r-$step]), :($up = y[$(from(j))+r+$step]))
        end
    end
    for name in shifted
        shift = scope.computed[name]
        place = :($(from(shift.species)) + r + $(shift.offset[1]))
        if length(shift.offset) > 1
            place = :($place + $(shift.offset[2]) * $(stride(shift.species)))
        end
        push!(reads, :($(local_name(name)) = y[$place]))
    end
    for m in 1:varying_count, (d, step) in zip(1:dimension(grid), (1, :height))
        field = varying_name(m)
        push!(reads, :($(face_name(m, 2d - 1)) = 0.5 * ($field[i] + $field[i-$step])))
        push!(reads, :($(face_name(m, 2d)) = 0.5 * ($field[i] + $field[i+$step])))
    end
    writes = [:(dydt[$(from(i))+r] = $(Symbol(:rate_, i))) for i in eachindex(species)]
    fields = [[Symbol(:field_, a) for a in args]; varying_name.(1:varying_count)]
    return @RuntimeGeneratedFunction(
        :(function (dydt, y, rows, columns, height, bases, strides, numbers, $(fields...))
            @inbounds begin
                $(read_numbers(count)...)
                $(looked_up...)
                for c in columns
                    $(starts...)
                    start = height * (c - 1)
                    @simd ivdep for r in rows
                        i = start + r
                        $(read_args(args)...)
                        $(reads...)
                        $(body...)
                        $(writes...)
                    end
                end
            end
            return nothing
        end)
    )
end

varying_name(m) = Symbol(:varying_, m)

function edge_loop(scope::Scope, args, body, count, varying_count)
    (; species, grid) = scope
    reads = Expr[]
    for (j, u) in enumerate(species)
        push!(reads, :($(local_name(u)) = near[k, 1, $j]))
        for d in 1:dimension(grid), (side, which) in enumerate(NEIGHBOURS[d])
            push!(reads, :($(neighbour_name(which, u)) = near[k, $(2d - 1 + side), $j]))
        end
    end
    for m in 1:varying_count, side in 1:(2 * dimension(grid))
        push!(reads, :($(face_name(m, side)) = $(varying_name(m))[k, $side]))
    end
    writes = [:(rates[k, $i] = $(Symbol(:rate_, i))) for i in eachindex(species)]
    fields = [[Symbol(:field_, a) for a in args]; varying_name.(1:varying_count)]
    return @RuntimeGeneratedFunction(
        :(function (rates, near, edges, numbers, $(fields...))
            @inbounds begin
                $(read_numbers(count)...)
                for k in eachindex(edges)
                    i = edges[k]
                    $(read_args(args)...)
                    $(reads...)
                    $(body...)
                    $(writes...)
                end
            end
            return nothing
        end)
    )
end

"""Set `dydt` to every species' rates, from the unknowns `y` and the fields near the ends."""
function run!(dydt, kernel::Kernel, ode, y)
    (; near, rates, edges, numbers, rows, columns, bases, strides) = kernel
    checkbounds(y, eachindex(ode.y0))
    checkbounds(dydt, eachindex(ode.y0))
    for v in kernel.varying
        v.never_changes && continue
        foreach(name -> resolve!(ode, name), v.coefficient.args)
        evaluate!(v.values, v.coefficient, ode.values, eachindex(v.values))
        set_faces!(v, kernel.halfway)
    end
    fields = Any[ode.values[a] for a in kernel.args]
    coefficients = map(v -> v.values, kernel.varying)
    height = size(ode.grid, 1)
    in_parts(columns, length(rows) * length(ode.names)) do part
        kernel.inner(
            dydt,
            y,
            rows,
            part,
            height,
            bases,
            strides,
            numbers,
            fields...,
            coefficients...,
        )
    end
    for (j, u) in enumerate(ode.names)
        field = ode.values[u]
        copy_near!(near, 1, j, field, edges, field)
        for (d, (down, up)) in enumerate(kernel.sides)
            ghosts = current_ghosts(ode, j, d)
            copy_near!(near, 2d, j, field, down, ghosts.lo)
            copy_near!(near, 2d + 1, j, field, up, ghosts.hi)
        end
    end
    for name in kernel.shifted
        compute!(ode.values[name], ode, ode.scope.computed[name], kernel.band)
    end
    append!(fields, map(a -> ode.values[a], kernel.shifted))
    faces = map(v -> v.faces, kernel.varying)
    kernel.edge(rates, near, edges, numbers, fields..., faces...)
    for (i, (from, to)) in enumerate(kernel.written)
        copy_at!(dydt, view(rates, :, i), to, from)
    end
    return dydt
end

"""Set `out[to[k]]` to `values[from[k]]` for every `k`."""
function copy_at!(out, values, to, from)
    @inbounds @simd ivdep for k in eachindex(to, from)
        out[to[k]] = values[from[k]]
    end
end

"""Set the coefficient at the faces of the edge nodes to means of its values at the nodes."""
function set_faces!(v::Varying, halfway)
    (; faces, values) = v
    for (side, (a, b)) in enumerate(halfway)
        average!(view(faces, :, side), values, a, b)
    end
end

function average!(out, values, a, b)
    @inbounds @simd ivdep for k in eachindex(out, a, b)
        out[k] = 0.5 * (values[a[k]] + values[b[k]])
    end
end

"""Copy the values of a field at some nodes, or of its ghosts where a node is negative."""
function copy_near!(near, which, j, field, nodes, ghosts)
    @inbounds @simd ivdep for k in eachindex(nodes)
        node = nodes[k]
        # Both are read, as a branch would be slower.
        near[k, which, j] = ifelse(node > 0, field[max(node, 1)], ghosts[max(-node, 1)])
    end
end
