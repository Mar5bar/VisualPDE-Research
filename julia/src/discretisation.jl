# Method-of-lines semi-discretisation of a problem by finite differences or spectrally.
#
# Each species is a field on a grid of nodes. A dynamic species' unknowns are the nodes it doesn't
# determine from boundary data: Dirichlet nodes take their boundary values, on a periodic axis the
# last node copies the first, and nodes outside a mask are fixed. An algebraic species has no
# unknowns: its equation gives its field from the other species. The right-hand side rebuilds the
# full fields, applies the operators in operators.jl or spectral.jl, and gives the time derivatives
# of the unknowns. docs/decisions/0010 covers algebraic species, masks and species that disagree on
# whether an axis is periodic.

using SparseArrays: SparseMatrixCSC, sparse, spzeros

"""One species' boundary conditions along one axis: the types and values at each end."""
struct Boundary
    kind::Tuple{String,String}
    value::Tuple{Coefficient,Coefficient}
end

is_periodic(b::Boundary) = b.kind[1] == "periodic"

"""
The values beyond the ends of an axis for one species, and the boundary data they need.

On a masked domain, `lo` and `hi` start with the neighbours of the nodes at its edges instead.
"""
struct Ghosts
    lo::Vector{Float64}
    hi::Vector{Float64}
    data::Tuple{Vector{Float64},Vector{Float64}}
end

struct Equation
    reaction::Coefficient
    timescale::Coefficient
    # The coefficient of each species' diffusion along each axis, [species, axis].
    diffusion::Matrix{Coefficient}
end

names_read(e::Equation) =
    unique!(reduce(vcat, names_read.(Coefficient[e.reaction, e.timescale, e.diffusion...])))

"""
A problem semi-discretised in space by [`discretise`](@ref): the system `dy/dt = rhs(t, y)`.

Its right-hand side is [`rhs!`](@ref) and its fields are [`fields`](@ref). Both use arrays kept
here, so a `SemiDiscrete` must not be shared between threads.

# Fields
- `problem`, `grid`: the problem that was discretised, and the grid.
- `grid_type`: `"vertex"` or `"web"`.
- `space`: `"finiteDifference"` or `"spectral"`.
- `constants`: the values of the parameters and the domain lengths (`L_x`, `L`, ...).
- `t0`, `t_end`: the start time, and the end time from the spec or `nothing` if it is open-ended.
- `y0`: the initial values of the unknowns.
"""
struct SemiDiscrete
    problem::Problem
    grid::Grid
    grid_type::String
    space::String
    constants::Dict{Symbol,Float64}
    t0::Float64
    t_end::Union{Float64,Nothing}
    y0::Vector{Float64}
    names::Vector{Symbol}
    # The dynamic species, and the algebraic ones in an order in which each uses only those before.
    dynamic::Vector{Int}
    algebraic::Vector{Int}
    equations::Vector{Equation}
    reads::Vector{Vector{Symbol}} # the names that each equation uses
    boundaries::Matrix{Boundary} # [species, axis]
    lines::Vector{Line}
    # Whether the last node of an axis repeats the first for every species, whether it does for
    # those that are periodic, and whether those two nodes then differ for the others.
    shared::Vector{Bool}
    repeated::Vector{Bool}
    split::Vector{Bool}
    # Whether the equations use the time step (docs/decisions/0018).
    uses_dt::Bool
    mask::Union{Mask,Nothing}
    # Each species' unknowns, as nodes of the grid and as positions in y.
    nodes::Vector{Vector{Int}}
    runs::Vector{Vector{UnitRange{Int}}} # the same nodes, as ranges
    others::Vector{Vector{Int}} # and the rest of the nodes
    blocks::Vector{UnitRange{Int}}
    # The initial values of species that never change, which they keep at Dirichlet nodes.
    frozen::Dict{Symbol,Array{Float64}}
    scope::Scope
    # The kinds of white noise in use, and the volume of each node's cell, which scales them.
    noisy::Vector{Symbol}
    volumes::Array{Float64}
    # The value of every name in the current state, and which computed fields and ghosts are up to
    # date.
    values::Dict{Symbol,Any}
    current::Set{Symbol}
    ghosts::Matrix{Ghosts} # [species, axis]
    current_ghosts::Matrix{Bool}
    spectral::Union{SpectralSpace,Nothing}
    kernel::Union{Kernel,Nothing}
    rate::Array{Float64}
    coefficient::Array{Float64}
end

"""
    discretise(problem; spacing=nothing, grid_type="vertex", space="finiteDifference")

Semi-discretise a problem in space with finite differences or spectrally.

# Arguments
- `spacing`: the target grid spacing. Defaults to the spec's `discretisation.spacing`, or a
  hundredth of the shortest side.
- `grid_type`: `"vertex"` divides each side into a whole number of steps, so the actual spacing
  may differ slightly. `"web"` copies the browser's grid, which keeps the spacing and shortens the
  sides instead, and so the side lengths `L_x` etc. (docs/decisions/0007).
- `space`: `"finiteDifference"` uses second-order differences. `"spectral"` differentiates Fourier
  series, which converge faster than any fixed order for smooth solutions. It needs a box whose
  sides are periodic, no-flux or zero Dirichlet for each species (docs/decisions/0013).

Throws an [`UnsupportedError`](@ref) for a problem this package can't solve, and an
`ArgumentError` if an expression uses a name that isn't defined, algebraic species depend on each
other in a cycle, or the domain is invalid.
"""
function discretise(problem::Problem; spacing=nothing, grid_type="vertex", space="finiteDifference")
    if !(space in ("finiteDifference", "spectral"))
        throw(ArgumentError("The space must be \"finiteDifference\" or \"spectral\", not $space"))
    end
    is_spectral = space == "spectral"
    spec = problem.spec
    check_supported(problem)
    read = reader(problem)
    is_spectral && check_spectral(problem, read, grid_type)
    constants, bounds = constant_values(problem, read)
    kinds = [
        Tuple(s.boundary_conditions[side]["type"] for side in SIDES[d]) for
        s in problem.species, d in eachindex(bounds)
    ]
    for d in eachindex(bounds), kind in kinds[:, d]
        if count(==("periodic"), kind) == 1
            throw(UnsupportedError("Periodic at only one end of $(AXIS_NAMES[d]): $kind"))
        end
    end
    periodic = first.(kinds) .== "periodic"
    # A species that isn't periodic needs the last node of the web grid to be its own.
    shared = vec(all(periodic; dims=1))
    spacing = something(spacing, default_spacing(spec, bounds))
    grid = build_grid(grid_type, bounds, spacing, shared)
    if grid_type == "web"
        constants = with_parameters(problem, read, lengths((size(grid) .- shared) .* spacing))
        # The browser evaluates the bounds with the shortened sides, which moves a lower bound
        # such as -L_x/2.
        lows = [constant(read(lo), constants, "bound") for (lo, _) in spec["domain"]["bounds"]]
        bounds = [(low, low + hi - lo) for (low, (lo, hi)) in zip(lows, bounds)]
        grid = build_grid(grid_type, bounds, spacing, shared)
    end
    axes = 1:dimension(grid)
    # The ends of an axis of the vertex grid are one period apart, so a periodic species always
    # repeats its first node there.
    repeated = [shared[d] || grid_type == "vertex" for d in axes]
    split = [repeated[d] && any(periodic[:, d]) && !shared[d] for d in axes]

    lines = [Line(grid, d) for d in axes]
    names = [Symbol(s.name) for s in problem.species]
    volumes = cell_volumes(grid, [grid_type == "vertex" && !shared[d] for d in axes])
    weights = copy(volumes)
    for d in findall(shared)
        weights[lines[d].highs] .= 0
    end
    # Spectral methods have no one-sided derivatives.
    kept(name, field) = !haskey(constants, name) && !(is_spectral && field.which in ("b", "f"))
    scope = Scope(
        read,
        spec,
        grid,
        constants,
        fixed_values(grid, lines, constants),
        filter(((name, field),) -> kept(name, field), derivatives(names, axes)),
        Dict{Expr,Symbol}(),
        names,
        [periodic[i, d] ? size(grid)[d] - repeated[d] : 0 for i in eachindex(names), d in axes],
        [a[1] - (grid_type == "web" ? h / 2 : 0) for (a, h) in zip(grid.axes, grid_spacing(grid))],
        weights,
        is_spectral,
    )
    everything = union(nameable(scope), keys(NOISE))
    equations = [equation(scope, problem, i, everything) for i in eachindex(names)]
    boundaries = map(CartesianIndices(kinds)) do index
        i, d = Tuple(index)
        conditions = problem.species[i].boundary_conditions
        ends = map(side -> get(conditions[side], "value", 0.0), SIDES[d])
        Boundary(kinds[i, d], map(value -> compile(scope, value, Set([names; :t])), ends))
    end
    if any(uses_computed(scope, v) for b in boundaries for v in b.value)
        throw(UnsupportedError("Boundary values can't use Int(...) or values elsewhere, u[x, y]"))
    end
    dynamic = findall(s -> s.kind == "dynamic", problem.species)
    isempty(dynamic) && throw(ArgumentError("At least one species must be dynamic"))
    algebraic = algebraic_order(names, dynamic, equations, boundaries, scope.computed)
    needed = reached(reduce(vcat, names_read.(equations)), scope.computed)
    uses_dt = :dt in needed && !haskey(constants, :dt)
    # The user's names shadow the built-in ones.
    noises = setdiff(keys(NOISE), keys(constants), names)
    noisy = sort!(intersect(collect(needed), noises))
    for i in algebraic
        if !isdisjoint(reached(names_read(equations[i]), scope.computed), noisy)
            throw(UnsupportedError("Algebraic species can't use WhiteNoise, unlike $(names[i])"))
        end
    end

    mask_indicator = nothing
    if is_masked(spec)
        mask_indicator = compile(scope, spec["domain"]["mask"]["indicator"], everything)
    end
    t0 = Float64(get(get(spec, "time", Dict()), "start", 0))
    # Random fields may be used only from here on, in the initial conditions.
    function draw(name)
        source = build_grid(grid_type, bounds, default_spacing(spec, bounds), shared)
        return random_field(name, seed(spec), source, grid, shared)
    end
    saved = get(spec, "initialState", nothing)
    initial = Dict(map(dynamic) do i
        name = problem.species[i].name
        is_saved = !isnothing(saved) && haskey(saved["values"], name)
        condition = problem.species[i].initial_condition
        names[i] => is_saved ? saved_field(scope, saved, name) :
                    initial_field(scope, condition, t0, draw)
    end)
    never_changes(i) =
        all(c -> read(c) === 0.0, Parsed[problem.species[i].reaction; problem.diffusion[i, :]...])
    frozen = Dict(names[i] => initial[names[i]] for i in dynamic if never_changes(i))
    mask = nothing
    if !isnothing(mask_indicator)
        mask = mask_for(mask_indicator, scope, names[dynamic], frozen, lines, grid_type == "web")
    end

    # Only initial conditions may use random fields.
    is_field(name) = occursin(RANDOM_NAME, string(name)) && !haskey(constants, name)
    foreach(name -> delete!(scope.values, name), filter(is_field, collect(keys(scope.values))))
    values = copy(scope.values)
    values[:t] = t0
    for name in names
        values[name] = zeros(size(grid))
    end
    make_room!(values, scope, needed)
    nodes = map(eachindex(names)) do i
        i in dynamic || return Int[]
        inside = isnothing(mask) || mask.moving ? trues(size(grid)) : mask.inside
        unknown_nodes(inside, boundaries[i, :], lines, repeated)
    end
    ends = cumsum(length.(nodes))
    blocks = [(last-length(n)+1):last for (n, last) in zip(nodes, ends)]
    ghosts = map(CartesianIndices(boundaries)) do index
        n = isnothing(mask) ? length(lines[index[2]].lows) : length(volumes)
        Ghosts(zeros(n), zeros(n), (zeros(n), zeros(n)))
    end
    ode = SemiDiscrete(
        problem,
        grid,
        grid_type,
        space,
        constants,
        t0,
        end_time(spec, read, constants),
        reduce(vcat, [initial[names[i]][nodes[i]] for i in dynamic]),
        names,
        dynamic,
        algebraic,
        equations,
        names_read.(equations),
        boundaries,
        lines,
        shared,
        repeated,
        split,
        uses_dt,
        mask,
        nodes,
        runs.(nodes),
        [findall(!in(BitSet(n)), 1:length(volumes)) for n in nodes],
        blocks,
        frozen,
        scope,
        noisy,
        volumes,
        values,
        Set{Symbol}(),
        ghosts,
        falses(size(ghosts)),
        is_spectral ? SpectralSpace(grid, kinds) : nothing,
        kernel(scope, equations, dynamic, mask, repeated, noisy, nodes, blocks, lines),
        zeros(size(grid)),
        zeros(size(grid)),
    )
    is_moving(mask) && settle!(ode, t0, ode.y0)
    return ode
end

"""Return the names that an expression of a state may use."""
nameable(scope::Scope) =
    Set([scope.species; collect(keys(scope.computed)); collect(keys(scope.constants)); :t; :dt])

"""Add what the names `needed` stand for to the values of a state."""
function make_room!(values, scope::Scope, needed)
    for name in needed
        haskey(values, name) && continue
        field = get(scope.computed, name, nothing)
        if !isnothing(field)
            values[name] = field isa Integral ? 0.0 : zeros(size(scope.grid))
        elseif haskey(scope.values, name)
            values[name] = scope.values[name]
        end
    end
end

"""Name every derivative of the species that an expression may use."""
function derivatives(names, axes)
    found = Dict{Symbol,Computed}()
    for (i, u) in enumerate(names), d in axes, which in ("", "b", "f", "2")
        suffix = which == "2" ? AXIS_NAMES[d]^2 : AXIS_NAMES[d] * which
        found[Symbol(u, "_", suffix)] = Derivative([u], i, d, which)
    end
    return found
end

function equation(scope::Scope, problem::Problem, i, allowed)
    s = problem.species[i]
    n, axes = length(problem.species), dimension(scope.grid)
    diffusion = Matrix{Coefficient}(undef, n, axes)
    for j in 1:n
        entry = problem.diffusion[i, j]
        if !(length(entry) in (1, axes))
            throw(ArgumentError("Anisotropic diffusion needs $axes entries, not $(length(entry))"))
        end
        diffusion[j, :] .= [compile(scope, c, allowed; keep_fixed=true) for c in entry]
    end
    reaction = compile(scope, s.reaction, allowed; keep_fixed=true)
    timescale = compile(scope, s.timescale, allowed; keep_fixed=true)
    return Equation(reaction, timescale, diffusion)
end

uses_computed(scope::Scope, c::Coefficient) = any(a -> haskey(scope.computed, a), names_read(c))

"""Evaluate an initial condition at the nodes. `draw(name)` gives the random field of a name."""
function initial_field(scope::Scope, expression, t0, draw)
    for name in names_in(scope.read(expression))
        if occursin(RANDOM_NAME, string(name)) && !haskey(scope.values, name)
            scope.values[name] = draw(string(name))
        end
    end
    f = compile(scope, expression, Set([:t]))
    if uses_computed(scope, f)
        throw(UnsupportedError("An initial condition can't use Int(...) or images that move"))
    end
    field = zeros(size(scope.grid))
    return fill_values!(field, f, merge(scope.values, Dict(:t => t0)), eachindex(field))
end

"""Return a species' values in a saved state, which has one in the middle of each cell."""
function saved_field(scope::Scope, saved, name)
    (; grid, lows, constants) = scope
    counts = Tuple(Int.(saved["points"]))
    bytes = base64decode(saved["values"][name])
    if length(counts) != dimension(grid) || length(bytes) != 4 * prod(counts)
        throw(
            ArgumentError(
                "The initial state of $name has $(length(bytes) / 4) values, not $counts",
            ),
        )
    end
    values = reshape(Float64.(ltoh.(reinterpret(Float32, bytes))), counts)
    source = Grid(
        map(enumerate(counts)) do (d, n)
            h = constants[Symbol("L_", AXIS_NAMES[d])] / n
            [lows[d] + (k - 0.5) * h for k in 1:n]
        end,
    )
    points = Tuple(coordinate(grid, d) for d in 1:dimension(grid))
    return interpolate!(zeros(size(grid)), source, values, points, zeros(Int, dimension(grid)))
end

"""Order the algebraic species so that each uses only those before it."""
function algebraic_order(names, dynamic, equations, boundaries, computed)
    algebraic = setdiff(eachindex(names), dynamic)
    boundary_names(i, dirichlet) = Set{Symbol}(
        a for b in boundaries[i, :] for
        (kind, value) in zip(b.kind, b.value) if (kind == "dirichlet") == dirichlet for
        a in names_read(value)
    )
    for i in dynamic
        clash = intersect(boundary_names(i, true), names[algebraic])
        if !isempty(clash)
            used = join(sort!(string.(collect(clash))), ", ")
            throw(
                UnsupportedError(
                    "The Dirichlet value of $(names[i]) uses algebraic species: $used",
                ),
            )
        end
    end
    needs = Dict{Int,Vector{Int}}()
    for i in algebraic
        used = reached(names_read(equations[i]), computed)
        fields = [computed[name] for name in used if haskey(computed, name)]
        differentiated = Set{Int}(f.species for f in fields if f isa Union{Derivative,Shifted})
        union!(differentiated, findall(row -> any(!=(0.0), row), eachrow(equations[i].diffusion)))
        for j in differentiated
            # The neighbours of a differentiated species need its Neumann or Robin values.
            push!(used, names[j])
            union!(used, boundary_names(j, false))
        end
        union!(used, setdiff(boundary_names(i, true), [names[i]]))
        needs[i] = [j for j in algebraic if names[j] in used]
    end
    order = Int[]
    while length(order) < length(algebraic)
        left = setdiff(algebraic, order)
        ready = [i for i in left if issubset(needs[i], order)]
        if isempty(ready)
            cycle = join(names[left], ", ")
            throw(ArgumentError("The algebraic species depend on each other in a cycle: $cycle"))
        end
        append!(order, ready)
    end
    return order
end

is_masked(spec) = get(spec["domain"], "shape", "box") == "mask"

"""Build the mask of a domain, and find the nodes inside it if they never change."""
function mask_for(indicator, scope::Scope, dynamic, frozen, lines, without_ends)
    changing = setdiff(names_read(indicator), keys(scope.values), keys(frozen))
    refused = setdiff(changing, [:t; dynamic])
    if !isempty(refused)
        used = join(sort!(string.(refused)), ", ")
        throw(
            UnsupportedError(
                "A mask can use only the coordinates, t and dynamic species, not $used",
            ),
        )
    end
    mask = Mask(indicator, !isempty(changing), without_ends, size(scope.grid))
    if !mask.moving
        update!(mask, merge(scope.values, frozen), lines)
        any(mask.inside) || throw(ArgumentError("The mask leaves no grid nodes inside the domain"))
    end
    return mask
end

"""
    rhs!(dydt, ode, t, y, noise=nothing; dt=nothing, species=ode.dynamic)

Set `dydt` to the time derivatives of the unknowns of a [`SemiDiscrete`](@ref).

`noise` holds the white noise fields drawn for this step, by name. It is zero without them.
A model whose equations use the time step needs `dt`, its length. Only the unknowns of `species`,
given by index, are set.
"""
function rhs!(dydt, ode::SemiDiscrete, t, y, noise=nothing; dt=nothing, species=ode.dynamic)
    (; rate, values) = ode
    if !isnothing(ode.kernel) && species == ode.dynamic
        set_dynamic!(ode, t, y; near_ends=true)
        set_step!(ode, dt)
        return run!(dydt, ode.kernel, ode, y)
    end
    set_state!(ode, t, y, dt)
    for name in ode.noisy
        values[name] = isnothing(noise) ? 0.0 : noise[name]
    end
    for i in species
        set_rate!(ode, i)
        for (d, line) in enumerate(ode.lines)
            if ode.split[d] && is_periodic(ode.boundaries[i, d])
                view(rate, line.lows) .= (view(rate, line.lows) .+ view(rate, line.highs)) ./ 2
            end
        end
        is_moving(ode.mask) && (rate .= ifelse.(ode.mask.inside, rate, 0.0))
        gather!(dydt, ode.blocks[i], rate, ode.runs[i])
    end
    return dydt
end

"""
    fields(ode, t, y; dt=nothing)

Return the full field of every species, including its boundary nodes, by name.

A model whose equations use the time step needs `dt`, its length.
"""
function fields(ode::SemiDiscrete, t, y; dt=nothing)
    set_state!(ode, t, y, dt)
    return Dict(string(u) => copy(ode.values[u]) for u in ode.names)
end

"""Set the field `u` at some nodes to a number, or to another field's values."""
function place!(u, nodes, value)
    for i in nodes
        @inbounds u[i] = value_at(value, i)
    end
end

"""Return increasing whole numbers as ranges of consecutive ones."""
function runs(nodes)
    breaks = findall(>(1), diff(nodes))
    isempty(nodes) && return UnitRange{Int}[]
    return [nodes[a]:nodes[b] for (a, b) in zip([1; breaks .+ 1], [breaks; length(nodes)])]
end

"""Set the unknowns `y[block]` from the field `u` at their nodes."""
function gather!(y, block, u, runs)
    checkbounds(y, block)
    from = first(block)
    for run in runs
        offset = from - first(run)
        @inbounds @simd for i in run
            y[i+offset] = u[i]
        end
        from += length(run)
    end
end

"""Set the field `u` at some nodes from the unknowns `y[block]`."""
function scatter!(u, runs, y, block)
    checkbounds(y, block)
    from = first(block)
    for run in runs
        offset = from - first(run)
        @inbounds @simd for i in run
            u[i] = y[i+offset]
        end
        from += length(run)
    end
end

"""Set the unknowns outside a mask that moves to their values there, as after every step."""
function settle!(ode::SemiDiscrete, t, y)
    set_dynamic!(ode, t, y)
    for i in ode.dynamic
        gather!(y, ode.blocks[i], ode.values[ode.names[i]], ode.runs[i])
    end
    return y
end

"""Start the random stream of a problem's white noise."""
function start_noise(ode::SemiDiscrete)
    fields = [zeros(size(ode.grid)) for _ in 1:maximum(name->NOISE[name], ode.noisy)]
    # One seed on from the initial conditions', so that the two are independent.
    return Noise(Twister(seed(ode.problem.spec) + 1), ode.noisy, ode.volumes, fields)
end

"""
Set the full field of every dynamic species from the unknowns.

With `near_ends`, set only what a [`Kernel`](@ref) reads, and leave the middle as it was.
"""
function set_dynamic!(ode::SemiDiscrete, t, y; near_ends=false)
    values = ode.values
    values[:t] = Float64(t)
    empty!(ode.current)
    fill!(ode.current_ghosts, false)
    for i in ode.dynamic
        name = ode.names[i]
        u = values[name]
        # A frozen species may take its own value as its Dirichlet value, as drawn masks do.
        place!(u, ode.others[i], get(ode.frozen, name, 0.0))
        if near_ends
            copy_at!(u, y, ode.kernel.close[i]...)
        else
            scatter!(u, ode.runs[i], y, ode.blocks[i])
        end
        for (d, line) in enumerate(ode.lines)
            if is_periodic(ode.boundaries[i, d]) && ode.repeated[d]
                view(u, line.highs) .= view(u, line.lows)
            end
        end
    end
    for i in ode.dynamic
        set_dirichlet!(ode, i)
    end
    is_moving(ode.mask) && update!(ode.mask, values, ode.lines)
    for i in ode.dynamic
        set_outside!(ode, i)
    end
end

function set_step!(ode::SemiDiscrete, dt)
    if !isnothing(dt) && !haskey(ode.constants, :dt)
        ode.values[:dt] = Float64(dt)
    elseif ode.uses_dt
        throw(ArgumentError("The equations use the time step dt: pass its value"))
    end
end

"""Set every species' full field from the unknowns."""
function set_state!(ode::SemiDiscrete, t, y, dt)
    set_dynamic!(ode, t, y)
    set_step!(ode, dt)
    for i in ode.algebraic
        set_rate!(ode, i)
        u = copyto!(ode.values[ode.names[i]], ode.rate)
        for (d, line) in enumerate(ode.lines)
            ode.shared[d] && (view(u, line.highs) .= view(u, line.lows))
        end
        set_dirichlet!(ode, i)
        set_outside!(ode, i)
    end
end

"""Set a species' Dirichlet nodes at the ends of the box."""
function set_dirichlet!(ode::SemiDiscrete, i)
    u = ode.values[ode.names[i]]
    for (d, line) in enumerate(ode.lines), e in 1:2
        b = ode.boundaries[i, d]
        b.kind[e] == "dirichlet" || continue
        nodes = (line.lows, line.highs)[e]
        data = evaluate!(ode.ghosts[i, d].data[e], b.value[e], ode.values, nodes)
        for (k, node) in enumerate(nodes)
            u[node] = value_at(data, k)
        end
    end
end

"""Set a species' nodes outside the mask, if there is one."""
function set_outside!(ode::SemiDiscrete, i)
    isnothing(ode.mask) && return nothing
    u, b = ode.values[ode.names[i]], ode.boundaries[i, 1]
    outside = 0.0
    if b.kind[1] == "dirichlet"
        outside = evaluate!(ode.coefficient, b.value[1], ode.values, eachindex(u))
    end
    u .= ifelse.(ode.mask.inside, u, outside)
    return nothing
end

"""Return the ghosts of species `i` along axis `d`, computed once per state."""
function current_ghosts(ode::SemiDiscrete, i, d)
    g = ode.ghosts[i, d]
    if !ode.current_ghosts[i, d]
        mask = ode.mask
        b, line, u = ode.boundaries[i, d], ode.lines[d], ode.values[ode.names[i]]
        data = boundary_data(ode, i, d)
        if isnothing(mask)
            ghosts!(g.lo, g.hi, u, line, b.kind, data, ode.repeated[d])
        else
            dirichlet = b.kind[1] == "dirichlet"
            masked_neighbours!(g.lo, g.hi, u, line, mask.edges[d], data, dirichlet)
        end
        ode.current_ghosts[i, d] = true
    end
    return g
end

"""
Return the normal derivatives, or ghost values, of species `i` at the two ends of axis `d`.

On a masked domain they are given at every node, as its boundary can be at any.
"""
function boundary_data(ode::SemiDiscrete, i, d)
    b, line, every = ode.boundaries[i, d], ode.lines[d], eachindex(ode.rate)
    nodes = isnothing(ode.mask) ? (line.lows, line.highs) : (every, every)
    return map(ode.ghosts[i, d].data, b.kind, b.value, nodes) do out, kind, value, at
        kind in ("neumann", "robin", "ghost") ? evaluate!(out, value, ode.values, at) : 0.0
    end
end

"""Bring a computed field up to date, after those it reads."""
function resolve!(ode::SemiDiscrete, name)
    (name in ode.current || !haskey(ode.scope.computed, name)) && return nothing
    field = ode.scope.computed[name]
    foreach(read -> resolve!(ode, read), field.reads)
    ode.values[name] = compute!(ode.values[name], ode, field)
    push!(ode.current, name)
    return nothing
end

compute!(out, ode::SemiDiscrete, field::Computed) = compute!(out, field, ode.values, ode.mask)
function compute!(out, ode::SemiDiscrete, field::Derivative)
    (; species, axis, which) = field
    if !isnothing(ode.spectral)
        (; series, symmetries) = ode.spectral
        u, order = ode.values[ode.names[species]], which == "2" ? 2 : 1
        return differentiate!(out, u, series[species, axis], symmetries[species, axis], order)
    end
    g, u, line = current_ghosts(ode, species, axis), ode.values[ode.names[species]], ode.lines[axis]
    if isnothing(ode.mask)
        derivative!(out, u, line, g.lo, g.hi, which)
    else
        masked_derivative!(out, u, line, g.lo, g.hi, ode.mask.edges[axis], which)
    end
    return out
end

function compute!(out, ode::SemiDiscrete, field::Shifted, nodes=nothing)
    (; species, axis, offset, source) = field
    b, line, u = ode.boundaries[species, axis], ode.lines[axis], ode.values[source]
    data = boundary_data(ode, species, axis)
    if !isnothing(ode.mask) && b.kind[1] != "dirichlet"
        g = data[offset[axis] > 0 ? 2 : 1]
        return masked_along!(out, u, line, offset[axis], g, ode.mask.inside)
    end
    # Past a corner, the data come from further along the side, which is along the other axis.
    period(d) = is_periodic(ode.boundaries[species, d]) ? size(u, d) - ode.repeated[d] : 0
    across = axis < length(offset) ? offset[end] : 0
    wrap = period(length(offset))
    g(e, k) = across == 0 ? value_at(data[e], k) : continued(data[e], k, across, wrap)
    return along!(out, u, line, offset[axis], b.kind, g, period(axis), nodes)
end

"""Set `ode.rate` to the right-hand side of species `i`'s equation, over its timescale."""
function set_rate!(ode::SemiDiscrete, i)
    (; rate, coefficient, values, mask) = ode
    equation = ode.equations[i]
    foreach(name -> resolve!(ode, name), ode.reads[i])
    every = eachindex(rate)
    fill_values!(rate, equation.reaction, values, every)
    # Along both axes at once, away from the ends.
    in_one_pass(j) =
        length(ode.lines) == 2 &&
        isnothing(ode.spectral) &&
        isnothing(mask) &&
        all(D -> D isa Float64 && D != 0, view(equation.diffusion, j, :))
    for (j, u) in enumerate(ode.names)
        in_one_pass(j) || continue
        add_inner_divergence!(rate, values[u], Tuple(equation.diffusion[j, :]), Tuple(ode.lines))
    end
    for (d, line) in enumerate(ode.lines), (j, u) in enumerate(ode.names)
        equation.diffusion[j, d] === 0.0 && continue
        D = evaluate!(coefficient, equation.diffusion[j, d], values, every)
        if !isnothing(ode.spectral)
            add_spectral_divergence!(rate, values[u], D, ode.spectral, line, j, d)
            continue
        end
        g, b = current_ghosts(ode, j, d), ode.boundaries[j, d]
        if isnothing(mask)
            in_one_pass(j) || add_inner_divergence!(rate, values[u], D, line)
            repeated = ode.repeated[d]
            add_end_divergence!(rate, values[u], D, line, g.lo, g.hi, is_periodic(b), repeated)
        else
            mirrored = b.kind[1] != "dirichlet"
            edges = mask.edges[d]
            add_masked_divergence!(rate, values[u], D, line, g.lo, g.hi, edges, mirrored)
        end
    end
    if equation.timescale !== 1.0
        rate ./= evaluate!(coefficient, equation.timescale, values, every)
    end
end

function check_supported(problem::Problem)
    domain = problem.spec["domain"]
    domain["dimension"] == 3 && throw(UnsupportedError("3D domains are not supported yet"))
    if "initialStateFile" in get(problem.spec, "features", []) &&
       !haskey(problem.spec, "initialState")
        throw(UnsupportedError("The spec doesn't include the initial state that it starts from"))
    end
    clash = intersect(("t", "dt"), [s.name for s in problem.species])
    isempty(clash) || throw(UnsupportedError("A species can't be called $(only(clash))"))
    is_masked(problem.spec) || return nothing
    for s in problem.species
        # The value matters only for Dirichlet conditions.
        conditions = unique(
            c["type"] == "dirichlet" ? (c["type"], c["value"]) : (c["type"], nothing) for
            c in Base.values(s.boundary_conditions)
        )
        clash = intersect(["ghost", "periodic"], first.(conditions))
        if !isempty(clash)
            throw(
                UnsupportedError(
                    "$(s.name) has $(join(clash, " and ")) conditions, which a masked domain " *
                    "can't have",
                ),
            )
        elseif "dirichlet" in first.(conditions) && length(conditions) > 1
            throw(
                UnsupportedError(
                    "On a masked domain, a Dirichlet condition must be the same on every side, " *
                    "unlike that of $(s.name)",
                ),
            )
        end
    end
end

"""Return a function that parses an expression and expands substitutions, Bump and Gauss."""
function reader(problem::Problem)
    names = user_names(problem.spec)
    given = get(problem.spec, "substitutions", Dict())
    substitutions = Dict{Symbol,Parsed}(Symbol(k) => parse_expression(v, names) for (k, v) in given)
    # Substitutions may use each other, so expand until none is left.
    for _ in substitutions
        substitutions =
            Dict{Symbol,Parsed}(k => substitute(v, substitutions) for (k, v) in substitutions)
    end
    if any(v -> !isdisjoint(names_in(v), keys(substitutions)), Base.values(substitutions))
        throw(ArgumentError("The substitutions refer to each other in a cycle: $(keys(given))"))
    end
    expand(parsed) = expand_spatial_functions(
        substitute(parsed, substitutions),
        problem.spec["domain"]["dimension"],
    )
    read(parsed::Union{Symbol,Expr}) = expand(parsed)
    read(number::Real) = Float64(number)
    read(text::AbstractString) = expand(parse_expression(text, names))
    return read
end

"""
Return the values of the parameters and domain lengths, and the numeric bounds of the domain.

Bounds may refer to the side lengths themselves (the web writes `[-L_x/2, -L_x/2 + 400]`), so
each length is `max - min` evaluated with the lengths set to 1 and then 2: it must not change.
"""
function constant_values(problem::Problem, read)
    pairs = problem.spec["domain"]["bounds"]
    probes = map((1.0, 2.0)) do trial
        values = with_parameters(problem, read, lengths(fill(trial, length(pairs))))
        [
            constant(read(hi), values, "bound") - constant(read(lo), values, "bound") for
            (lo, hi) in pairs
        ]
    end
    if !all(isapprox.(probes...; rtol=1e-12))
        throw(ArgumentError("The domain lengths depend on themselves: $pairs"))
    elseif minimum(probes[1]) <= 0
        throw(ArgumentError("Each domain bound must be [min, max] with min < max, not $pairs"))
    end
    values = with_parameters(problem, read, lengths(probes[1]))
    bounds = [Tuple(constant(read(end_), values, "bound") for end_ in pair) for pair in pairs]
    return values, bounds
end

function lengths(sides)
    values = Dict(Symbol("L_", AXIS_NAMES[d]) => Float64(side) for (d, side) in enumerate(sides))
    values[:L], values[:L_min] = maximum(sides), minimum(sides)
    return values
end

"""Add the parameters to `values`, each after those it uses."""
function with_parameters(problem::Problem, read, values)
    pending = Dict(Symbol(name) => read(parsed) for (name, parsed) in problem.parameters)
    while !isempty(pending)
        ready = [k for (k, parsed) in pending if isdisjoint(names_in(parsed), keys(pending))]
        if isempty(ready)
            names = join(sort!(string.(collect(keys(pending)))), ", ")
            throw(ArgumentError("The parameters refer to each other in a cycle: $names"))
        end
        for name in ready
            values[name] = constant(pop!(pending, name), values, "parameter $name")
        end
    end
    return values
end

function constant(parsed, values, what)
    unknown = setdiff(names_in(parsed), keys(values))
    isempty(unknown) && return evaluate(parsed, values)
    names = join(sort!(string.(collect(unknown))), ", ")
    throw(ArgumentError("The $what uses something that isn't a parameter: $names"))
end

function default_spacing(spec, bounds)
    given = get(get(spec, "discretisation", Dict()), "spacing", nothing)
    return something(given, minimum(hi - lo for (lo, hi) in bounds) / 100)
end

function end_time(spec, read, constants)
    given = get(get(spec, "time", Dict()), "end", nothing)
    return isnothing(given) ? nothing : constant(read(given), constants, "end time")
end

"""
Return the values of the names that never change: constants, coordinates and the grid's.

Parameters shadow the grid's names, such as `dx`, but not the coordinates or `t`.
"""
function fixed_values(grid::Grid, lines, constants)
    values = Dict{Symbol,Any}()
    exterior = zeros(size(grid))
    for (d, line) in enumerate(lines)
        values[Symbol("d", AXIS_NAMES[d])] = line.h
        exterior[line.lows] .= 1
        exterior[line.highs] .= 1
    end
    values[:exterior] = exterior
    values[:interior] = 1 .- exterior
    merge!(values, constants)
    for d in eachindex(lines)
        values[Symbol(AXIS_NAMES[d])] = coordinate(grid, d)
    end
    delete!(values, :t)
    return values
end

"""Return the nodes among those `inside` that a species doesn't determine from boundary data."""
function unknown_nodes(inside, boundaries, lines, repeated)
    unknown = copy(inside)
    for (d, (b, line)) in enumerate(zip(boundaries, lines))
        is_periodic(b) && repeated[d] && (unknown[line.highs] .= false)
        b.kind[1] == "dirichlet" && (unknown[line.lows] .= false)
        b.kind[2] == "dirichlet" && (unknown[line.highs] .= false)
    end
    return findall(vec(unknown))
end

"""
    jacobian_sparsity(ode)

Return where the Jacobian of the right-hand side may be non-zero, as a sparse matrix.

It is found species by species from the names that each equation reads, as the entries that are
always zero would slow the factorisation down. An algebraic species passes on the dependences of
its own equation. Integrals and values elsewhere, which would fill the matrix, are left out.
"""
function jacobian_sparsity(ode::SemiDiscrete)
    (; names, boundaries, equations, lines, scope) = ode
    nothing_read = spzeros(Bool, length(ode.rate), length(ode.y0))
    # Which unknowns the field of each species depends on, at each node.
    fields = Dict(u => nothing_read for u in names)
    data_names(i, d) = [a for value in boundaries[i, d].value for a in names_read(value)]
    dirichlet_names(i) = [
        a for b in boundaries[i, :] for
        (kind, value) in zip(b.kind, b.value) if kind == "dirichlet" for a in names_read(value)
    ]

    reading(list) = reduce(.|, reading_one.(list); init=nothing_read)
    function reading_one(name::Symbol)
        haskey(fields, name) && return fields[name]
        field = get(scope.computed, name, nothing)
        isnothing(field) && return nothing_read
        field isa Union{Derivative,Shifted} || return reading(field.reads)
        (; species, axis) = field
        reach = field isa Shifted ? abs.(field.offset) : eachindex(lines) .== axis
        data = reading(reduce(vcat, data_names(species, d) for d in findall(!=(0), reach)))
        return through(stencil(ode, species, reach), fields[names[species]] .| data)
    end
    function equation_reads(i)
        (; reaction, timescale, diffusion) = equations[i]
        found = reading([names_read(reaction); names_read(timescale)])
        for (d, _) in enumerate(lines), (j, u) in enumerate(names)
            diffusion[j, d] === 0.0 && continue
            # A flux reads the coefficient at the nodes on either side.
            sides = fields[u] .| reading(names_read(diffusion[j, d]))
            found = found .| through(stencil(ode, j, eachindex(lines) .== d), sides)
            found = found .| reading(data_names(j, d))
        end
        return found
    end

    for i in ode.dynamic
        position = zeros(Int, size(ode.grid))
        position[ode.nodes[i]] = ode.blocks[i]
        for (d, line) in enumerate(lines)
            if is_periodic(boundaries[i, d]) && ode.repeated[d]
                position[line.highs] = position[line.lows]
            end
        end
        own = findall(!=(0), vec(position))
        fields[names[i]] = pattern(own, position[own], size(nothing_read)...)
    end
    for i in ode.dynamic
        fields[names[i]] = fields[names[i]] .| reading(dirichlet_names(i))
    end
    for i in ode.algebraic
        fields[names[i]] = equation_reads(i) .| reading(dirichlet_names(i))
    end
    rows = map(ode.dynamic) do i
        found = equation_reads(i)
        for (d, line) in enumerate(lines)
            if ode.split[d] && is_periodic(boundaries[i, d])
                # The rate is the mean of those at the two copies of the end node.
                found[line.lows, :] = found[line.lows, :] .| found[line.highs, :]
            end
        end
        found[ode.nodes[i], :]
    end
    return reduce(vcat, rows)
end

pattern(rows, columns, m, n) = sparse(rows, columns, true, m, n, |)

"""Return which unknowns are reached from each node by a stencil, given those at each node."""
function through(stencil, seen)
    counts = SparseMatrixCSC{Int,Int}
    return map(!=(0), counts(stencil) * counts(seen))
end

"""Return the nodes that the values of species `i` up to `reach` nodes away can come from."""
function stencil(ode::SemiDiscrete, i, reach)
    shape = size(ode.grid)
    linear = LinearIndices(shape)
    rows, columns = Int[], Int[]
    steps = Iterators.product(((-r):r for r in reach)...)
    for node in CartesianIndices(shape), step in steps
        sources = ntuple(length(shape)) do d
            period = is_periodic(ode.boundaries[i, d]) ? shape[d] - ode.repeated[d] : 0
            neighbours(node[d], step[d], shape[d], period)
        end
        for source in Iterators.product(sources...)
            push!(rows, linear[node])
            push!(columns, linear[source...])
        end
    end
    return pattern(rows, columns, length(linear), length(linear))
end

"""
Return the nodes that a neighbour `offset` from node `k` of an axis can depend on.

`period` is the number of nodes in a period, or 0. Beyond an end that isn't periodic, they are the
reflected node and the one inside it, which Dirichlet extrapolation uses.
"""
function neighbours(k, offset, last, period)
    m = k + offset
    if period > 0
        wrapped = mod1(m, period)
        # A coefficient may differ at the two copies of the end node.
        return wrapped == 1 && last > period ? (1, last) : (wrapped, wrapped)
    end
    reflected = m < 1 ? 2 - m : m > last ? 2last - m : m
    inside = m < 1 ? 3 - m : m > last ? 2last - m - 1 : m
    return clamp(reflected, 1, last), clamp(inside, 1, last)
end
