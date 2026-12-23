# Convergence checks: re-solving a problem at a sequence of spacings (docs/decisions/0007).

"""
The differences between solutions of one problem at a sequence of spacings.

# Fields
- `spacings`: the spacing of each solution's grid (the largest, if its sides differ), coarsest
  first.
- `solutions`: the [`Solution`](@ref) at each spacing.
- `differences`: for each species, the largest difference between successive solutions at the final
  time, on the coarsest grid's nodes: one fewer than the spacings.
- `orders`: for each species, the observed order of convergence from successive differences,
  `log(d[k] / d[k+1]) / log(h[k] / h[k+1])`: two fewer than the spacings. It assumes that the
  spacings shrink by a constant ratio.
- `rms_differences`, `rms_orders`: as `differences` and `orders`, with the root mean square of the
  differences over the coarsest grid's nodes in place of the largest.
"""
struct Convergence
    spacings::Vector{Float64}
    solutions::Vector{Solution}
    differences::Dict{String,Vector{Float64}}
    orders::Dict{String,Vector{Float64}}
    rms_differences::Dict{String,Vector{Float64}}
    rms_orders::Dict{String,Vector{Float64}}
end

"""
    convergence_test(problem; spacings=nothing, grid_type, space, dt=nothing, kwargs...)

Solve a problem at a sequence of spacings, and compare the solutions in a [`Convergence`](@ref).

# Arguments
- `spacings`: decreasing spacings, at least two. Defaults to the spacing of the grid that
  [`discretise`](@ref) would use, then half and a quarter of it.
- `grid_type`, `space`: as for [`discretise`](@ref). Spectral solutions converge faster than any
  fixed order while their grids resolve them.
- `dt`: the time step of a fixed-step scheme at the first spacing. It is scaled by the square of the
  spacing after that, which keeps the scheme stable.
- `kwargs`: the other options of [`solve`](@ref).

Throws an `ArgumentError` if the spacings aren't positive and decreasing, or the problem has white
noise.
"""
function convergence_test(
    problem::Problem;
    spacings=nothing,
    grid_type="vertex",
    space="finiteDifference",
    dt=nothing,
    kwargs...,
)
    if isnothing(spacings)
        spacings = base_spacing(problem, grid_type) ./ [1, 2, 4]
    end
    if length(spacings) < 2 || any(<=(0), spacings) || any(>=(0), diff(spacings))
        throw(ArgumentError("Spacings must be positive and decreasing, at least two: $spacings"))
    end
    solutions = Solution[]
    for spacing in spacings
        if !isempty(solutions)
            first_dt = get(Dict(solutions[1].options), "dt", nothing)
            isnothing(first_dt) || (dt = first_dt * (spacing / spacings[1])^2)
        end
        ode = discretise(problem; spacing, grid_type, space)
        if !isempty(ode.noisy)
            throw(
                ArgumentError("White noise differs on every grid, so its solutions don't converge"),
            )
        end
        push!(solutions, solve(ode; dt, kwargs...))
    end
    return compare_solutions(problem, solutions)
end

"""
Return the spacing to refine from: the largest of the vertex grid, so that halving it halves every
step, or the one that the web grid was asked for.
"""
function base_spacing(problem::Problem, grid_type)
    if grid_type == "web"
        # Measuring it from the nodes can round it up, and then floor(L/h) loses a cell.
        given = get(get(problem.spec, "discretisation", Dict()), "spacing", nothing)
        isnothing(given) || return Float64(given)
    end
    return maximum(grid_spacing(discretise(problem; grid_type).grid))
end

"""
    compare_solutions(problem, solutions)

Compare solutions of one problem at different spacings, coarsest first, as
[`convergence_test`](@ref) does.

Each solution at the final time is interpolated onto the first solution's grid, so the grids needn't
nest: linearly, or by evaluating its Fourier series if it was solved with spectral methods, as
interpolating linearly would hide their accuracy. Throws an `ArgumentError` if the solutions end at
different times.
"""
function compare_solutions(problem::Problem, solutions::Vector{Solution})
    ends = [s.t[end] for s in solutions]
    if !all(t -> isapprox(t, ends[1]; rtol=1e-12), ends)
        throw(ArgumentError("The solutions end at different times: $ends"))
    end
    h = [maximum(grid_spacing(s.grid)) for s in solutions]
    changes = Dict(
        species.name => diff([resampled(s, species, solutions[1].grid) for s in solutions]) for
        species in problem.species
    )
    # A difference of zero (an exact solution) gives an infinite or undefined order.
    orders(sizes) = Dict(
        name => log.(d[1:(end-1)] ./ d[2:end]) ./ log.(h[1:(end-2)] ./ h[2:(end-1)]) for
        (name, d) in sizes
    )
    largest = Dict(name => [maximum(abs, c) for c in cs] for (name, cs) in changes)
    rms = Dict(name => [sqrt(sum(abs2, c) / length(c)) for c in cs] for (name, cs) in changes)
    return Convergence(h, solutions, largest, orders(largest), rms, orders(rms))
end

"""Return a species' final field, interpolated onto another grid an axis at a time."""
function resampled(solution::Solution, species::Species, target::Grid)
    field = solution.fields[species.name]
    is_spectral = Dict(solution.options)["space"] == "spectral"
    values = collect(selectdim(field, ndims(field), length(solution.t)))
    for (d, (nodes, wanted)) in enumerate(zip(solution.grid.axes, target.axes))
        if is_spectral
            symmetry = SYMMETRIES[species.boundary_conditions[SIDES[d][1]]["type"]]
            h = grid_spacing(solution.grid)[d]
            at(line) = series_at(collect(line), symmetry, h, wanted .- nodes[1])
            values = mapslices(at, values; dims=d)
            continue
        end
        below = clamp.(searchsortedlast.(Ref(nodes), wanted), 1, length(nodes) - 1)
        weight = (wanted .- nodes[below]) ./ (nodes[below .+ 1] .- nodes[below])
        w = reshape(weight, ntuple(a -> a == d ? length(weight) : 1, ndims(values)))
        values = (1 .- w) .* selectdim(values, d, below) .+ w .* selectdim(values, d, below .+ 1)
    end
    return values
end
