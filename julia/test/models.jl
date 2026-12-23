# Specs for the tests, which must run without the rest of the repository.

condition(type, value="0") = Dict{String,Any}("type" => type, "value" => value)

const NEUMANN = condition("neumann")
const DIRICHLET = condition("dirichlet")
const PERIODIC = Dict{String,Any}("type" => "periodic")

"""
A spec for `species`, a list of `(name, reaction, initial condition, sides)`, where `sides` has the
condition at each end of x, then y.
"""
function model(species, diffusion; bounds=[[0, 1]], t_end=0.1, parameters=Dict())
    names = ("left", "right", "bottom", "top", "front", "back")[1:(2*length(bounds))]
    listed = map(species) do (name, reaction, initial, sides)
        Dict{String,Any}(
            "name" => name,
            "kind" => "dynamic",
            "reaction" => reaction,
            "initialCondition" => initial,
            "boundaryConditions" => Dict{String,Any}(zip(names, sides)),
        )
    end
    return Dict{String,Any}(
        "specVersion" => "0.1.3",
        "title" => "Test model",
        "domain" => Dict{String,Any}("dimension" => length(bounds), "bounds" => bounds),
        "parameters" =>
            Dict{String,Any}(k => Dict{String,Any}("value" => v) for (k, v) in parameters),
        "species" => collect(Any, listed),
        "diffusion" => diffusion,
        "time" => Dict{String,Any}("start" => 0, "end" => t_end),
    )
end

heat(; kwargs...) = model([("T", "0", "cos(2*pi*x)", [NEUMANN, NEUMANN])], [["1"]]; kwargs...)

"""The largest error at the end of a solve, given the exact solution `exact(t, coordinates...)`."""
function max_error(spec, spacing, exact; grid_type="vertex", rtol=1e-10, atol=1e-12, kwargs...)
    ode = discretise(Problem(spec); spacing, grid_type)
    solution = solve(ode; rtol, atol, kwargs...)
    field = selectdim(
        solution.fields[spec["species"][1]["name"]],
        length(ode.grid.axes) + 1,
        length(solution.t),
    )
    nodes = Iterators.product(ode.grid.axes...)
    return maximum(abs(u - exact(solution.t[end], node...)) for (u, node) in zip(field, nodes))
end

"""The order of convergence that errors show when each step halves the last."""
order(errors) = log2(errors[end-1] / errors[end])

"""Restrict a model to where `indicator` is positive."""
function masked(spec, indicator)
    spec = deepcopy(spec)
    merge!(spec["domain"], Dict("shape" => "mask", "mask" => Dict("indicator" => indicator)))
    return spec
end

"""Make some of a model's species algebraic."""
function with_algebraic(spec, names...)
    foreach(s -> s["name"] in names && (s["kind"] = "algebraic"), spec["species"])
    return spec
end

no_diffusion(n) = [fill("0", n) for _ in 1:n]

rate(ode, y=ode.y0, t=ode.t0) = rhs!(similar(y), ode, t, y)
