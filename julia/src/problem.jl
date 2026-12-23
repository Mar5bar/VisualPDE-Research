# The mathematical problem described by a spec, with no numerical choices (docs/decisions/0001).

struct Species
    name::String
    kind::String
    timescale::Parsed
    reaction::Parsed
    initial_condition::Parsed
    boundary_conditions::Dict{String,Any}
end

"""
    Problem(spec)

The mathematical problem described by a spec, with its expressions parsed.

# Fields
- `spec`: the spec, as [`load_spec`](@ref) returns it.
- `species`: each species' name, kind, timescale, reaction, initial condition and boundary
  conditions.
- `diffusion`: a matrix of vectors, each with one coefficient, or one per dimension for
  anisotropic diffusion.
- `parameters`: the parameters' values by name.

Throws a [`SpecError`](@ref) if the spec is invalid, or an [`UnsupportedError`](@ref) if it uses a
feature that this package doesn't support.
"""
struct Problem
    spec::Dict{String,Any}
    species::Vector{Species}
    diffusion::Matrix{Vector{Parsed}}
    parameters::Dict{String,Parsed}
end

function Problem(spec::Dict{String,Any})
    check_spec(spec)
    unsupported = sort(setdiff(get(spec, "features", []), SUPPORTED_FEATURES))
    if !isempty(unsupported)
        throw(UnsupportedError("The spec uses features not yet supported: $unsupported"))
    end
    names = user_names(spec)
    read(text) = parse_expression(text, names)
    species = [
        Species(
            s["name"],
            s["kind"],
            read(get(s, "timescale", "1")),
            read(s["reaction"]),
            read(s["initialCondition"]),
            s["boundaryConditions"],
        ) for s in spec["species"]
    ]
    n = length(species)
    entries = [spec["diffusion"][i][j] for i in 1:n, j in 1:n]
    diffusion = map(e -> Parsed[read(text) for text in (e isa Vector ? e : [e])], entries)
    given = get(spec, "parameters", Dict())
    parameters = Dict{String,Parsed}(k => read(v["value"]) for (k, v) in given)
    return Problem(spec, species, diffusion, parameters)
end

"""The names that the user chose, which shadow the constants `pi` and `e`."""
function user_names(spec)
    chosen = Set{String}(s["name"] for s in spec["species"])
    for key in ("parameters", "substitutions")
        union!(chosen, keys(get(spec, key, Dict())))
    end
    return chosen
end
