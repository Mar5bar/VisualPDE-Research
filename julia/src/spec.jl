# Loading problem specifications, and the checks that need no schema validator. The Python
# package and its tests check specs against the full schema.

using JSON: JSON

const SPEC_VERSION = "0.1.4"

# The names in a spec's `features` list that this package handles.
const SUPPORTED_FEATURES = Set([
    "expressionDerivative",
    "ghostBCs",
    "gridSpacing",
    "gridSpacingInInitialCondition",
    "images",
    "imagesInInitialCondition",
    "initialStateFile",
    "integral",
    "nonLocal",
    "oneSidedDerivative",
    "randomInInitialCondition",
    "secondOrderOneSidedDerivative",
    "timeStep",
    "whiteNoise",
])

const SIDES = (("left", "right"), ("bottom", "top"), ("front", "back"))

"""
    SpecError(message)

Thrown when a spec is invalid or uses a version this code doesn't support.
"""
struct SpecError <: Exception
    message::String
end
Base.showerror(io::IO, e::SpecError) = print(io, "SpecError: ", e.message)

"""
    UnsupportedError(message)

Thrown when a problem is valid but needs something this package can't do.
"""
struct UnsupportedError <: Exception
    message::String
end
Base.showerror(io::IO, e::UnsupportedError) = print(io, "UnsupportedError: ", e.message)

"""
    load_spec(path)

Read a spec from a JSON file as nested `Dict`s and `Vector`s, and check it.

Throws a [`SpecError`](@ref) if the spec's major or minor version differs from this package's,
or its species, diffusion matrix and domain are inconsistent.
"""
function load_spec(path::AbstractString)
    spec = JSON.parsefile(path; dicttype=Dict{String,Any})
    check_spec(spec)
    return spec
end

function check_spec(spec::AbstractDict)
    for key in ("specVersion", "domain", "species", "diffusion")
        haskey(spec, key) || throw(SpecError("The spec has no $key"))
    end
    version = spec["specVersion"]
    if first(split(version, "."), 2) != first(split(SPEC_VERSION, "."), 2)
        throw(SpecError("Unsupported specVersion $version (this code reads $SPEC_VERSION)"))
    end
    species, diffusion, domain = spec["species"], spec["diffusion"], spec["domain"]
    check_values(spec)
    n = length(species)
    if length(diffusion) != n || any(row -> length(row) != n, diffusion)
        throw(SpecError("diffusion must be $(n)x$n to match the species"))
    end
    names = [
        [s["name"] for s in species]
        collect(keys(get(spec, "parameters", Dict())))
        collect(keys(get(spec, "substitutions", Dict())))
    ]
    invalid = filter(name -> !occursin(r"^[A-Za-z]\w*$", name), names)
    if !isempty(invalid)
        throw(
            SpecError("Names must be letters, digits and underscores, from a letter, not $invalid"),
        )
    end
    repeated = sort(unique(filter(name -> count(==(name), names) > 1, names)))
    if !isempty(repeated)
        throw(SpecError("species, parameter and substitution names must differ: $repeated"))
    end
    dimension = domain["dimension"]
    if length(domain["bounds"]) != dimension
        throw(SpecError("domain.bounds must have one [min, max] pair per dimension"))
    end
    sides = sort([side for pair in SIDES[1:dimension] for side in pair])
    for s in species
        given = sort(collect(keys(s["boundaryConditions"])))
        if given != sides
            throw(
                SpecError(
                    "Species $(s["name"]) needs a boundary condition on each of $sides, not $given",
                ),
            )
        end
    end
end

"""Refuse values that would otherwise be misread, such as a misspelt type of condition."""
function check_values(spec)
    require(holds, message) = holds || throw(SpecError(message))
    is_expression(v) = v isa AbstractString && !isempty(v)
    one_of(value, known, what) =
        require(value in known, "$what must be one of $(join(known, ", ")), not $(repr(value))")
    expression(value, what) =
        require(is_expression(value), "$what must be an expression, as text, not $(repr(value))")

    domain = spec["domain"]
    shape = get(domain, "shape", "box")
    one_of(shape, ("box", "mask"), "domain.shape")
    if shape == "mask"
        expression(get(get(domain, "mask", Dict()), "indicator", nothing), "domain.mask.indicator")
    end
    for (name, parameter) in get(spec, "parameters", Dict())
        expression(get(parameter, "value", nothing), "The value of the parameter $name")
    end
    for (name, substitution) in get(spec, "substitutions", Dict())
        expression(substitution, "The substitution $name")
    end
    for s in spec["species"]
        name = s["name"]
        one_of(get(s, "kind", nothing), ("dynamic", "algebraic"), "The kind of $name")
        for key in ("reaction", "initialCondition")
            expression(get(s, key, nothing), "The $key of $name")
        end
        expression(get(s, "timescale", "1"), "The timescale of $name")
        for (side, condition) in s["boundaryConditions"]
            type = get(condition, "type", nothing)
            known = ("periodic", "dirichlet", "neumann", "robin", "ghost")
            one_of(type, known, "The type of $name's condition at the $side")
            type == "periodic" && continue
            expression(get(condition, "value", nothing), "The value of $name at the $side")
        end
    end
    for entry in Iterators.flatten(spec["diffusion"])
        entries = entry isa AbstractVector ? entry : [entry]
        foreach(e -> expression(e, "A diffusion coefficient"), entries)
        require(
            entry isa AbstractString || length(entry) in (2, 3),
            "Anisotropic diffusion needs an entry per dimension, not $(length(entries))",
        )
    end
    seed = get(get(spec, "random", Dict()), "seed", 1)
    require(
        seed isa Real && isinteger(seed) && 1 <= seed <= 4294967294,
        "random.seed must be a whole number from 1 to 4294967294, not $seed",
    )
end
