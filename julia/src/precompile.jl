# Compile the solvers when the package is installed, so that a run spends less time starting.

using PrecompileTools: @compile_workload

side_of(type) = Dict{String,Any}("type" => type, "value" => "0")
function small_model(dimension, reactions, diffusion)
    types = ("neumann", "neumann", "periodic", "periodic")
    sides = [name for pair in SIDES[1:dimension] for name in pair]
    species = map(("u", "v"), reactions) do name, reaction
        Dict{String,Any}(
            "name" => name,
            "kind" => "dynamic",
            "reaction" => reaction,
            "initialCondition" => "Bump(L_x/2, L_x/2, L_x/4)",
            "boundaryConditions" => Dict{String,Any}(zip(sides, side_of.(types))),
        )
    end
    return Dict{String,Any}(
        "specVersion" => SPEC_VERSION,
        "domain" => Dict{String,Any}(
            "dimension" => dimension,
            "bounds" => [Any[0, 1] for _ in 1:dimension],
        ),
        "discretisation" => Dict{String,Any}("spacing" => 0.2),
        "parameters" => Dict{String,Any}("a" => Dict{String,Any}("value" => "1")),
        "species" => collect(Any, species),
        "diffusion" => Any[Any[diffusion[1], "0"], Any["0", diffusion[2]]],
        "time" => Dict{String,Any}("start" => 0, "end" => 0.01),
    )
end

const REACTIONS = ("a*u*v - u", "a*u*v - u")
# Numbers in place of expressions compile different code.
const SMALL_MODELS = ((REACTIONS, ("1", "a + u")), (("0", "0"), ("1", "1")))

function solve_small_models(methods; models=SMALL_MODELS, space="finiteDifference")
    for dimension in (1, 2), (reactions, diffusion) in models, method in methods
        mktempdir() do directory
            write_json(
                joinpath(directory, "spec.json"),
                small_model(dimension, reactions, diffusion),
            )
            quantities = Dict("peak" => Dict("expression" => "u", "reduce" => "max"))
            options =
                Dict("method" => method, "dt" => 1e-3, "space" => space, "quantities" => quantities)
            write_json(joinpath(directory, "run.json"), options)
            run(directory; log=devnull)
        end
    end
end

@compile_workload begin
    solve_small_models(("RK45", FIXED_STEP...))
    for space in ("finiteDifference", "spectral")
        solve_small_models(("RK45", "ETDRK4"); models=((REACTIONS, ("1", "1")),), space)
    end
    solve_small_models(("symplectic",); models=((("v", "-u"), ("0", "0")),))
end
