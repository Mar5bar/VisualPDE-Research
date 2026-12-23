@testset "inconsistent specs are refused" begin
    changes = [
        spec -> spec["specVersion"] = "9.0.0",
        spec -> delete!(spec, "species"),
        spec -> spec["diffusion"] = [["1", "0"]],
        spec -> spec["parameters"] = Dict("T" => Dict("value" => "1")),
        spec -> spec["domain"]["bounds"] = [[0, 1], [0, 1]],
        spec -> delete!(spec["species"][1]["boundaryConditions"], "left"),
        spec -> spec["domain"]["shape"] = "mask",
        spec -> spec["domain"]["shape"] = "Mask",
        spec -> spec["species"][1]["boundaryConditions"]["left"] = condition("Dirichlet"),
        spec -> spec["species"][1]["boundaryConditions"]["left"] = Dict("type" => "dirichlet"),
        spec -> spec["species"][1]["kind"] = "static",
        spec -> spec["species"][1]["timescale"] = 2,
        spec -> spec["parameters"] = Dict("k" => Dict("value" => 1)),
        spec -> spec["diffusion"] = [[["1"]]],
        spec -> spec["random"] = Dict("seed" => 0),
        spec -> spec["species"][1]["name"] = "1a",
        spec -> spec["parameters"] = Dict("_a" => Dict("value" => "1")),
    ]
    for change in changes
        spec = heat()
        change(spec)
        @test_throws SpecError Problem(spec)
    end
end

@testset "a parameter $name $(wins ? "shadows" : "doesn't shadow") the built-in name" for (
    name,
    wins,
) in (
    "dx" => true,
    "interior" => true,
    "exterior" => true,
    "e" => true,
    "dt" => true,
    "u_x" => true,
    "x" => false,
    "t" => false,
)
    # Whether it is used alone, or with something that varies.
    for reaction in (name, "$name + 0*x*u"), t in (0.0, 2.0)
        parameters = Dict(name => "5")
        species = [("u", reaction, "x", [NEUMANN, NEUMANN])]
        ode = discretise(Problem(model(species, [["0"]]; parameters)); spacing=0.5)
        expected = wins ? fill(5, 3) : name == "x" ? [0, 0.5, 1] : fill(t, 3)
        @test rate(ode, ode.y0, t) == expected
        @test quantity(ode, name, "max")(t, ode.y0) == maximum(expected)
    end
end

@testset "a species shadows the built-in name $name" for name in ("x", "dx", "e", "interior")
    spec = model([(name, "1 + $name", "0.25", [NEUMANN, NEUMANN])], [["1"]])
    @test rate(discretise(Problem(spec); spacing=0.5)) == fill(1.25, 3)
end

@testset "a derivative can be taken whose name a parameter has" begin
    species = [("u", "(u)_xb - u_x", "x^2", [NEUMANN, NEUMANN])]
    spec = model(species, [["0"]]; parameters=Dict("u_x" => "5"))
    @test rate(discretise(Problem(spec); spacing=0.5))[2:3] ≈ [0.5, 1.5] .- 5
    # A parameter isn't a function.
    spec = model([("u", "H(x)", "0", [NEUMANN, NEUMANN])], [["0"]]; parameters=Dict("H" => "1"))
    @test_throws "unknown function H" Problem(spec)
end

@testset "what isn't supported is refused" begin
    spec = heat()
    spec["features"] = ["webFunctions"]
    @test_throws UnsupportedError Problem(spec)
    cube = model([("u", "0", "0", fill(NEUMANN, 6))], [["1"]]; bounds=fill([0, 1], 3))
    @test_throws "3D" discretise(Problem(cube))
    timed = model([("t", "0", "0", [NEUMANN, NEUMANN])], [["1"]])
    @test_throws "called t" discretise(Problem(timed))
end

@testset "the example is the repository's" begin
    original = joinpath(@__DIR__, "..", "..", "spec", "examples", "gray-scott-2d.json")
    copied = joinpath(@__DIR__, "..", "examples", "gray-scott-2d.json")
    @test Problem(load_spec(copied)) isa Problem
    # The rest of the repository is absent when the package is installed by itself.
    isfile(original) && @test read(copied, String) == read(original, String)
end
