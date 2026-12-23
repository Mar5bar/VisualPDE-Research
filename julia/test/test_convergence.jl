@testset "the heat equation's convergence check shows second order" begin
    result = convergence_test(Problem(heat()); spacings=[0.1, 0.05, 0.025], rtol=1e-9, atol=1e-12)
    @test result.spacings ≈ [0.1, 0.05, 0.025]
    @test length(result.differences["T"]) == 2
    @test only(result.orders["T"]) ≈ 2 atol = 0.1
    @test only(result.rms_orders["T"]) ≈ 2 atol = 0.1
end

@testset "grids needn't nest, or be square" begin
    sides = fill(NEUMANN, 4)
    species = [("T", "0", "cos(pi*x)*cos(pi*y/2)", sides)]
    spec = model(species, [["1"]]; bounds=[[0, 1], [0, 2]])
    # The change from linear interpolation is second order too.
    result = convergence_test(Problem(spec); spacings=[0.1, 0.07, 0.049], rtol=1e-8)
    @test 1 < only(result.orders["T"]) < 3.5
    nested = convergence_test(Problem(spec); spacings=[0.2, 0.1, 0.05], rtol=1e-9, atol=1e-12)
    @test only(nested.orders["T"]) ≈ 2 atol = 0.1
end

@testset "spacings default to the spec's, halved twice" begin
    spec = heat()
    spec["discretisation"] = Dict("spacing" => 0.1)
    for grid_type in ("vertex", "web")
        @test convergence_test(Problem(spec); grid_type).spacings ≈ [0.1, 0.05, 0.025]
    end
end

@testset "fixed-step schemes scale dt with the square of the spacing" begin
    options = (; method="forwardEuler", dt=0.004, t_end=0.02)
    result = convergence_test(Problem(heat()); spacings=[0.1, 0.05], options...)
    @test [Dict(s.options)["dt"] for s in result.solutions] ≈ [0.004, 0.001]
end

@testset "spacings must decrease" begin
    for spacings in ([0.1], [0.05, 0.1], [0.1, 0], [0.1, 0.1])
        @test_throws "decreasing" convergence_test(Problem(heat()); spacings)
    end
end

@testset "solutions must end together, and not have white noise" begin
    ode = discretise(Problem(heat()); spacing=0.1)
    solutions = [solve(ode; t_end) for t_end in (0.1, 0.05)]
    @test_throws "different times" compare_solutions(Problem(heat()), solutions)
    noisy = Problem(model([("u", "WhiteNoise", "0", [NEUMANN, NEUMANN])], [["0"]]))
    @test_throws "White noise" convergence_test(noisy; spacings=[0.2, 0.1], dt=0.01)
end

@testset "an exact solution has no differences" begin
    still = Problem(model([("u", "0", "1", [NEUMANN, NEUMANN])], [["1"]]))
    result = convergence_test(still; spacings=[0.2, 0.1, 0.05])
    @test all(==(0), result.differences["u"])
end
