# The symplectic method (docs/decisions/0016).

using VisualPDEResearch: separate

oscillator(u_rate="v", v_rate="-sin(u)") = model(
    [("u", u_rate, "1", [PERIODIC, PERIODIC]), ("v", v_rate, "0", [PERIODIC, PERIODIC])],
    no_diffusion(2);
    t_end=5,
)

wave(; damping="0", t_end=1) = model(
    [("u", "v", "cos(pi*x)", [NEUMANN, NEUMANN]), ("v", "0", "0", [NEUMANN, NEUMANN])],
    [[damping, "0"], ["1", "0"]];
    t_end,
)

@testset "the symplectic method is fourth order" begin
    for spec in (oscillator(), oscillator("v + cos(3*t)", "-sin(u) + sin(2*t)"))
        ode = discretise(Problem(spec); spacing=0.5)
        exact = solve(ode; output_times=[0, 5], rtol=1e-12, atol=1e-13).fields
        errors = map((0.5, 0.25, 0.125)) do dt
            found = solve(ode; method="symplectic", output_times=[0, 5], dt).fields
            maximum(maximum(abs, found[u][:, 2] - exact[u][:, 2]) for u in ("u", "v"))
        end
        @test all(k -> isapprox(log2(errors[k] / errors[k+1]), 4; atol=0.4), 1:2)
    end
end

@testset "a wave is accurate with the step that is chosen" begin
    for (space, frequency, fastest) in
        (("spectral", pi, 10 * pi), ("finiteDifference", 20 * sin(pi / 20), 20))
        ode = discretise(Problem(wave()); spacing=0.1, space)
        solution = solve(ode; method="symplectic")
        @test Dict(solution.options)["dt"] ≈ 1 / fastest rtol = 0.1
        exact = cos.(pi .* ode.grid.axes[1]) .* cos.(frequency .* solution.t')
        @test maximum(abs, solution.fields["u"] - exact) < 1e-5
    end
end

@testset "the energy of a wave does not drift" begin
    ode = discretise(Problem(wave(; t_end=400)); spacing=0.1)
    changes = map((("symplectic", nothing), ("RK45", 1e-5))) do (method, rtol)
        solution = solve(ode; method, rtol, output_times=range(0, 400, 21))
        u, v = solution.fields["u"], solution.fields["v"]
        weights = [k in (1, 11) ? 0.05 : 0.1 for k in 1:11]
        energy = vec(sum(abs2, diff(u; dims=1); dims=1)) ./ 0.1 .+ vec(weights' * v .^ 2)
        abs.(energy ./ energy[1] .- 1)
    end
    @test maximum(changes[1]) < 1e-5
    @test changes[2][end] > 20 * maximum(changes[1])
end

@testset "steps divide the time between outputs equally" begin
    ode = discretise(Problem(oscillator()); spacing=0.5)
    output_times = [0.1, 0.35, 2.9, 5]
    ours = solve(ode; method="symplectic", output_times, dt=0.1)
    exact = solve(ode; output_times, rtol=1e-11, atol=1e-12)
    @test maximum(abs, ours.fields["u"] - exact.fields["u"]) < 1e-5
end

@testset "only models with two groups suit" begin
    groups = separate(discretise(Problem(wave()); spacing=0.1))
    @test [g.species for g in groups] == [[1], [2]]
    damped = discretise(Problem(wave(; damping="0.1")); spacing=0.1)
    reason = "that of u, which diffuses with coefficient 0.1"
    @test_throws reason solve(damped; method="symplectic")
    # A dependence that is absent at the start time, and one that is absent at the end.
    for reaction in ("v - t*u", "v - (5 - t)*u")
        ode = discretise(Problem(oscillator(reaction)); spacing=0.5)
        @test_throws "that of u" separate(ode)
    end
    # Each drives the next, in a ring of three.
    ring =
        [(u, rate, "1", [PERIODIC, PERIODIC]) for (u, rate) in ("u" => "v", "v" => "w", "w" => "u")]
    ode = discretise(Problem(model(ring, no_diffusion(3))); spacing=0.5)
    @test_throws "two groups" solve(ode; method="symplectic")
end

@testset "a step longer than the time between outputs is cut to it" begin
    ode = discretise(Problem(oscillator()); spacing=0.5)
    solutions = [solve(ode; method="symplectic", output_times=[0.1], dt) for dt in (0.1, 1e10)]
    @test solutions[1].fields["u"] == solutions[2].fields["u"]
    # With no time to cover, there is no step to choose.
    @test all(==(1), solve(ode; method="symplectic", output_times=[0]).fields["u"])
end

@testset "too long a step is reported" begin
    ode = discretise(Problem(wave(; t_end=100)); spacing=0.1)
    @test_throws "blew up" solve(ode; method="symplectic", dt=1)
end

@testset "equations that use the time step need to be given it" begin
    ode = discretise(Problem(oscillator("v*dt/0.01")); spacing=0.5)
    @test_throws "pass dt" solve(ode; method="symplectic")
    ours = solve(ode; method="symplectic", dt=0.01, output_times=[5])
    exact = solve(discretise(Problem(oscillator()); spacing=0.5); output_times=[5], rtol=1e-10)
    @test ours.fields["u"] ≈ exact.fields["u"] rtol = 1e-6
end
