# Integrating a semi-discretised problem in time.

using OrdinaryDiffEqLowOrderRK: DP5

# The browser's schemes, which take a fixed step dt (docs/decisions/0007).
const FIXED_STEP = ("forwardEuler", "adamsBashforth2", "midpoint", "rungeKutta4")
const ADAPTIVE = ("RK45", "BDF", "ETDRK4")
# The methods that can solve equations that use dt (docs/decisions/0018).
const USE_DT = (FIXED_STEP..., "symplectic")

"""
The solution of a problem at the output times.

# Fields
- `t`: the output times.
- `grid`: the grid.
- `fields`: each species' field by name, indexed `[x, y, time]`.
- `options`: the numerical choices that were used, under their names in `result.h5`: `method`,
  `gridType`, `space`, `spacing`, and `rtol` and `atol` or `dt`.
- `quantities`: the values of each quantity asked of [`solve`](@ref) at the output times, by name.
"""
struct Solution
    t::Vector{Float64}
    grid::Grid
    fields::Dict{String,Array{Float64}}
    options::Vector{Pair{String,Any}}
    quantities::Dict{String,Vector{Float64}}
end

"""
    solve(ode::SemiDiscrete; method, t_end, output_times, rtol, atol, dt, quantities, progress)

Integrate a semi-discretised problem in time, and return a [`Solution`](@ref).

Each option defaults to the spec's hint (`solver`, `time`), then to the default below.

# Arguments
- `method`: one of
  - `"RK45"`, the default (docs/decisions/0008);
  - `"BDF"`, which needs `using OrdinaryDiffEqBDF` first;
  - `"ETDRK4"`, which treats constant diffusion exactly (docs/decisions/0013);
  - `"symplectic"`, for models that conserve an energy (docs/decisions/0016);
  - the browser's fixed-step schemes `"forwardEuler"`, `"adamsBashforth2"`, `"midpoint"` and
    `"rungeKutta4"`.

  These mean the same in every backend (docs/decisions/0005 and 0007). A problem with a mask that
  changes in time needs a fixed-step scheme, and one with white noise needs `"forwardEuler"`; they
  default to it (docs/decisions/0011). One whose equations use the time step `dt` needs a fixed-step
  scheme or `"symplectic"`, and defaults to `"rungeKutta4"` (docs/decisions/0018).
- `t_end`: the end time. Required if the spec's `time.end` is null.
- `output_times`: the times at which to record the solution, increasing and within the time span.
  Defaults to the spec's `outputTimes`, or 101 equally spaced times if there are none or `t_end`
  is given.
- `rtol`, `atol`: tolerances for adaptive methods. Default 1e-6 and 1e-9.
- `dt`: the time step for the fixed-step schemes and `"symplectic"`. Defaults to the spec's
  `solver.dt`. After that, the fixed-step schemes use the step the web used (`provenance.web.dt`),
  and `"symplectic"` one that resolves the model's fastest oscillation. To land on each output
  time, the fixed-step schemes shorten the last step before it, and `"symplectic"` divides the time
  since the last output into equal steps of at most `dt`.
- `quantities`: numbers to compute at every output time, as
  `Dict(name => Dict("expression" => ..., "reduce" => ...))` ([`quantity`](@ref)).
- `progress`: a function called with the time at each evaluation of the right-hand side.

Throws an `ArgumentError` for invalid options, an [`UnsupportedError`](@ref) for a problem that
`"ETDRK4"` or `"symplectic"` doesn't suit, and an error if the integrator fails or a
fixed-step scheme's solution stops being finite.
"""
function SciMLBase.solve(
    ode::SemiDiscrete;
    method=nothing,
    t_end=nothing,
    output_times=nothing,
    rtol=nothing,
    atol=nothing,
    dt=nothing,
    quantities=Dict(),
    progress=Returns(nothing),
)
    spec = ode.problem.spec
    hints = get(spec, "solver", Dict())
    hint(name) = get(hints, name, nothing)
    needs_steps = is_moving(ode.mask) || !isempty(ode.noisy)
    default = needs_steps ? "forwardEuler" : ode.uses_dt ? "rungeKutta4" : "RK45"
    method = something(method, hint("method"), default)
    if !isempty(ode.noisy) && method != "forwardEuler"
        throw(ArgumentError("White noise needs the method forwardEuler, not $method"))
    elseif is_moving(ode.mask) && !(method in FIXED_STEP)
        known = join(FIXED_STEP, ", ")
        throw(
            ArgumentError(
                "A mask that changes in time needs a fixed-step method ($known), not $method",
            ),
        )
    end
    if ode.uses_dt && !(method in USE_DT)
        known = join(USE_DT, ", ")
        throw(
            ArgumentError(
                "The equations use the time step dt, so they need a method with fixed steps " *
                "($known), not $method",
            ),
        )
    end
    if ode.space == "spectral" && method == "BDF"
        throw(ArgumentError("BDF is too slow in spectral space: use ETDRK4 or RK45"))
    end
    times = choose_times(ode, t_end, output_times)
    options = Pair{String,Any}[
        "method"=>method,
        "gridType"=>ode.grid_type,
        "space"=>ode.space,
        "spacing"=>grid_spacing(ode.grid),
    ]
    measures = Dict(name => quantity(ode, q["expression"], q["reduce"]) for (name, q) in quantities)
    f = RightHandSide(ode, progress)
    if method in FIXED_STEP
        web = get(get(spec, "provenance", Dict()), "web", Dict())
        dt = something(dt, hint("dt"), get(web, "dt", nothing), Some(nothing))
        isnothing(dt) && throw(ArgumentError("$method needs a time step: pass dt"))
        check_step(dt)
        push!(options, "dt" => Float64(dt))
        states = fixed_step(f, times, Float64(dt), method)
    elseif method == "symplectic"
        groups = separate(ode)
        dt = something(dt, hint("dt"), Some(nothing))
        if !isnothing(dt)
            check_step(dt)
        else
            if ode.uses_dt
                throw(
                    ArgumentError(
                        "symplectic can't choose the time step of equations that use it: pass dt",
                    ),
                )
            end
            dt = resolving_step(ode, groups, times[end] - ode.t0)
        end
        push!(options, "dt" => Float64(dt))
        states = symplectic(f, groups, times, Float64(dt))
    elseif method in ADAPTIVE
        rtol, atol = something(rtol, hint("rtol"), 1e-6), something(atol, hint("atol"), 1e-9)
        if method == "BDF" && isempty(methods(bdf))
            throw(ArgumentError("BDF needs another package: run `using OrdinaryDiffEqBDF` first"))
        end
        # Only ETDRK4 can do without one, if it has a relative tolerance.
        if atol < 0 || (atol == 0 && (method != "ETDRK4" || rtol <= 0))
            throw(ArgumentError("$method needs an absolute tolerance above zero"))
        end
        push!(options, "rtol" => Float64(rtol), "atol" => Float64(atol))
        states = if method == "ETDRK4"
            exponential(f, times, rtol, atol)
        else
            adaptive(f, times, method, rtol, atol)
        end
    else
        known = join((ADAPTIVE..., USE_DT...), ", ")
        throw(ArgumentError("The Julia backend has no method $method, only $known"))
    end
    step = get(Dict(options), "dt", nothing)
    measured = Dict{String,Vector{Float64}}(name => Float64[] for name in keys(measures))
    frames = map(zip(times, states)) do (t, y)
        frame = fields(ode, t, y; dt=step)
        # In the state that fields has just set.
        foreach(((name, q),) -> push!(measured[name], reduced(q, step)), measures)
        frame
    end
    stacked = Dict(name => stack(f[name] for f in frames) for name in keys(first(frames)))
    return Solution(times, ode.grid, stacked, options, measured)
end

check_step(dt) = dt > 0 || throw(ArgumentError("The time step dt must be positive, not $dt"))

"""The right-hand side as the integrators call it: `f(dydt, y, p, t)`."""
struct RightHandSide
    ode::SemiDiscrete
    progress::Any
end

function (f::RightHandSide)(dydt, y, p, t; noise=nothing, dt=nothing, species=f.ode.dynamic)
    f.progress(t)
    rhs!(dydt, f.ode, t, y, noise; dt, species)
    return nothing
end

function choose_times(ode::SemiDiscrete, t_end, output_times)
    if isnothing(output_times) && isnothing(t_end)
        output_times = get(get(ode.problem.spec, "time", Dict()), "outputTimes", nothing)
    end
    t_end = something(t_end, ode.t_end, Some(nothing))
    if isnothing(t_end)
        throw(ArgumentError("The spec's time.end is null (open-ended), so pass t_end"))
    end
    times = Vector{Float64}(something(output_times, range(ode.t0, t_end, 101)))
    if isempty(times) || any(<=(0), diff(times)) || times[1] < ode.t0 || times[end] > t_end
        throw(ArgumentError("Output times must increase within [$(ode.t0), $t_end], not $times"))
    end
    return times
end

"""
    ODEProblem(ode::SemiDiscrete, t_end=ode.t_end; implicit=false)

Give a semi-discretised problem to the solvers of DifferentialEquations.jl, for methods that
[`solve`](@ref) doesn't offer. `implicit` adds the sparsity of the Jacobian, which implicit methods
need to be fast. They must use finite differences for it, as in
`FBDF(; autodiff=AutoFiniteDiff())`. In spectral space, the Jacobian is full and `implicit` does
nothing. [`fields`](@ref) turns their solution into fields.

Throws an `ArgumentError` for a problem with white noise, a mask that changes in time or equations
that use the time step, which aren't ordinary differential equations.
"""
function SciMLBase.ODEProblem(ode::SemiDiscrete, t_end=ode.t_end; implicit=false)
    if is_moving(ode.mask) || !isempty(ode.noisy) || ode.uses_dt
        throw(
            ArgumentError(
                "White noise, the time step dt and masks that change in time need this package's " *
                "own solve",
            ),
        )
    end
    return ode_problem(RightHandSide(ode, Returns(nothing)), t_end, implicit)
end

function ode_problem(f::RightHandSide, t_end, implicit)
    prototype = implicit && f.ode.space != "spectral" ? Float64.(jacobian_sparsity(f.ode)) : nothing
    integrand = SciMLBase.ODEFunction{true}(f; jac_prototype=prototype)
    return SciMLBase.ODEProblem(integrand, f.ode.y0, (f.ode.t0, t_end))
end

"""The algorithm for BDF, from the extension that OrdinaryDiffEqBDF loads."""
function bdf end

function adaptive(f::RightHandSide, times, method, rtol, atol)
    (; t0, y0) = f.ode
    times[end] == t0 && return [y0]
    algorithm = method == "RK45" ? DP5() : bdf()
    result = solve(
        ode_problem(f, times[end], method == "BDF"),
        algorithm;
        reltol=rtol,
        abstol=atol,
        saveat=times,
        save_start=times[1] == t0,
        maxiters=typemax(Int),
    )
    if !SciMLBase.successful_retcode(result)
        reached = isempty(result.t) ? t0 : result.t[end]
        error("$method failed after t = $reached: $(result.retcode)")
    end
    return result.u
end

"""Set `out` to `y + h * k`."""
function advance!(out, y, h, k)
    in_parts(eachindex(out, y, k)) do part
        @inbounds @simd ivdep for i in part
            out[i] = y[i] + h * k[i]
        end
    end
end

"""Add the weighted mean of the four slopes of `rungeKutta4`, times `h`, to `y`."""
function finish_step!(y, h, k1, k2, k3, k4)
    in_parts(eachindex(y, k1, k2, k3, k4)) do part
        @inbounds @simd ivdep for i in part
            y[i] += h / 6 * (k1[i] + 2 * (k2[i] + k3[i]) + k4[i])
        end
    end
end

"""Whether every value is finite, by a sum that uses vector instructions, unlike `all`."""
all_finite(y) = isfinite(sum(value -> 0 * value, y))

function fixed_step(f::RightHandSide, times, dt, scheme)
    t, y = f.ode.t0, copy(f.ode.y0)
    k1, k2, k3, k4, stage = (similar(y) for _ in 1:5)
    noise = isempty(f.ode.noisy) ? nothing : start_noise(f.ode)
    # AB2's slope and step from the last step.
    previous, last_step = similar(y), nothing
    states = Vector{Float64}[]
    for target in times
        # Shorten the last step before each output time to land on it exactly.
        while target - t > 1e-12 * max(1.0, abs(target))
            h = min(dt, target - t)
            slope!(k, y, t; noise=nothing) = f(k, y, nothing, t; noise, dt=h)
            slope!(k1, y, t; noise=isnothing(noise) ? nothing : draw!(noise, h))
            if scheme == "forwardEuler"
                @. y += h * k1
            elseif scheme == "adamsBashforth2"
                # Variable-step AB2. For the first step, the browser takes the missing slope at
                # t - h from the initial state.
                isnothing(last_step) && slope!(previous, y, t - h)
                r = h / (2 * something(last_step, h))
                @. y += h * ((1 + r) * k1 - r * previous)
                copyto!(previous, k1)
                last_step = h
            elseif scheme == "midpoint"
                @. stage = y + h / 2 * k1
                slope!(k2, stage, t + h / 2)
                @. y += h * k2
            else
                advance!(stage, y, h / 2, k1)
                slope!(k2, stage, t + h / 2)
                advance!(stage, y, h / 2, k2)
                slope!(k3, stage, t + h / 2)
                advance!(stage, y, h, k3)
                slope!(k4, stage, t + h)
                finish_step!(y, h, k1, k2, k3, k4)
            end
            t += h
            is_moving(f.ode.mask) && settle!(f.ode, t, y)
            if !all_finite(y)
                error("$scheme blew up at t = $t: dt = $dt may be too large to be stable")
            end
        end
        t = target # so that rounding doesn't build up over many steps
        push!(states, copy(y))
    end
    return states
end
