# The exponential integrator ETDRK4, which treats constant diffusion exactly (docs/decisions/0013).

using LinearAlgebra: cond, eigen

# FFTW's transforms from nodes to modes and back, and the number of points that each one counts in
# a period of n unknowns. Where only some axes are periodic, the modes along those are cosines and
# then sines, all real.
const TO_MODES = Dict(:periodic => FFTW.R2HC, :even => FFTW.REDFT00, :odd => FFTW.RODFT00)
const FROM_MODES = Dict(:periodic => FFTW.HC2R, :even => FFTW.REDFT00, :odd => FFTW.RODFT00)
const PERIOD = Dict(:periodic => identity, :even => n -> 2 * (n - 1), :odd => n -> 2 * (n + 1))

"""
Turns one species' unknowns into the amplitudes of the modes of the Laplacian, and back.

If every axis is periodic, the modes are complex, and half of them, as the rest are conjugates.
"""
struct Transform{T,N,F,B}
    nodes::Array{Float64,N}
    modes::Array{T,N}
    forward::F
    backward::B
    period::Float64
end

function Transform(shape, symmetries)
    nodes = zeros(shape)
    period = Float64(prod(PERIOD[s](n) for (s, n) in zip(symmetries, shape)))
    if all(==(:periodic), symmetries)
        forward = FFTW.plan_rfft(nodes)
        modes = forward * nodes
        return Transform(nodes, modes, forward, FFTW.plan_brfft(modes, shape[1]), period)
    end
    modes = zeros(shape)
    forward = FFTW.plan_r2r(nodes, map(s -> TO_MODES[s], symmetries))
    backward = FFTW.plan_r2r(modes, map(s -> FROM_MODES[s], symmetries))
    return Transform(nodes, modes, forward, backward, period)
end

function to_modes!(amplitudes, transform::Transform, nodes)
    copyto!(transform.nodes, nodes)
    mul!(transform.modes, transform.forward, transform.nodes)
    return unpack!(amplitudes, transform.modes, 1 / transform.period)
end

function from_modes!(nodes, transform::Transform, amplitudes)
    pack!(transform.modes, amplitudes)
    mul!(transform.nodes, transform.backward, transform.modes)
    # Rounding can turn a zero into a tiny negative number, whose root is undefined.
    negligible = 1e-14 * maximum(abs, transform.nodes)
    @inbounds @simd for i in eachindex(nodes, vec(transform.nodes))
        value = transform.nodes[i]
        nodes[i] = ifelse(abs(value) < negligible, 0.0, value)
    end
    return nodes
end

"""Set `amplitudes` to the real numbers in `modes`, times `scale`."""
unpack!(amplitudes, modes::Array{Float64}, scale) = amplitudes .= vec(modes) .* scale
function unpack!(amplitudes, modes::Array{ComplexF64}, scale)
    checkbounds(amplitudes, 2 * length(modes))
    @inbounds @simd for k in eachindex(modes)
        amplitudes[2k-1], amplitudes[2k] = scale * real(modes[k]), scale * imag(modes[k])
    end
    return amplitudes
end

"""Undo [`unpack!`](@ref), but for the scale. Mixing complex eigenvectors leaves rounding."""
pack!(modes::Array{Float64}, amplitudes) = vec(modes) .= real.(amplitudes)
function pack!(modes::Array{ComplexF64}, amplitudes)
    checkbounds(amplitudes, 2 * length(modes))
    @inbounds @simd for k in eachindex(modes)
        modes[k] = complex(real(amplitudes[2k-1]), real(amplitudes[2k]))
    end
end

"""The wavenumber of each of the modes along an axis with `count` unknowns."""
function wavenumbers(count, symmetry, h)
    symmetry == :periodic && return [2 * pi * min(k, count - k) / (count * h) for k in 0:(count-1)]
    symmetry == :even && return [pi * k / ((count - 1) * h) for k in 0:(count-1)]
    return [pi * k / ((count + 1) * h) for k in 1:count]
end

"""
The constant diffusion of a semi-discretised problem, diagonalised in the modes of the Laplacian and
then of the species that cross-diffuse.

`rates` holds the growth rate of each mode, which is negative for one that decays. They are complex
if the diffusion matrix's eigenvalues are.
"""
struct LinearPart{T}
    rates::Vector{T}
    # The rates without repeats, and the place in them of each mode's.
    distinct::Vector{T}
    places::Vector{Int}
    blocks::Vector{UnitRange{Int}} # each dynamic species' part of the unknowns
    parts::Vector{UnitRange{Int}} # and of the modes
    # A species that doesn't diffuse isn't transformed, which would round its values.
    transforms::Vector{Union{Transform,Nothing}}
    coupled::Vector{UnitRange{Int}} # the parts of the species that cross-diffuse
    mixing::Matrix{T}
    unmixing::Matrix{T}
    scratch::Vector{T}
end

function linear_part(ode::SemiDiscrete)
    (; dynamic, grid, names) = ode
    refuse(reason) = throw(UnsupportedError(reason))
    isnothing(ode.mask) || refuse("ETDRK4 can't solve on a masked domain")
    for (i, u) in enumerate(names)
        kinds = [b.kind for b in ode.boundaries[i, :]]
        if any(kind -> !allequal(kind) || !haskey(SYMMETRIES, kind[1]), kinds)
            refuse(
                "ETDRK4 needs the same type of condition at both ends of each axis: periodic, " *
                "neumann or dirichlet, unlike those of $u",
            )
        elseif i in ode.algebraic && any(!=(0.0), ode.equations[i].diffusion)
            refuse("ETDRK4 can't treat the diffusion in the algebraic species $u exactly")
        end
    end
    axes, count = 1:dimension(grid), length(dynamic)
    constant(c, what) = c isa Float64 ? c : refuse("ETDRK4 needs constant diffusion, unlike $what")
    matrices = zeros(count, count, length(axes))
    for (m, i) in enumerate(dynamic)
        equation = ode.equations[i]
        for (n, j) in enumerate(dynamic), d in axes
            matrices[m, n, d] = constant(equation.diffusion[j, d], "that of $(names[i])")
        end
        if any(!=(0), matrices[m, :, :])
            matrices[m, :, :] ./= constant(equation.timescale, "the timescale of $(names[i])")
        end
    end
    symmetries = [Tuple(SYMMETRIES[ode.boundaries[i, d].kind[1]] for d in axes) for i in dynamic]
    is_cross(m, n) = m != n && any(!=(0), matrices[m, n, :])
    coupled = [m for m in 1:count if any(n -> is_cross(m, n) || is_cross(n, m), 1:count)]
    if !isempty(coupled) && !(
        all(d -> matrices[coupled, coupled, d] == matrices[coupled, coupled, 1], axes) &&
        allequal(symmetries[coupled])
    )
        refuse(
            "With cross-diffusion, ETDRK4 needs isotropic diffusion, and the same types of " *
            "boundary condition for the species it couples",
        )
    end
    values, mixing = eigen(matrices[coupled, coupled, 1])
    if !isempty(coupled) && cond(mixing) > 1e6
        refuse("ETDRK4 needs a diffusion matrix that is diagonalisable")
    end
    diffusivities = eltype(values)[matrices[m, m, d] for m in 1:count, d in axes]
    diffusivities[coupled, :] .= values

    transforms, rates = Union{Transform,Nothing}[], eltype(values)[]
    parts = UnitRange{Int}[]
    for (m, i) in enumerate(dynamic)
        shape = Tuple(
            size(grid, d) - Dict(:periodic => ode.repeated[d], :even => 0, :odd => 2)[s] for
            (d, s) in enumerate(symmetries[m])
        )
        rate = zeros(eltype(values), shape)
        for d in axes
            h = grid_spacing(grid)[d]
            k = wavenumbers(shape[d], symmetries[m][d], h)
            # The modes are those of the finite differences too.
            ode.space == "spectral" || (k = @. 2 / h * sin(k * h / 2))
            along = reshape(k .^ 2, ntuple(a -> a == d ? length(k) : 1, length(shape)))
            rate .-= diffusivities[m, d] .* along
        end
        moves = m in coupled || any(!=(0), diffusivities[m, :])
        push!(transforms, moves ? Transform(shape, symmetries[m]) : nothing)
        start = length(rates) + 1
        append!(rates, mode_rates(transforms[end], rate))
        push!(parts, start:length(rates))
    end
    distinct = unique(rates)
    place = Dict(z => k for (k, z) in enumerate(distinct))
    return LinearPart(
        rates,
        distinct,
        [place[z] for z in rates],
        ode.blocks[dynamic],
        parts,
        transforms,
        parts[coupled],
        mixing,
        inv(mixing),
        similar(rates),
    )
end

"""Return the rate of each amplitude, given those of the modes along each axis."""
mode_rates(transform, rate) = vec(rate)
mode_rates(transform::Transform{ComplexF64}, rate) =
    repeat(vec(selectdim(rate, 1, 1:size(transform.modes, 1))); inner=2)

"""Set `v` to the amplitudes of the modes in the unknowns `y`."""
function to_modes!(v, linear::LinearPart, y)
    for (block, part, transform) in zip(linear.blocks, linear.parts, linear.transforms)
        if isnothing(transform)
            copyto!(view(v, part), view(y, block))
        else
            to_modes!(view(v, part), transform, view(y, block))
        end
    end
    return mix!(v, linear.unmixing, linear.coupled)
end

"""Set the unknowns `y` from the amplitudes `v` of the modes."""
function from_modes!(y, linear::LinearPart, v)
    (; coupled, scratch) = linear
    mixed = isempty(coupled) ? v : mix!(copyto!(scratch, v), linear.mixing, coupled)
    for (block, part, transform) in zip(linear.blocks, linear.parts, linear.transforms)
        if isnothing(transform)
            view(y, block) .= real.(view(mixed, part))
        else
            from_modes!(view(y, block), transform, view(mixed, part))
        end
    end
    return y
end

"""Multiply the coupled species' values at each mode, in `v`, by a matrix."""
function mix!(v, matrix, coupled)
    isempty(coupled) && return v
    parts, mixed = zeros(eltype(v), length(coupled)), zeros(eltype(v), length(coupled))
    for k in eachindex(coupled[1])
        for (n, block) in enumerate(coupled)
            parts[n] = v[block[k]]
        end
        mul!(mixed, matrix, parts)
        for (n, block) in enumerate(coupled)
            v[block[k]] = mixed[n]
        end
    end
    return v
end

"""What a step of ETDRK4 needs: the problem, its coefficients by step length, and scratch arrays."""
struct Exponential{T}
    f::RightHandSide
    linear::LinearPart{T}
    coefficients::Dict{Float64,NTuple{6,Vector{T}}}
    y::Vector{Float64}
    dydt::Vector{Float64}
    a::Vector{T}
    b::Vector{T}
    n2::Vector{T}
    n3::Vector{T}
    n4::Vector{T}
end

function Exponential(f::RightHandSide, linear::LinearPart{T}) where {T}
    y0 = f.ode.y0
    stages = (similar(linear.rates) for _ in 1:5)
    return Exponential(
        f,
        linear,
        Dict{Float64,NTuple{6,Vector{T}}}(),
        similar(y0),
        similar(y0),
        stages...,
    )
end

"""Set `n` to everything but the linear part of the modes' rates of change."""
function rest!(n, s::Exponential, t, v)
    from_modes!(s.y, s.linear, v)
    s.f(s.dydt, s.y, nothing, t)
    to_modes!(n, s.linear, s.dydt)
    n .-= s.linear.rates .* v
    return n
end

"""Set `out` to the modes a step of length `h` after `v`, where the rest of the rates are `n1`."""
function step!(out, s::Exponential, t, v, h, n1)
    (; a, b, n2, n3, n4) = s
    # Outputs that are equally spaced but for rounding share their coefficients.
    rounded = round(h; sigdigits=12)
    # Each set is as large as the solution. The step and its half are in use, and perhaps their
    # doubles soon.
    length(s.coefficients) > 4 && !haskey(s.coefficients, rounded) && empty!(s.coefficients)
    e, e2, q, f1, f2, f3 = get!(s.coefficients, rounded) do
        (; distinct, places) = s.linear
        map(c -> c[places], etdrk4_coefficients(rounded .* distinct))
    end
    @. a = e2 * v + h * q * n1
    rest!(n2, s, t + h / 2, a)
    @. b = e2 * v + h * q * n2
    rest!(n3, s, t + h / 2, b)
    @. b = e2 * a + h * q * (2 * n3 - n1)
    rest!(n4, s, t + h, b)
    @. out = e * v + h * (f1 * n1 + 2 * f2 * (n2 + n3) + f3 * n4)
    return out
end

"""
Return ETDRK4's coefficients for each `z`, the step length times a mode's rate.

The formulae lose their accuracy to rounding near zero, so they are averaged over a circle around
`z` instead (Kassam and Trefethen, 2005).
"""
function etdrk4_coefficients(z::Vector{T}) where {T}
    points = 32
    q, f1, f2, f3 = (zeros(ComplexF64, length(z)) for _ in 1:4)
    # The other half of the circle around a real number gives the conjugates.
    used = T <: Real ? points ÷ 2 : points
    for k in 1:used
        r = cis(2 * pi * (k - 0.5) / points)
        for (i, centre) in enumerate(z)
            w = centre + r
            root = exp(w / 2)
            e = root^2
            q[i] += (root - 1) / w
            f1[i] += (-4 - w + e * (4 - 3 * w + w^2)) / w^3
            f2[i] += (2 + w + e * (w - 2)) / w^3
            f3[i] += (-4 - 3 * w - w^2 + e * (4 - w)) / w^3
        end
    end
    mean(c) = T <: Real ? real.(c) ./ used : c ./ used
    return exp.(z), exp.(z ./ 2), mean(q), mean(f1), mean(f2), mean(f3)
end

"""The root mean square of `change ./ scale`. With no scale, a value of zero counts as zero."""
relative_size(change, scale) =
    sqrt(sum(((c, s),) -> c == 0 ? 0.0 : (c / s)^2, zip(change, scale)) / length(change))

"""
Integrate with ETDRK4, which estimates its error by comparing one step with two half steps.

Each interval between outputs is a power of two steps, so that they land on the outputs and rarely
need new coefficients.
"""
function exponential(f::RightHandSide, times, rtol, atol)
    s = Exponential(f, linear_part(f.ode))
    t, y = f.ode.t0, copy(f.ode.y0)
    proposed, coarse, scale = similar(y), similar(y), @. atol + rtol * abs(y)
    v, whole, half, n1, n2 = (similar(s.linear.rates) for _ in 1:5)
    to_modes!(v, s.linear, y)
    f(s.dydt, y, nothing, t)
    slope = relative_size(s.dydt, scale)
    # The usual first step: one that changes the solution by a hundredth.
    span = times[end] - t
    h = slope > 0 ? max(0.01 * relative_size(y, scale) / slope, 1e-6 * span) : span
    states = Vector{Float64}[]
    for target in times
        start, gap = t, target - t
        if gap <= 1e-12 * max(1.0, abs(target))
            push!(states, copy(y))
            continue
        end
        level = max(0, ceil(Int, log2(gap / h)))
        done = 0 # steps of length gap / 2^level taken since the last output
        while done < 2^level
            h = gap / 2^level
            t = start + done * h
            rest!(n1, s, t, v)
            step!(whole, s, t, v, h, n1)
            step!(half, s, t, v, h / 2, n1)
            step!(half, s, t + h / 2, half, h / 2, rest!(n2, s, t + h / 2, half))
            from_modes!(proposed, s.linear, half)
            from_modes!(coarse, s.linear, whole)
            @. scale = atol + rtol * max(abs(y), abs(proposed))
            @. coarse = proposed - coarse
            error_size = relative_size(coarse, scale) / 15
            if !(error_size <= 1) # or it isn't finite
                level += 1
                done *= 2
                if gap / 2.0^level < 1e-14 * max(abs(t), gap)
                    error("ETDRK4 failed at t = $t: its steps became too small")
                end
                continue
            end
            copyto!(v, half)
            copyto!(y, proposed)
            done += 1
            # Twice the step makes about 32 times the error.
            if error_size < 1 / 64 && (level == 0 || iseven(done))
                h *= 2
                if level > 0
                    level -= 1
                    done ÷= 2
                end
            end
        end
        t = target
        push!(states, copy(y))
    end
    return states
end
