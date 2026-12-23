# Spectral differentiation and transforms on the vertex-centred grid (docs/decisions/0013).
#
# A field with no-flux ends continues evenly beyond them, and one that is zero at its ends continues
# oddly, so each is part of a periodic field and has a Fourier series. Its symmetry along an axis,
# :periodic, :even or :odd, says which.

using FFTW: FFTW
using LinearAlgebra: mul!

const SYMMETRIES = Dict("periodic" => :periodic, "neumann" => :even, "dirichlet" => :odd)
const OPPOSITE = Dict(:periodic => :periodic, :even => :odd, :odd => :even)

"""What differentiates fields along an axis: one whole period of them, its modes, and FFTs."""
struct Series{N,F,B}
    axis::Int
    h::Float64
    whole::Array{Float64,N}
    modes::Array{ComplexF64,N}
    forward::F
    backward::B
end

function Series(shape, axis, h, is_periodic)
    count = (is_periodic ? 1 : 2) * (shape[axis] - 1)
    whole = zeros(Base.setindex(shape, count, axis))
    modes = zeros(ComplexF64, Base.setindex(shape, count ÷ 2 + 1, axis))
    forward, backward = FFTW.plan_rfft(whole, axis), FFTW.plan_brfft(modes, count, axis)
    return Series(axis, h, whole, modes, forward, backward)
end

"""Continue a field on all the nodes of an axis to one whole period."""
function continue!(whole, u, axis, symmetry)
    last_node = size(u, axis)
    for node in CartesianIndices(whole)
        k = node[axis]
        if k <= last_node
            whole[node] = u[node]
        else
            mirrored = u[Base.setindex(node, 2 * last_node - k, axis)]
            whole[node] = symmetry == :odd ? -mirrored : mirrored
        end
    end
    return whole
end

"""Set `out` to a field's first or second derivative, by differentiating its Fourier series."""
function differentiate!(out, u, s::Series, symmetry, order)
    (; axis, h, whole, modes) = s
    count = size(whole, axis)
    continue!(whole, u, axis, symmetry)
    mul!(modes, s.forward, whole)
    for node in CartesianIndices(modes)
        k = node[axis] - 1
        wave = 2 * pi * k / (count * h)
        # The sawtooth's slope is zero at every node.
        factor = order == 2 ? complex(-wave^2) : 2k == count ? 0.0im : im * wave
        modes[node] *= factor / count
    end
    mul!(whole, s.backward, modes)
    for node in CartesianIndices(out)
        out[node] = whole[Base.setindex(node, mod1(node[axis], count), axis)]
    end
    return out
end

"""Evaluate a line of values' Fourier series at the distances `x` from its start."""
function series_at(values::Vector{Float64}, symmetry, h, x)
    count = (symmetry == :periodic ? 1 : 2) * (length(values) - 1)
    modes = FFTW.rfft(continue!(zeros(count), values, 1, symmetry))
    return map(x) do distance
        sum(enumerate(modes)) do (j, mode)
            k = j - 1
            # Every mode but the mean and the sawtooth stands for its conjugate too.
            twice = 0 < 2k < count ? 2 : 1
            twice / count * real(mode * cis(2 * pi * k * distance / (count * h)))
        end
    end
end

"""What a problem in spectral space needs besides its grid."""
struct SpectralSpace
    symmetries::Matrix{Symbol} # [species, axis]
    series::Matrix{Series}
    slope::Array{Float64}
    flux::Array{Float64}
end

function SpectralSpace(grid::Grid, kinds)
    symmetries = map(kind -> SYMMETRIES[kind[1]], kinds)
    axes = 1:dimension(grid)
    # Species share them, as they are used one at a time.
    made = Dict(
        (d, p) => Series(size(grid), d, grid_spacing(grid)[d], p) for d in axes for
        p in unique(symmetries[:, d] .== :periodic)
    )
    series = [made[(d, symmetries[i, d] == :periodic)] for i in 1:size(kinds, 1), d in axes]
    return SpectralSpace(symmetries, series, zeros(size(grid)), zeros(size(grid)))
end

"""Refuse a problem whose boundaries have no Fourier series."""
function check_spectral(problem::Problem, read, grid_type)
    if grid_type != "vertex"
        throw(UnsupportedError("Spectral methods need the vertex-centred grid"))
    elseif is_masked(problem.spec)
        throw(UnsupportedError("Spectral methods can't solve on a masked domain"))
    end
    is_zero(value) = isempty(names_in(value)) && evaluate(value, Dict()) == 0
    for s in problem.species, sides in SIDES[1:problem.spec["domain"]["dimension"]]
        conditions = [s.boundary_conditions[side] for side in sides]
        kinds = unique(c["type"] for c in conditions)
        suits = length(kinds) == 1 && haskey(SYMMETRIES, only(kinds))
        if !suits || (only(kinds) != "periodic" && !all(c -> is_zero(read(c["value"])), conditions))
            throw(
                UnsupportedError(
                    "Spectral methods can't use $(s.name)'s $(join(sides, " and ")) conditions. " *
                    "Both must be periodic, both no-flux (Neumann with value 0), or both zero " *
                    "(Dirichlet with value 0)",
                ),
            )
        end
    end
end

"""Add the divergence `d/dx (D du/dx)` of species `j`, which is `u`, along axis `d` to `out`."""
function add_spectral_divergence!(out, u, D, space::SpectralSpace, line::Line, j, d)
    (; slope, flux) = space
    series, symmetry = space.series[j, d], space.symmetries[j, d]
    if D isa Float64
        differentiate!(slope, u, series, symmetry, 2)
        @. out += D * slope
        return nothing
    end
    differentiate!(slope, u, series, symmetry, 1)
    slope .*= D
    differentiate!(flux, slope, series, OPPOSITE[symmetry], 1)
    out .+= flux
    steps = size(u, d) - 1
    if symmetry == :even || (symmetry == :periodic && iseven(steps))
        damp_sawtooth!(out, u, D, line, steps)
    end
    return nothing
end

"""
Diffuse the sawtooth, the grid's finest mode, at the mean rate along each line.

First derivatives can't see it, so without this it would never decay.
"""
function damp_sawtooth!(out, u, D, line::Line, steps)
    for start in line.lows
        mean_D, amplitude = 0.0, 0.0
        for p in 0:steps
            i, weight = start + p * line.step, (p in (0, steps) ? 0.5 : 1.0) / steps
            mean_D += weight * D[i]
            amplitude += weight * (iseven(p) ? u[i] : -u[i])
        end
        change = (pi / line.h)^2 * mean_D * amplitude
        for p in 0:steps
            out[start+p*line.step] -= iseven(p) ? change : -change
        end
    end
end
