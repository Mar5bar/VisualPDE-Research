# Random fields that are the same in every backend (docs/decisions/0011).

using SpecialFunctions: erfcinv

"""
The Mersenne Twister, MT19937, as NumPy's `RandomState(seed)` and MATLAB's `RandStream` run it.

Julia's own `MersenneTwister` gives different numbers for the same seed.
"""
mutable struct Twister
    const state::Vector{UInt32}
    next::Int
end

function Twister(seed::Integer)
    state = Vector{UInt32}(undef, 624)
    state[1] = UInt32(seed)
    for i in 1:623
        state[i+1] = 0x6c078965 * (state[i] ⊻ (state[i] >> 30)) + UInt32(i)
    end
    return Twister(state, 625)
end

function next!(g::Twister)
    if g.next > 624
        s = g.state
        for i in 1:624
            y = (s[i] & 0x80000000) | (s[mod1(i + 1, 624)] & 0x7fffffff)
            s[i] = s[mod1(i + 397, 624)] ⊻ (y >> 1) ⊻ (isodd(y) ? 0x9908b0df : 0x00000000)
        end
        g.next = 1
    end
    y = g.state[g.next]
    g.next += 1
    y ⊻= y >> 11
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    return y ⊻ (y >> 18)
end

"""Fill `out` with numbers spread uniformly over [0, 1), with 53 random bits each."""
function uniform!(out, g::Twister)
    for i in eachindex(out)
        high, low = next!(g) >> 5, next!(g) >> 6
        out[i] = (high * 67108864.0 + low) / 9007199254740992.0
    end
    return out
end

"""The number below which a normal variable falls with probability `p`."""
normal(p) = -sqrt(2) * erfcinv(2p)

const RANDOM_NAME = r"^(RANDN?)(?:_([1-4]))?$"

seed(spec) = get(get(spec, "random", Dict()), "seed", 1)

"""
Return `RAND` or `RANDN` at the nodes of `grid`.

The random values belong to `source`, the grid of the spec's own spacing, and are interpolated
onto any other, so that refining the grid keeps the same initial condition. `shared` says on
which axes the last node repeats the first.
"""
function random_field(name, seed, source::Grid, grid::Grid, shared)
    kind, number = match(RANDOM_NAME, name)
    values = zeros(size(source))
    generator = Twister(seed)
    for _ in 1:parse(Int, something(number, "1"))
        uniform!(values, generator)
    end
    kind == "RANDN" && (values .= normal.(values))
    for d in findall(shared)
        first_nodes, last_nodes = side_nodes(source, d)
        values[last_nodes] = values[first_nodes]
    end
    points = Tuple(coordinate(grid, d) for d in 1:dimension(grid))
    return interpolate!(zeros(size(grid)), source, values, points, zeros(Int, dimension(grid)))
end

# WhiteNoise, and which of the fields drawn at each step it is.
const NOISE = Dict(:WhiteNoise => 1, (Symbol(:WhiteNoise_, k) => k for k in 1:4)...)

"""The white noise of a problem: `draw!(noise, dt)` gives its fields for a step of length `dt`."""
struct Noise
    generator::Twister
    names::Vector{Symbol}
    volumes::Array{Float64}
    drawn::Vector{Array{Float64}}
end

function draw!(noise::Noise, dt)
    for field in noise.drawn
        uniform!(field, noise.generator)
        field .= normal.(field) ./ sqrt.(dt .* noise.volumes)
    end
    return Dict(name => noise.drawn[NOISE[name]] for name in noise.names)
end
