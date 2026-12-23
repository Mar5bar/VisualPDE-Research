# Domains that are part of a box: a mask selects nodes (docs/decisions/0010 and 0011).
#
# A node is inside where the indicator is positive, and the domain's boundary is the resulting
# staircase. Nodes outside take the boundary value of a Dirichlet condition. For Neumann and Robin
# conditions they are ghosts, the mirror image of the node inside.

"""
A masked domain.

`inside` marks its nodes, and `outside` those whose low and high neighbours along each axis
aren't in it. `moving` says whether they change in time.
"""
struct Mask
    indicator::Union{Float64,Compiled}
    moving::Bool
    inside::Array{Bool}
    outside::Vector{NTuple{2,Array{Bool}}}
    # The browser leaves the outermost nodes out of a masked domain.
    without_ends::Bool
    scratch::Array{Float64}
end

function Mask(indicator, moving, without_ends, shape)
    outside = [(zeros(Bool, shape), zeros(Bool, shape)) for _ in shape]
    return Mask(indicator, moving, zeros(Bool, shape), outside, without_ends, zeros(shape))
end

is_moving(mask::Mask) = mask.moving
is_moving(::Nothing) = false

"""Find the nodes inside, from the current value of every name."""
function update!(mask::Mask, values, lines)
    inside = mask.inside
    inside .= evaluate!(mask.scratch, mask.indicator, values, eachindex(inside)) .> 0
    for line in lines
        if mask.without_ends
            inside[line.lows] .= false
            inside[line.highs] .= false
        end
    end
    for (line, (low, high)) in zip(lines, mask.outside)
        shifted!(low, high, inside, line)
        low .= .!low
        high .= .!high
        low[line.lows] .= true
        high[line.highs] .= true
    end
end

"""Set `lo` and `hi` to the values one node down and up an axis, repeating the end nodes."""
function shifted!(lo, hi, u, line::Line)
    s = line.step
    for range in line.inner
        @inbounds @simd for i in range
            lo[i], hi[i] = u[i-s], u[i+s]
        end
    end
    for (first, last) in zip(line.lows, line.highs)
        lo[first], hi[first] = u[first], u[first+s]
        lo[last], hi[last] = u[last-s], u[last]
    end
end

"""
Set `lo` and `hi` to every node's neighbours along an axis, on a masked domain.

`outside` marks those that are ghosts, and `g` holds the normal derivatives there. With
`dirichlet`, the values outside are already in `u`, and only the ends of the box are extrapolated.
A node with both neighbours outside has nothing to mirror, so its ghosts are extrapolated from it.
"""
function masked_neighbours!(lo, hi, u, line::Line, outside, g, dirichlet)
    s, h = line.step, line.h
    shifted!(lo, hi, u, line)
    if dirichlet
        for (i, j) in zip(line.lows, line.highs)
            lo[i] = 3 * u[i] - 3 * u[i+s] + u[i+2s]
            hi[j] = 3 * u[j] - 3 * u[j-s] + u[j-2s]
        end
        return nothing
    end
    lows, highs = outside
    @inbounds for i in eachindex(u, lo, hi, lows, highs)
        low, high = lows[i], highs[i]
        low || high || continue
        down, up = lo[i], hi[i]
        both = low && high
        low && (lo[i] = both ? u[i] + h * value_at(g[1], i) : up + 2h * value_at(g[1], i))
        high && (hi[i] = both ? u[i] + h * value_at(g[2], i) : down + 2h * value_at(g[2], i))
    end
end

"""
Add `d/dx (D du/dx)` along an axis to `total`, on a masked domain.

`mirrored` says whether the values outside are Neumann or Robin ghosts, which put the boundary on
the node itself, rather than Dirichlet values. `D` isn't read outside, where the species it depends
on may have no meaning.
"""
function add_masked_divergence!(total, u, D, line::Line, lo, hi, outside, mirrored)
    s, h = line.step, line.h
    lows, highs = outside
    @inbounds for i in eachindex(total, u, lo, hi, lows, highs)
        low, high = lows[i], highs[i]
        c = value_at(D, i)
        if !(low || high)
            up, down = c + value_at(D, i + s), c + value_at(D, i - s)
            total[i] += (up * (hi[i] - u[i]) - down * (u[i] - lo[i])) * (0.5 / h^2)
            continue
        end
        slope_lo, slope_hi, width = (u[i] - lo[i]) / h, (hi[i] - u[i]) / h, h
        if mirrored && low != high
            centred = (hi[i] - lo[i]) / 2h
            low ? (slope_lo = centred) : (slope_hi = centred)
            width = h / 2
        end
        flux_lo = (low ? c : 0.5 * (c + value_at(D, i - s))) * slope_lo
        flux_hi = (high ? c : 0.5 * (c + value_at(D, i + s))) * slope_hi
        total[i] += (flux_hi - flux_lo) / width
    end
end
