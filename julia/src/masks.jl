# Domains that are part of a box: a mask selects nodes (docs/decisions/0010 and 0011).
#
# A node is inside where the indicator is positive, and the domain's boundary is the resulting
# staircase. Nodes outside take the boundary value of a Dirichlet condition. For Neumann and Robin
# conditions they are ghosts, the mirror image of the node inside.

"""
The nodes of a masked domain, sorted by whether both neighbours along one axis are in it.

`inner` lists the ranges of nodes for which they are, and `nodes` the rest. `low` and `high` say
which neighbours of each of those are outside.
"""
struct Edges
    inner::Vector{UnitRange{Int}}
    nodes::Vector{Int}
    low::Vector{Bool}
    high::Vector{Bool}
end

"""
A masked domain.

`inside` marks its nodes, and `edges` has those at its edges along each axis. `moving` says whether
they change in time.
"""
struct Mask
    indicator::Union{Float64,Compiled}
    moving::Bool
    inside::Array{Bool}
    edges::Vector{Edges}
    # The browser leaves the outermost nodes out of a masked domain.
    without_ends::Bool
    scratch::Array{Float64}
end

function Mask(indicator, moving, without_ends, shape)
    edges = [Edges([], [], [], []) for _ in shape]
    return Mask(indicator, moving, zeros(Bool, shape), edges, without_ends, zeros(shape))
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
    for (line, edges) in zip(lines, mask.edges)
        find_edges!(edges, inside, line)
    end
end

function find_edges!(edges::Edges, inside, line::Line)
    (; inner, nodes, low, high) = edges
    foreach(empty!, (inner, nodes, low, high))
    s = line.step
    start = 0 # of the range of inner nodes that the last node was in, if it was in one
    for i in eachindex(inside)
        is_low = is_high = false
        if inside[i]
            is_low = i in line.lows || !inside[i-s]
            is_high = i in line.highs || !inside[i+s]
            if !(is_low || is_high)
                start == 0 && (start = i)
                continue
            end
            push!(nodes, i)
            push!(low, is_low)
            push!(high, is_high)
        end
        start == 0 || push!(inner, start:(i-1))
        start = 0
    end
    start == 0 || push!(inner, start:length(inside))
    return edges
end

"""
Set `lo` and `hi` to the neighbours along an axis of each of the nodes at a mask's `edges`.

Those outside are ghosts, for which `g` holds the normal derivatives at every node of the box. With
`dirichlet`, the values outside are already in `u`, and only the ends of the box are extrapolated.
A node with both neighbours outside has nothing to mirror, so its ghosts are extrapolated from it.
"""
function masked_neighbours!(lo, hi, u, line::Line, edges::Edges, g, dirichlet)
    s, h = line.step, line.h
    for (k, i) in enumerate(edges.nodes)
        if dirichlet
            lo[k] = i in line.lows ? 3 * u[i] - 3 * u[i+s] + u[i+2s] : u[i-s]
            hi[k] = i in line.highs ? 3 * u[i] - 3 * u[i-s] + u[i-2s] : u[i+s]
            continue
        end
        low, high = edges.low[k], edges.high[k]
        ghost(other, slope) = low && high ? u[i] + h * slope : u[other] + 2h * slope
        lo[k] = low ? ghost(i + s, value_at(g[1], i)) : u[i-s]
        hi[k] = high ? ghost(i - s, value_at(g[2], i)) : u[i+s]
    end
end

"""Set `out` to a derivative at the nodes inside a mask, given the neighbours of its edges."""
function masked_derivative!(out, u, line::Line, lo, hi, edges::Edges, which)
    f = difference(which, line.h)
    combine_inner!(f, out, u, line.step, edges.inner)
    for (k, i) in enumerate(edges.nodes)
        out[i] = f(lo[k], u[i], hi[k])
    end
end

"""
Add `d/dx (D du/dx)` along an axis to `total` at the nodes inside a mask.

`lo` and `hi` are the neighbours of its `edges`. `mirrored` says whether the values outside are
Neumann or Robin ghosts, which put the boundary on the node itself, rather than Dirichlet values.
`D` isn't read outside, where the species it depends on may have no meaning.
"""
function add_masked_divergence!(total, u, D, line::Line, lo, hi, edges::Edges, mirrored)
    s, h = line.step, line.h
    add_inner_divergence!(total, u, D, line, edges.inner)
    for (k, i) in enumerate(edges.nodes)
        low, high, c = edges.low[k], edges.high[k], value_at(D, i)
        slope_lo, slope_hi, width = (u[i] - lo[k]) / h, (hi[k] - u[i]) / h, h
        if mirrored && low != high
            centred = (hi[k] - lo[k]) / 2h
            low ? (slope_lo = centred) : (slope_hi = centred)
            width = h / 2
        end
        flux_lo = (low ? c : 0.5 * (c + value_at(D, i - s))) * slope_lo
        flux_hi = (high ? c : 0.5 * (c + value_at(D, i + s))) * slope_hi
        total[i] += (flux_hi - flux_lo) / width
    end
end
