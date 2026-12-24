# Second-order finite differences along one axis of a grid, in place.
#
# Boundary conditions enter through ghosts, the values one step beyond each end of the axis:
#
# - periodic: the node one period away;
# - Neumann and Robin, du/dn = g: the mirror image, u_ghost = u_inner + 2 h g;
# - Dirichlet: quadratic extrapolation, so that the centred first derivative at the boundary is
#   the second-order one-sided difference;
# - ghost: the value given.
#
# Divergence terms use the conservative flux form, with half control volumes at non-periodic
# boundaries (the standard vertex-centred finite-volume scheme).

# The least work that is worth a thread of its own, in numbers to compute.
const WORK_PER_THREAD = 20_000

"""
Call `f` with ranges that make up `range`, on several threads if there is enough work.

`work` is how many numbers `f` computes for each member of `range`. A task that has `:one_thread` in
its local storage uses no others, as in a sweep, whose runs share the threads out already.
"""
function in_parts(f::F, range, work=1) where {F}
    count = min(Threads.nthreads(), length(range) * work ÷ WORK_PER_THREAD)
    if count <= 1 || haskey(task_local_storage(), :one_thread)
        return f(range)
    end
    Threads.@threads for k in 1:count
        f(range[((k-1)*length(range)÷count+1):(k*length(range)÷count)])
    end
    return nothing
end

"""
The nodes along one axis of a field, as linear indices.

A node's neighbours are `step` away. `inner` lists the ranges of nodes that have both, and
`lows` and `highs` the nodes at each end.
"""
struct Line
    h::Float64
    step::Int
    inner::Vector{UnitRange{Int}}
    lows::StepRange{Int,Int}
    highs::StepRange{Int,Int}
end

function Line(grid::Grid, d)
    shape = size(grid)
    step = prod(shape[1:(d-1)])
    block = step * shape[d]
    inner = [(b+step+1):(b+block-step) for b in 0:block:(prod(shape)-1)]
    return Line(grid_spacing(grid)[d], step, inner, side_nodes(grid, d)...)
end

"""
Set the ghosts beyond the ends of an axis.

`kind` holds the types of boundary condition, and `g` the normal derivatives for Neumann and
Robin ends, or the values for ghost ends. `repeated` says whether the last node of a periodic
axis repeats the first.
"""
function ghosts!(lo, hi, u, line::Line, kind, g, repeated)
    if kind[1] == "periodic"
        s = repeated ? line.step : 0
        copyto!(lo, view(u, line.highs .- s))
        copyto!(hi, view(u, line.lows .+ s))
        return nothing
    end
    ends = ((lo, line.lows, line.step), (hi, line.highs, -line.step))
    for (e, (ghost, nodes, s)) in enumerate(ends), k in eachindex(nodes)
        i = nodes[k]
        ghost[k] = if kind[e] == "dirichlet"
            3 * u[i] - 3 * u[i+s] + u[i+2s]
        elseif kind[e] == "ghost"
            value_at(g[e], k)
        else
            u[i+s] + 2 * line.h * value_at(g[e], k)
        end
    end
end

"""Set `out` to a combination `f(lo, u, hi)` of each node's value and its neighbours'."""
function combine!(f::F, out, u, line::Line, lo, hi) where {F}
    s = line.step
    combine_inner!(f, out, u, s, line.inner)
    for (k, (first, last)) in enumerate(zip(line.lows, line.highs))
        out[first] = f(lo[k], u[first], u[first+s])
        out[last] = f(u[last-s], u[last], hi[k])
    end
end

function combine_inner!(f::F, out, u, s, inner) where {F}
    for range in inner
        @inbounds @simd for i in range
            out[i] = f(u[i-s], u[i], u[i+s])
        end
    end
end

"""
The difference for a derivative, from the values `a`, `b` and `c` at three nodes in a row.

It is the first (`""`), backward (`"b"`), forward (`"f"`) or second (`"2"`) derivative.
"""
function difference(which, h)
    which == "" && return (a, b, c) -> (c - a) / 2h
    which == "b" && return (a, b, c) -> (b - a) / h
    which == "f" && return (a, b, c) -> (c - b) / h
    return (a, b, c) -> (c - 2b + a) / h^2
end

derivative!(out, u, line::Line, lo, hi, which) =
    combine!(difference(which, line.h), out, u, line, lo, hi)

"""
Add `d/dx (D du/dx)` along an axis to `total` at the nodes that aren't at its ends.

`D` is a number or a field. `inner` lists the ranges of nodes to cover. With a pair of numbers and
of lines, add both axes' at once.
"""
function add_inner_divergence!(total, u, D::Float64, line::Line, inner=line.inner)
    s, scale = line.step, D / line.h^2
    for range in inner
        @inbounds @simd for i in range
            total[i] += scale * (u[i+s] - 2 * u[i] + u[i-s])
        end
    end
end
function add_inner_divergence!(total, u, D, line::Line, inner=line.inner)
    s, scale = line.step, 0.5 / line.h^2
    for range in inner
        @inbounds @simd for i in range
            up, down = (D[i+s] + D[i]) * (u[i+s] - u[i]), (D[i] + D[i-s]) * (u[i] - u[i-s])
            total[i] += scale * (up - down)
        end
    end
end

function add_inner_divergence!(total, u, D::NTuple{2,Float64}, (along, across)::NTuple{2,Line})
    a, b, s = D[1] / along.h^2, D[2] / across.h^2, across.step
    columns = length(along.inner)
    for (column, range) in enumerate(along.inner)
        if 1 < column < columns
            @inbounds @simd for i in range
                total[i] += a * (u[i+1] + u[i-1]) + b * (u[i+s] + u[i-s]) - 2 * (a + b) * u[i]
            end
            for i in (first(range) - 1, last(range) + 1)
                total[i] += b * (u[i+s] - 2 * u[i] + u[i-s])
            end
        else
            @inbounds @simd for i in range
                total[i] += a * (u[i+1] - 2 * u[i] + u[i-1])
            end
        end
    end
end

"""Add `d/dx (D du/dx)` along an axis to `total` at the nodes at its ends."""
function add_end_divergence!(total, u, D, line::Line, lo, hi, periodic, repeated)
    s, h = line.step, line.h
    # The flux from node i to node j, which is one step up, times h.
    @inline flux(i, j) = 0.5 * (value_at(D, j) + value_at(D, i)) * (u[j] - u[i])
    for (k, (first, last)) in enumerate(zip(line.lows, line.highs))
        up, down = flux(first, first + s), flux(last - s, last)
        if periodic && repeated
            total[first] += (up - down) / h^2
            total[last] += (up - down) / h^2
        elseif periodic
            seam = flux(last, first)
            total[first] += (up - seam) / h^2
            total[last] += (seam - down) / h^2
        else
            total[first] += (2 * up - value_at(D, first) * (u[first+s] - lo[k])) / h^2
            total[last] += (value_at(D, last) * (hi[k] - u[last-s]) - 2 * down) / h^2
        end
    end
end
