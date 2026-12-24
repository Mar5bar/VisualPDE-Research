# Grids of nodes on box domains.
#
# The vertex-centred grid has nodes at both ends of every side, so Dirichlet data sit exactly on
# boundary nodes. The web grid copies the browser's (docs/decisions/0007). On either, boundary
# conditions act on the outermost nodes.

const AXIS_NAMES = ("x", "y", "z")

"""
    Grid(axes)

The nodes of a grid: `axes` holds their coordinates along x, then y, equally spaced along each.
Fields on the grid are arrays indexed `[x, y]`.
"""
struct Grid
    axes::Vector{Vector{Float64}}
end

"""Build the grid whose step along each side is as close to `spacing` as divides it."""
function vertex_grid(bounds, spacing)
    check_spacing(spacing)
    return Grid(map(bounds) do (lo, hi)
        # Round halves up, as the other backends do.
        steps = max(2, floor(Int, (hi - lo) / spacing + 0.5))
        axis = [lo + k * ((hi - lo) / steps) for k in 0:steps]
        axis[end] = hi
        axis
    end)
end

"""
Build the browser's grid: nodes at the centres of `floor(L / spacing)` cells, exactly `spacing`
apart. An axis that is `periodic` has the duplicate node one period on.
"""
function web_grid(bounds, spacing, periodic)
    check_spacing(spacing)
    return Grid(
        map(bounds, periodic) do (lo, hi), p
            cells = floor(Int, (hi - lo) / spacing)
            if cells < 3
                throw(ArgumentError("A spacing of $spacing leaves [$lo, $hi] $cells cell(s)"))
            end
            [lo + (k + 0.5) * spacing for k in 0:(cells+p-1)]
        end,
    )
end

"""Build the `"vertex"` or `"web"` grid. `shared` marks the axes that are periodic."""
function build_grid(grid_type, bounds, spacing, shared)
    grid_type == "vertex" && return vertex_grid(bounds, spacing)
    grid_type == "web" && return web_grid(bounds, spacing, shared)
    throw(ArgumentError("The grid type must be \"vertex\" or \"web\", not \"$grid_type\""))
end

function check_spacing(spacing)
    spacing > 0 || throw(ArgumentError("The grid spacing must be positive, not $spacing"))
end

dimension(grid::Grid) = length(grid.axes)
Base.size(grid::Grid) = Tuple(length.(grid.axes))
Base.size(grid::Grid, d) = length(grid.axes[d])

# Over the whole axis, which rounds less than one step.
grid_spacing(grid::Grid) = [(a[end] - a[1]) / (length(a) - 1) for a in grid.axes]

"""A field holding the coordinate along axis `d`."""
coordinate(grid::Grid, d) = [grid.axes[d][node[d]] for node in CartesianIndices(size(grid))]

"""The nodes at the low and high ends of axis `d`, as linear indices, in the same order."""
function side_nodes(grid::Grid, d)
    nodes = LinearIndices(size(grid))
    return map((1, size(grid)[d])) do end_node
        side = vec(selectdim(nodes, d, end_node))
        length(side) == 1 ? (side[1]:1:side[1]) : (side[1]:(side[2]-side[1]):side[end])
    end
end

"""
Set `out` to a field's values at any points, interpolated linearly.

`points` holds the coordinates of the points along each axis, as numbers or arrays. `periods`
has the number of nodes in a period of each axis, or 0 to use the end nodes' values beyond the
ends.
"""
interpolate!(out, grid::Grid, field, points::Tuple, periods) =
    interpolate!(out, field, points, finders(grid, periods))

function finders(grid::Grid, periods)
    return ntuple(dimension(grid)) do d
        axis = grid.axes[d]
        Finder(axis[1], grid_spacing(grid)[d], length(axis), periods[d])
    end
end

"""Return the nodes, as linear indices, and weights that [`interpolate!`](@ref) adds up."""
function interpolation(grid::Grid, points::Tuple, periods)
    linear = LinearIndices(size(grid))
    found = map(finders(grid, periods), points) do f, p
        [find(f, value_at(p, k)) for k in eachindex(linear)]
    end
    corners = Iterators.product(ntuple(_ -> (1, 2), length(points))...)
    terms = map(vec(collect(corners))) do corner
        nodes = [linear[getindex.(sides, corner)...] for sides in zip(found...)]
        weight(side, which) = which == 1 ? 1 - side[3] : side[3]
        (nodes, [prod(weight.(sides, corner)) for sides in zip(found...)])
    end
    # Points that are all nodes need only one corner.
    return filter(((_, weights),) -> any(!=(0), weights), terms)
end

function interpolate!(out, field, points::Tuple, finders::Tuple)
    for k in eachindex(out)
        out[k] = weigh(field, map((f, p) -> find(f, value_at(p, k)), finders, points)...)
    end
    return out
end

struct Finder
    first::Float64
    h::Float64
    nodes::Int
    period::Int
end

"""Return the nodes either side of a coordinate, and the weight of the second."""
function find(f::Finder, coordinate)
    position = (coordinate - f.first) / f.h
    # An undefined point has an undefined value: its weight is NaN, and its nodes any.
    isfinite(position) || return (1, 1, NaN)
    # A point meant to be a node should give that node's value exactly.
    nearest = round(position)
    abs(position - nearest) < 1e-6 && (position = nearest)
    if f.period == 0
        position = clamp(position, 0.0, f.nodes - 1.0)
        low = floor(Int, position)
        return (low + 1, min(low + 2, f.nodes), position - low)
    end
    position = mod(position, f.period)
    low = floor(Int, position)
    return (mod1(low + 1, f.period), mod1(low + 2, f.period), position - low)
end

weigh(field, (i, j, w)) = (1 - w) * field[i] + w * field[j]
weigh(field, (i, j, w), (k, l, v)) =
    (1 - v) * ((1 - w) * field[i, k] + w * field[j, k]) +
    v * ((1 - w) * field[i, l] + w * field[j, l])

"""The volume of each node's cell, which is half as wide at the ends of a `halved` axis."""
function cell_volumes(grid::Grid, halved)
    volumes = ones(size(grid))
    for (d, h) in enumerate(grid_spacing(grid))
        volumes .*= h
        for side in side_nodes(grid, d)
            halved[d] && (volumes[side] ./= 2)
        end
    end
    return volumes
end
