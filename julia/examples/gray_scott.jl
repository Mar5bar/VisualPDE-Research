# Solve the Gray–Scott model on three grids, to see whether they are fine enough.
#
#     julia --project=julia julia/examples/gray_scott.jl

using VisualPDEResearch

problem = Problem(load_spec(joinpath(@__DIR__, "gray-scott-2d.json")))
result = convergence_test(problem; spacings=[1, 0.5, 0.25], t_end=50)

for (k, difference) in enumerate(result.differences["v"])
    coarse, fine = result.spacings[k:(k+1)]
    println("Largest change in v from spacing $coarse to $fine: ", round(difference; sigdigits=2))
end
println("Observed order of convergence: ", round(only(result.orders["v"]); digits=1))

# With Plots.jl installed, this draws the finest solution. Fields are indexed [x, y, time].
#
#     using Plots
#     finest = result.solutions[end]
#     x, y = finest.grid.axes
#     heatmap(x, y, finest.fields["v"][:, :, end]'; aspect_ratio=1, xlabel="x", ylabel="y")
