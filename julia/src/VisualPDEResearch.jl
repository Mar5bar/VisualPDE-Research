"""
Research-grade numerics for problems built in VisualPDE.

    spec = load_spec("problem.json")
    prob = Problem(spec)                   # maths only, no numerics
    ode = discretise(prob; spacing=0.5)    # method-of-lines semi-discretisation
    sol = solve(ode; method="BDF", t_end=100)
"""
module VisualPDEResearch

using Printf: @sprintf

using RuntimeGeneratedFunctions: RuntimeGeneratedFunctions, @RuntimeGeneratedFunction
using SciMLBase: SciMLBase, ODEProblem, solve

export Grid, Problem, SemiDiscrete, Solution, SpecError, UnsupportedError
export Convergence, ODEProblem, Sweep, compare_solutions, convergence_test, discretise, fields
export grid_samples, load_spec, measure, quantity, read_quantities, read_result, read_sweep
export run_sweep, solve, write_sweep

RuntimeGeneratedFunctions.init(@__MODULE__)

include("spec.jl")
include("web.jl")
include("expressions.jl")
include("problem.jl")
include("grid.jl")
include("operators.jl")
include("masks.jl")
include("random.jl")
include("images.jl")
include("computed.jl")
include("derivatives.jl")
include("spectral.jl")
include("kernel.jl")
include("discretisation.jl")
include("quantities.jl")
include("integration.jl")
include("exponential.jl")
include("symplectic.jl")
include("convergence.jl")
include("run_directory.jl")
include("sweeps.jl")
include("precompile.jl")

end
