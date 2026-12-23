using OrdinaryDiffEqBDF: OrdinaryDiffEqBDF
using Test
using PNGFiles: PNGFiles
using VisualPDEResearch
using VisualPDEResearch: gather!, jacobian_sparsity, rhs!, set_rate!, set_state!

include("models.jl")

@testset "VisualPDEResearch" begin
    include("test_expressions.jl")
    include("test_spec.jl")
    include("test_solve.jl")
    include("test_domains.jl")
    include("test_extensions.jl")
    include("test_derivatives.jl")
    include("test_convergence.jl")
    include("test_spectral.jl")
    include("test_symplectic.jl")
    include("test_run_directory.jl")
    include("test_sweeps.jl")
end
