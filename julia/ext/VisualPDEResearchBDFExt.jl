# The method BDF, whose packages are slow to load (docs/decisions/0017).
module VisualPDEResearchBDFExt

using ADTypes: AutoFiniteDiff
using OrdinaryDiffEqBDF: FBDF
using PrecompileTools: @compile_workload
using VisualPDEResearch: VisualPDEResearch

VisualPDEResearch.bdf() = FBDF(; autodiff=AutoFiniteDiff())

@compile_workload VisualPDEResearch.solve_small_models(("BDF",))

end
