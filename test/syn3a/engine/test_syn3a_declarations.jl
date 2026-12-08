# KIM-261 item 5: the native engine's declared departures, as T2 (KIM-240) reads them.
# The engine departs from SpeedyCell at the pin in nothing (its components equal
# SpeedyCell's bit for bit, test_syn3a_engine.jl, and so do whole cycles,
# test_syn3a_cycle.jl), so that list is empty. What it declares are the departures from
# the published model it inherits from SpeedyCell, each saying so.

using Test
using InferCell
using InferCell: syn3a_engine, REDUCTION_CATEGORIES

@testset "KIM-261: the native engine's declarations" begin
    labels = route_declarations(syn3a_engine())
    @info "KIM-261: the native engine's declarations" labels = [(l.category, l.subject) for l in labels]
    @test [(l.category, l.subject) for l in labels] == [(:formalism, :cme_kernel), (:formalism, :hook_ode_solver), (:rounding_policy, :signed_counts)]
    @test all(l -> l.category in REDUCTION_CATEGORIES, labels)
    @test all(l -> occursin("SpeedyCell's choice", l.description), labels)
    @test occursin("GillespieDSolver", labels[1].description) && occursin("in distribution", labels[1].description)
    @test occursin("FBDF", labels[2].description) && occursin("lsoda", labels[2].description) &&
          occursin("rtol 1e-6", labels[2].description)
    @test occursin("uint32", labels[3].description)
end
