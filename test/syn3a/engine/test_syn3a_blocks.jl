# KIM-261 item 1: the full syn3A model's process blocks partition its definition.
# Every CME reaction (2,365), every ODE reaction (175) and every one of the 838 named
# constants belongs to exactly one block, and each block's edges are well formed.

using Test
using InferCell
using InferCell: syn3a_model, syn3a_blocks, syn3a_param_names, SYN3A_BLOCKS, Syn3ABlock

@testset "syn3A process blocks (KIM-261)" begin
    m = syn3a_model()
    blocks = syn3a_blocks(m)
    @test [b.name for b in blocks] == [b for (b, _) in SYN3A_BLOCKS]

    count_of(f, n) = (c = zeros(Int, n); foreach(b -> foreach(i -> c[i] += 1, f(b)), blocks); c)
    @test m.nr == 2365
    @test count_of(b -> b.cme_reactions, m.nr) == ones(Int, m.nr)
    @test size(m.S, 2) == 175
    @test count_of(b -> b.ode_reactions, size(m.S, 2)) == ones(Int, 175)
    np = length(syn3a_param_names(m))
    @test np == 838
    @test count_of(b -> b.params, np) == ones(Int, np)

    # What each block holds, so a change to the tables or the rules shows up here.
    sizes = Dict(b.name => (length(b.cme_reactions), length(b.ode_reactions), length(b.params)) for b in blocks)
    @test sizes == Dict(:transcription => (486, 0, 6), :translation => (455, 0, 3),
                        :mrna_degradation => (455, 0, 1), :translocation => (93, 0, 1),
                        :replication => (772, 0, 8), :trna_charging => (84, 0, 12),
                        :aa_cost_payment => (20, 0, 2), :metabolism => (0, 175, 805),
                        :growth => (0, 0, 0))
    # The ODE constants are metabolism's, the CME constants the CME blocks'.
    nk = length(m.k_names)
    met = only(filter(b -> b.name === :metabolism, blocks))
    @test met.params == collect(1:nk)

    for b in blocks
        @test all(e -> e isa InferCell.CouplingEdge, b.edges)
        @test isempty(b.reductions)
    end
    # Each membrane protein's outbound volume edge is declared once, by the block that
    # owns it: translocation, or metabolism for the ODE species ptsg and ptsg_P.
    vol = [(b.name, e.species) for b in blocks for e in b.edges if e isa InferCell.VolumeEdge]
    @test sort!(last.(vol)) == sort!(Symbol.(m.names[m.memprot]))
    @test count(==(:translocation), first.(vol)) == length(m.memprot) - 2
    @test count(==(:metabolism), first.(vol)) == 2
end
