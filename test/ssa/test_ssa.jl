using Test
using InferCell

# KIM-237: InferCell.SSA, LowPrecSSA's CPU subset vendored at cb0abb6 (src/ssa/). Its
# equality with LowPrecSSA on the syn3A CME is checked outside the suite, by
# dev/scripts/ssa_vendor_check/, because LowPrecSSA needs Julia 1.11. Here: the Philox
# stream against Random123's known answers, and the helpers on a network small enough
# to work by hand.

@testset "InferCell.SSA (KIM-237)" begin
    S = InferCell.SSA

    # Random123's known-answer vectors for Philox4x32-10, the three `philox4x32 10`
    # lines of tests/kat_vectors in github.com/DEShawResearch/random123 at d8a0c25
    # (file sha256 aab5ebab…86929183): counter (4 words), key (2 words), output (4 words).
    @testset "Philox4x32-10 known answers (Random123)" begin
        kat = [
            ((0x00000000, 0x00000000, 0x00000000, 0x00000000), (0x00000000, 0x00000000),
             (0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8)),
            ((0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff), (0xffffffff, 0xffffffff),
             (0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd)),
            ((0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344), (0xa4093822, 0x299f31d0),
             (0xd16cfe09, 0x94fdcceb, 0x5001e420, 0x24126ea1)),
        ]
        for (ctr, key, expected) in kat
            @test S.philox4x32(ctr, key) === expected
        end
    end

    # 2A → D at kf·A(A−1)/2, D → 2A at kr·D, from A = 100: worked by hand.
    @testset "helpers on a two-reaction network" begin
        kf, kr = 1e-3, 0.1
        m = S.Model("toy", [S.Reaction(reactants = [1 => 2], products = [2 => 1], rate = kf),
                            S.Reaction(reactants = [2 => 1], products = [1 => 2], rate = kr)],
                    [100, 0], ["A", "D"])
        net = S.with_precision(Float64, m.net)
        @test S.nreactions(net) == 2 && S.nspecies(net) == 2
        X = S.OneRow(copy(m.x0))
        A = S.OneRow(zeros(2))
        for j in 1:2
            A[1, j] = S.propensity(net, X, 1, j)
        end
        @test A.v == [kf * 4950, 0.0]
        S.fire!(X, A, net, 1, 1)
        @test X.v == Int32[98, 1]
        @test A.v == [kf * 4753, kr * 1]
        @test S.block_sum(A, 1, 1, Int32(2), 2, Float64) == kf * 4753 + kr
        @test S.affected_blocks(net, 1) == (Int32[1, 3, 5], Int32[1, 2, 1, 2])
        @test S.next_time(0.0, 0.0, S.rng_key(1, 0), UInt64(0), 1.0) == (Inf, 0.0)
        a0 = A[1, 1] + A[1, 2]
        u1, u2 = S.event_uniforms(Float64, S.rng_key(1, 0), UInt64(7))
        @test S.next_time(2.0, a0, S.rng_key(1, 0), UInt64(7), 1.0) == (2.0 - log(u1) / a0, u2)
        @test 0 < u1 < 1 && 0 <= u2 < 1
    end

    # The syn3A CME tables InferCell vendors (KIM-232) load through the vendored reader.
    @testset "load_lm_export on the syn3A CME" begin
        dir = joinpath(pkgdir(InferCell), "src", "organisms", "syn3a", "data", "model", "cme")
        m = S.load_lm_export(dir)
        @test S.nreactions(m.net) == 2365
        @test S.nspecies(m.net) == length(m.x0) == length(m.species) == 2661
        @test m.net.rate == [parse(Float64, split(l, ',')[3])
                             for l in Iterators.drop(eachline(joinpath(dir, "reactions.csv")), 1)]
    end
end
