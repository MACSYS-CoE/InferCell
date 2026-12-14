# KIM-306: a window whose transcription birth rate is 0 over its first 59 s, as
# when a pool a rebuild reads is drained to 0, and positive in its last second,
# after the rebuild at 60m − 1. The target allows births in that last second, so
# the proposal must reach them: a reference that holds one gets a finite, exact
# weight, and the fresh particles' mean weight is the probability of the
# observed count, as a forward simulation gives it.

using Random
using Test
using InferCell
using Statistics

# Run alone, the toy's helpers load in the suite's order (runtests.jl).
if !isdefined(@__MODULE__, :ToyRebuiltExpression)
    include("contribution_test_models.jl")
    include("jump_test_models.jl")
    include("hybrid_test_models.jl")
end

# The phase-4 toy (one gene, its transcription constant rebuilt from ATP every
# 60 s), with the constant set to 0 at t = 0 and the gene's count to `a`. The
# rebuild at 59 s restores the constant from ATP, so the first window runs 59 s
# at rate 0 and its last second at the rebuilt rate.
function _zero_rate_toy(a)
    ms = [toy_slow_pool(), ToyRebuiltExpression()]
    d = build_problem(ms; tspan = (0.0, 120.0))
    names = InferCell._block_names(ms, :jump)
    lab(s) = findfirst(==(s), d.events.labels)
    tm = TranscriptMap([findfirst(==(:toy_mrna), names)], [lab(:ToyRebuiltExpression_1)],
                       [lab(:ToyRebuiltExpression_2)])
    iatp = findfirst(==(:M_atp_c), InferCell._block_names(ms, :ode))
    slot = only(only(d.rebuilds).fill_idxs)
    d.jump.p[slot] = 0.0
    d.jump.u[tm.states[1]] = a
    return snapshot(d), tm, iatp, slot
end

# The window's transcript count at 60 s, by the composition's own SSA from `base`.
function _forward_count(base, tm, seed)
    Random.seed!(seed)
    f = restore(base)
    for _ in 1:60
        handshake_step!(f)
    end
    return f.jump.u[tm.states[1]]
end

@testset "KIM-306: a gene whose birth rate is 0 at the window's start" begin
    a = 2
    base, tm, iatp, slot = _zero_rate_toy(a)
    spec = CSMCSpec(tm, [iatp]; sigma = 0.1, cap_floor = bridge_cap(20))
    kb, _ = InferCell._birth_death(base, tm, 1)
    @test kb == 0.0

    @testset "a reference with a birth in the last second gets a finite, exact weight" begin
        # A forward path whose only births fall in the last second.
        ref, yend = nothing, nothing
        for seed in 1:10_000
            Random.seed!(306_000 + seed)
            f = restore(base)
            record_path!(f)
            for _ in 1:60
                handshake_step!(f)
            end
            p = recorded_path(f)
            ev = only(window_events(p, 1))
            bt = [x for (x, j) in zip(ev.times, ev.reactions) if j == tm.births[1]]
            if !isempty(bt) && all(>=(59.0), bt)
                ref, yend = ev, f.jump.u[tm.states[1]]
                break
            end
        end
        @test ref !== nothing
        e = restore(base)
        lw, ev = advance_window!(Xoshiro(1), e, spec, [a], [yend], nothing; fixed = ref)
        @test ev.times == ref.times && ev.reactions == ref.reactions
        @test isfinite(lw)
        # The gene's only factor is its last second at the rebuilt constant R_1:
        # the first 59 s are proposed from the target's own law, so they cancel.
        h = restore(base)
        r = PathReplay(JumpPath(ref.times, ref.reactions, h.events.labels), h)
        for _ in 1:59
            replay_step!(h, r)
        end
        c = h.jump.u[tm.states[1]]
        replay_step!(h, r)
        @test h.jump.p[slot] > 0
        u = copy(h.jump.u)
        u[tm.states[1]] = c
        expected = InferCell._log_transitions(h, spec, u, [c], [yend], 1.0)
        @test isfinite(expected)
        @test lw ≈ expected rtol = 1e-12
    end

    @testset "a reference with a birth at rate 0 has zero density, and the sweep stops" begin
        # A two-window path from the same state with the constant left positive, whose
        # gene has a birth in window 1's first 59 s: at rate 0 it has no density.
        pos, _, _, _ = _zero_rate_toy(a)
        e = restore(pos)
        e.jump.p[slot] = 2.0
        pos = snapshot(e)
        path, y = nothing, nothing
        for seed in 1:10_000
            Random.seed!(306_400 + seed)
            f = restore(pos)
            record_path!(f)
            ys = Int[]
            for _ in 1:2
                for _ in 1:60
                    handshake_step!(f)
                end
                push!(ys, f.jump.u[tm.states[1]])
            end
            ev = window_events(recorded_path(f), 2)
            if any(((t, j),) -> j == tm.births[1] && t < 59.0, zip(ev[1].times, ev[1].reactions))
                path, y = ev, reshape(ys, 1, 2)
                break
            end
        end
        @test path !== nothing
        spec0 = CSMCSpec(tm, Int[]; sigma = 0.1, cap_floor = bridge_cap(20))
        lw, _ = advance_window!(Xoshiro(1), restore(base), spec0, [a], y[:, 1], nothing;
                                fixed = path[1])
        @test lw == -Inf
        err = try
            csmc_sweep(Xoshiro(1), base, spec0, CellData(y, zeros(0, 2)), path; N = 3,
                       threads = false)
            nothing
        catch ex
            ex
        end
        @test err isa ErrorException
        @test occursin("reference's log weight is -Inf", sprint(showerror, err))
    end

    @testset "fresh particles reach the observed count with finite weight" begin
        for yend in (a + 3, a - 1)
            lws = [first(advance_window!(Xoshiro(seed), restore(base), spec, [a], [yend], nothing))
                   for seed in 1:50]
            @test !any(isnan, lws)
            @test count(isfinite, lws) > 0
        end
    end

    @testset "exactness: the mean weight is the forward probability of the count" begin
        # With no metabolite term, a fresh particle's weight is p(path)/q(path) on
        # paths that end at y_end, so its mean is P(y_m = y_end | the window's start).
        # Both a rise (births only in the last second) and a fall (paths that die out
        # and are born again in the last second) are checked.
        nsim = 4000
        counts = [_forward_count(base, tm, 306_100_000 + s) for s in 1:nsim]
        np = 400
        for yend in (a + 3, a - 1)
            p = mean(==(yend), counts)
            se_p = sqrt(p * (1 - p) / nsim)
            w = [exp(first(advance_window!(Xoshiro(306_200_000 + 1000yend + s), restore(base),
                                          spec, [a], [yend], nothing)))
                 for s in 1:np]
            se_w = std(w) / sqrt(np)
            @test p > 0.02                     # the case is not vacuous
            @test abs(mean(w) - p) <= 4 * sqrt(se_p^2 + se_w^2)
        end
    end
end
