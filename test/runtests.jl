using Test
using InferCell
using JumpProcesses
using Aqua

# The suite runs in two groups, split where phase 16a starts, so that CI can
# run them as parallel jobs (KIM-65; spec §12, 2026-10-31). Group 1 is Aqua
# through phase 15, plus KIM-236's Turing smoke test, and group 2 is phase 16a
# on. `INFERCELL_TEST_GROUP` picks
# "1" or "2"; unset, or "all", runs both, as a local or Slurm run does.
const TEST_GROUP = get(ENV, "INFERCELL_TEST_GROUP", "all")
TEST_GROUP in ("all", "1", "2") ||
    error("INFERCELL_TEST_GROUP must be \"all\", \"1\" or \"2\", not \"$TEST_GROUP\"")

@testset "InferCell" begin
    if TEST_GROUP != "2"
        @testset "Aqua quality" begin
            # `ambiguities` and `piracies` are disabled initially: extending
            # SciML / Turing types produces many false positives. Re-enable
            # after an audit (tracked as a follow-up to issue #14).
            #
            # `persistent_tasks` is off, and not because it fails — it *throws*
            # before it can run. Aqua walks the manifest to locate each dependency's
            # directory and errors with `Unable to locate MathOptInterface, a
            # dependency of Optim`, because MathOptInterface is a weak dependency
            # behind an Optim extension and is not installed unless its trigger
            # loads. That is a limitation of Aqua's manifest walker (seen on 0.8.17),
            # not a property of InferCell: the check never gets far enough to look
            # for a task. It went unnoticed while the exhausted Actions quota kept CI
            # from running at all, and surfaced on 2026-09-18 when the repo went
            # public. Worth retrying on a newer Aqua — a green suite should mean the
            # suite passed, not that one check errors every time.
            Aqua.test_all(
                InferCell;
                ambiguities = false,
                piracies = false,
                persistent_tasks = false,
            )
        end

        include("test_parameters.jl")
        include("test_orchestrator.jl")
        include("test_inference.jl")
        include("test_stochastic_ge.jl")
        include("test_bursty_gene_expression.jl")
        include("test_summary_stats.jl")
        include("test_observation_mapping.jl")
        include("test_observation_noise.jl")
        include("test_abc_smc.jl")
        include("test_light_metabolism.jl")
        include("test_composition.jl")
        include("test_multi_gene_txl.jl")
        include("test_tier_b.jl")
        include("test_boundary.jl")
        include("test_reference_trajectory.jl")

        # The composition framework (edges, resolver, loader, labels) and the one
        # organism that uses it. `corea_test_models.jl` defines the sub-model
        # doubles the resolver tests compose, so it must come first.
        include("corea_test_models.jl")
        include("test_corea_registry.jl")
        include("test_edges.jl")
        include("test_resolver.jl")
        include("test_loader.jl")
        include("test_labels.jl")
        # Executable doubles for the contribution channel, then its tests.
        include("contribution_test_models.jl")
        include("test_contributions.jl")
        # Executable jump doubles, then the jump-composition tests (spec phase 2).
        include("jump_test_models.jl")
        include("test_jump_composition.jl")
        # Executable hybrid doubles, then the handshake tests (spec phase 3).
        include("hybrid_test_models.jl")
        include("test_hybrid_handshake.jl")
        # The 60 s rebuild (spec phase 4), on the same doubles file.
        include("test_rebuild.jl")
        # Growth and volume (spec phase 5), on the same doubles file.
        include("test_growth.jl")
        # The volume channel's inbound half (spec phase 5b), same doubles file.
        include("test_volume_inbound.jl")
        # Central glycolysis (spec phase 6), the first Core A′ module. Its
        # energy double is local to the file, not in the shared doubles.
        include("test_corea_central_glycolysis.jl")

        # KIM-57: the full cell's prior table, a data file read with Base only.
        include("test_syn3a_prior_table.jl")
        # KIM-232: the full model's vendored tables against their SHA256SUMS.
        include("test_syn3a_model_data.jl")
        include("ssa/test_ssa.jl")   # KIM-237: InferCell.SSA, LowPrecSSA's vendored subset

        # Phosphotransferase transport and lactate export (spec phase 7). Needs
        # corea_test_models.jl for `caught` and contribution_test_models.jl for
        # `_gidx`, both included above.
        include("test_corea_pts_transport.jl")
        # Nucleotide recycling (spec phase 8), which owns the pools the other
        # three ODE modules route energy through. Its doubles — the charging
        # drain and the held glycolytic pools — are shared with the full-cycle
        # driver, so they live in their own file.
        include("nucleotide_test_models.jl")
        include("test_corea_nucleotide_recycling.jl")
        # tRNA charging (spec phase 9). Its doubles compose with phase 8's, so
        # they are included after them.
        include("trna_test_models.jl")
        include("test_corea_trna_charging.jl")
        # Transcription (spec phase 10): the decay double first, then the tests.
        include("corea_transcription_doubles.jl")
        include("test_corea_transcription.jl")
        # Transcript decay (spec phase 12): its transcript-source double, then the tests.
        include("corea_decay_doubles.jl")
        include("test_corea_transcript_decay.jl")
        # Catalytic edges on jump-owned protein counts (spec phase 11a). Uses the
        # hybrid doubles and `CoreAStub`, and phase 7's file is not needed.
        include("test_catalytic_slots.jl")
        # Phase 11 reuses phase 8's `HeldGlycolytic`, so it comes after it.
        include("test_corea_translation.jl")
        # The framework fixes assembly needs (spec phase 13a), on the hybrid doubles.
        include("test_chemostat_and_products.jl")
        # The assembled model (spec phase 13b) composes all seven modules.
        include("test_corea_assembly.jl")
        # The balance checks on the assembly (spec phase 14a). Its mutants reuse
        # phase 8's `MutatedRecycling`, included above.
        include("corea_validation_doubles.jl")
        include("test_corea_validation.jl")
        # The derivative, ensemble and census checks (spec phase 14b). The
        # doubles are shared with dev/scripts/corea_validation_14b.jl.
        include("corea_control_doubles.jl")
        include("corea_langevin_doubles.jl")
        include("test_corea_validation_14b.jl")
        # Phase 14c: Haldane-consistent prior draws and the driver's parameter writes.
        include("test_corea_prior_draws.jl")
        include("test_corea_smoothed_drain.jl")
        # Phase 15: observables and synthetic data.
        include("test_corea_observables.jl")
        # KIM-236: Turing's sample and MAP call sites, at smoke size. In group 1, the
        # shorter group (job 22225739: about 46 min against group 2's 97).
        include("test_turing_callsites.jl")
    else
        # Group 2 alone still needs the doubles group 1 includes, in the same
        # order, though none of group 1's tests.
        include("corea_test_models.jl")
        include("contribution_test_models.jl")
        include("jump_test_models.jl")
        include("hybrid_test_models.jl")
        include("nucleotide_test_models.jl")
        include("trna_test_models.jl")
        include("corea_transcription_doubles.jl")
        include("corea_decay_doubles.jl")
        include("corea_validation_doubles.jl")
        include("corea_control_doubles.jl")
        include("corea_langevin_doubles.jl")
    end

    if TEST_GROUP != "1"
        # Phase 16a: path replay and snapshots.
        include("test_path_replay.jl")
        include("test_path_density.jl")
        include("test_transcript_bridge.jl")
        include("test_transcript_factor.jl")
        include("test_mean_field.jl")
        include("test_mean_field_route.jl")
        include("test_block2.jl")
        include("test_m0.jl")
        include("test_m13_model.jl")   # KIM-241: the M13 exact-check model
        include("test_m13_exact.jl")   # KIM-242 fills it
        include("test_m13_route.jl")   # KIM-243 fills it
        include("syn3a/mean_field/test_syn3a_mean_field.jl")   # KIM-233: the full cell's mean field
        include("syn3a/mean_field/test_syn3a_mean_field_adjoint.jl")   # KIM-234: its block gradient
        include("syn3a/engine/test_syn3a_blocks.jl")           # KIM-261: the full cell's process blocks
        include("syn3a/engine/test_syn3a_engine.jl")           # KIM-261: the native engine against SpeedyCell
        include("syn3a/engine/test_syn3a_declarations.jl")     # KIM-261: what the native engine declares
        include("syn3a/api/test_syn3a_simulate.jl")            # KIM-262: the full cell's synthetic data
        # KIM-261's whole cycles: gated, and run by test/run_syn3a_tests.slurm on 8 threads.
        get(ENV, "INFERCELL_SYN3A_TESTS", "false") == "true" && include("syn3a/engine/test_syn3a_cycle.jl")
        include("test_block1.jl")
        include("test_fixed_path_kink.jl")
        include("test_csmc.jl")
        include("test_csmc_zero_rate.jl")   # KIM-306: a zero birth rate at a window's start
        include("test_gibbs.jl")
        include("test_mixed_likelihood.jl")
        include("test_corea_mixed.jl")
        include("test_dispatch.jl")
        # M3: predict (KIM-27 to KIM-34).
        include("test_predict_posterior.jl")
        include("test_predict_completion.jl")
        include("test_predict_forward.jl")
        include("test_predict_viability.jl")
        include("test_predict_intervention.jl")
        include("test_predict.jl")
        include("test_predict_combine.jl")    # KIM-40: M0's row blocks
        include("test_predict_trajectory.jl")  # KIM-86: time series and their bands
        include("test_predict_reference.jl")   # KIM-68: against the M4 freeze
        include("test_predict_variance.jl")
        include("test_predict_provenance.jl")
        include("syn3a/api/test_syn3a_predict.jl")  # KIM-262: the full cell
        include("syn3a/inference/test_syn3a_mixed.jl")  # M15 (KIM-307): full-cell mixed likelihood & gradient
        include("syn3a/inference/test_syn3a_surrogate.jl")  # M17 (KIM-190): surrogate module swap & contract
        include("syn3a/inference/test_m16_scoring.jl")  # M16 (KIM-192): scoring, variance decomposition, and draws
        include("syn3a/inference/test_m10_ladder.jl")   # M10 (KIM-97): degradation ladder, marginal snapshot factor, & consistency
        # KIM-262's whole cycles: gated, and run by test/syn3a/api/doubling.slurm.
        get(ENV, "INFERCELL_SYN3A_TESTS", "false") == "true" && include("syn3a/api/test_syn3a_doubling.jl")
        include("test_posterior_predictive.jl")

        if get(ENV, "INFERCELL_INTEGRATION_TESTS", "false") == "true"
            include("test_txl.jl")
            include("test_stochastic_inference.jl")
            include("test_joint_inference.jl")
            include("test_sequential_inference.jl")
        end
    end
end
