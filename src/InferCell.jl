module InferCell

using OrdinaryDiffEq: Tsit5, solve, ODEProblem, Rodas5P
# KIM-261: the native full-cell engine's hook ODE, SpeedyCell's solver.
using OrdinaryDiffEq: FBDF
using SciMLBase: ReturnCode, remake, DiscreteProblem, init, step!, derivative_discontinuity!,
                 DiscreteCallback, CallbackSet, successful_retcode, FullSpecialize
# The AD choice types OrdinaryDiffEq's solvers take, as SciMLBase carries them.
using SciMLBase: ADTypes
using JumpProcesses: JumpProblem, JumpSet, ConstantRateJump, Direct, SSAStepper,
                     reset_aggregated_jumps!
using Turing
# `predict` extends the StatsAPI function Turing exports, so `using Turing, InferCell`
# leaves one `predict`, with InferCell's methods on its own types.
import Turing: predict
using Distributions
using StaticArrays
using Random
using Serialization: deserialize
using MCMCChains: replacenames, Chains, setinfo
using ForwardDiff
using LinearAlgebra: rank, svd, svdvals, eigvals, eigen, norm, issuccess, I, cholesky, Cholesky,
                     Symmetric, logdet, dot, Diagonal, diag, mul!
using Statistics: quantile, mean, std, median, cov, var
# KIM-233: the full syn3A model's whole-cell mean field.
using SparseArrays: sparse, SparseMatrixCSC, nzrange, rowvals, nonzeros
using LinearSolve: KLUFactorization
using SciMLBase: ODEFunction

# KIM-237: LowPrecSSA's CPU subset, vendored as the submodule `InferCell.SSA` (Base only).
# Not `using`ed here: its `Reaction` is not InferCell's.
include("ssa/SSA.jl")
include("parameters.jl")
# Reading order, not a load-time requirement: resolver.jl and loader.jl call
# registry functions only from inside function bodies, which Julia resolves at
# call time, so this order could legally be anything. edges.jl and labels.jl
# name no registry symbol at all. Making resolver and loader take a registry
# rather than reach for the global one is what a second organism costs.
include("organisms/coreA/registry.jl")
include("edges.jl")
include("interface.jl")
include("resolver.jl")
include("labels.jl")
include("loader.jl")
include("likelihoods.jl")
include("orchestrator.jl")
include("handshake.jl")
include("path_replay.jl")
include("transcript_bridge.jl")
include("transcript_factor.jl")
include("conditional_updates.jl")
# The Core A′ modules. Unlike the files above these must come after
# interface.jl: a sub-model's `<: AbstractSubModel` is resolved when the
# struct is defined, not when a method is called. Each exports its own
# names from its own file, so concurrent module branches append one
# include here and touch nothing else.
#
# PtsTransport needs handshake.jl in scope too, not merely interface.jl: it
# defaults a constructor argument to COREA_INITIAL_RADIUS_NM.
include("organisms/coreA/central_glycolysis.jl")
include("organisms/coreA/pts_transport.jl")
# NucleotideRecycling reads COREA_DATA_DIR, which pts_transport.jl defines, so
# it is included after it rather than beside the models below.
include("organisms/coreA/nucleotide_recycling.jl")
# TrnaCharging contributes to pools NucleotideRecycling owns; it has no
# load-order constraint of its own and sits beside it for that reason.
include("organisms/coreA/trna_charging.jl")
# Transcription reads its own extract via `@__DIR__`, so it has no ordering
# constraint against the three above; it needs handshake.jl in scope because
# its rate law converts a polymerase copy number at the registry's volume.
include("organisms/coreA/transcription.jl")
# Decay reads transcription's extract and its `TranscriptionGene`, so it follows it.
include("organisms/coreA/transcript_decay.jl")
# Translation reads the same extract and transcription's transcript names.
include("organisms/coreA/translation.jl")
# The assembled model composes all seven, so it follows every one of them.
include("organisms/coreA/assembly.jl")
# Prior draws read glycolysis's and recycling's rate laws and the assembly.
include("organisms/coreA/prior_draws.jl")
include("organisms/coreA/m0.jl")
# M13 (KIM-241) composes M0 with the replicating origin and charging as a jump.
include("organisms/coreA/m13.jl")
include("mean_field.jl")
include("mean_field_route.jl")
# KIM-233: the full syn3A model's definition, and its whole-cell mean field on it.
include("organisms/syn3a/model/hook.jl")
include("organisms/syn3a/model/model.jl")
include("organisms/syn3a/mean_field/fluxes.jl")
include("organisms/syn3a/mean_field/whole_cell.jl")
# KIM-261: the model definition's process blocks (they read the fluxes' constants, so
# they follow fluxes.jl), and the native engine, whose CME network they partition.
include("organisms/syn3a/model/blocks.jl")
include("organisms/syn3a/engine/program.jl")
include("organisms/syn3a/engine/ode.jl")
include("organisms/syn3a/mean_field/adjoint.jl")   # KIM-234: the block gradient (uses the engine's colouring)
include("organisms/syn3a/engine/exchange.jl")
include("organisms/syn3a/engine/cell.jl")
include("organisms/syn3a/engine/declarations.jl")
include("organisms/coreA/validation.jl")
include("organisms/coreA/observables.jl")
include("organisms/coreA/block1.jl")
include("csmc.jl")
include("organisms/coreA/gibbs.jl")
include("organisms/coreA/noncentred.jl")
include("mixed_likelihood.jl")
include("control_analysis.jl")
include("organisms/coreA/control_variant.jl")
include("models/transcription_translation.jl")
include("models/stochastic_gene_expression.jl")
include("models/bursty_gene_expression.jl")
include("models/light_metabolism.jl")
include("models/tier_b_metabolism.jl")
include("summary_statistics.jl")
include("abc_smc.jl")
include("inference.jl")
include("posterior_draws.jl")
include("predict_completion.jl")
include("predict_intervention.jl")
include("predict_forward.jl")
include("predict_viability.jl")
include("predict.jl")
include("predict_combine.jl")
include("predict_variance.jl")
include("predict_trajectory.jl")
# KIM-262: the full cell's `simulate` and its forward for `predict`, after both.
include("organisms/syn3a/api.jl")
# M15 (KIM-307): full-cell targeted mixed likelihood, segment-adjoint gradient, and NUTS.
include("organisms/syn3a/inference/mixed.jl")
# M10 (KIM-97): five-rung degradation ladder and marginal snapshot transcript factor.
include("organisms/syn3a/inference/degradation.jl")
# M17 (KIM-190): differentiable learned surrogate swapping Syn3AMeanField under the same contract.
include("organisms/syn3a/inference/surrogate.jl")
# M16 (KIM-192): full-cell forward-prediction scoring, variance decomposition, and draw loaders.
include("organisms/syn3a/prediction_scoring.jl")
include("boundary.jl")

export InferParameter, free_params, rate_params, ic_params, obs_params,
       model_free_params, ode_free_params, obs_free_params, unique_params
export ParameterSource, provenance_of, source_file, informedness,
       asserted_prior_params, uninformed_params, provenance_conflicts,
       was_chosen_over_alternative
export AbstractSubModel, SubModelContext, Reaction
export states, parameters, dynamics, inputs, formalism, inference_mode, reactions,
       coupling, reduction_notes, module_id, contributed_states, contributions,
       written_states, rebuilt_params, rate_constants,
       membrane_protein_states, extracellular_states
# The Core A′ interface contract (registry, edge kinds, resolver, labels,
# loader) exports from its own files, so seven parallel wave-1 branches do not
# all append to one export block here.
export ObservedData, PosteriorPredictive, ABCPosterior, state_rows
export Modality, NoiseModel, MODALITY_KINDS, scale_name, noise_scales, observation_loglik
export build_problem
export TranscriptionTranslation, StochasticGeneExpression, BurstyGeneExpression, LightMetabolism, TierBMetabolism
export build_turing_model, infer, inference_route, observe, posterior_predictive, check_identifiability
export compute_summary_stats, summary_distance
export abc_smc
export KDEPrior, boundary_condition, sequential_infer, iterative_infer, kl_divergence, chain_kl
export Tsit5, solve, NUTS, SSAStepper, Rodas5P

end # module InferCell
