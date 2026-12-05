# The full syn3A model's hook: the constants and lists of SpeedyCell's
# `src/Cell/writeback.jl` at syn3a-ensemble 2075809, which copies Minimal_Cell
# `CME_ODE/program`'s `in_out` at db048ac. They are code there, not table entries, so
# no file under `data/model/` holds them (KIM-233, ported from KIM-195's
# `dev/scripts/fullcell_route_cost/model.jl`).

"The vendored tables (KIM-232): syn3a-ensemble's `data/model/` at 2075809."
const SYN3A_MODEL_DIR = joinpath(@__DIR__, "..", "data", "model")

const SYN3A_NA = 6.022e23                    # in_out.NA
const SYN3A_V_CAP = 6.70e-17                 # L: calcCellVolume's ceiling on growth
const SYN3A_CELLV_CAP = 670.0                # CellV recorded at the ceiling
const SYN3A_FRAC_OUT_MEM = 0.513             # the outer leaflet's share of the membrane
const SYN3A_AVG_PROT_SA = 28.0               # nm² per membrane protein

# in_out.saDict, in its order (the sum is order-dependent): lipid, headgroup area in nm².
const SYN3A_SA_DICT = [("M_clpn_c", 0.4), ("M_chsterol_c", 0.35), ("M_sm_c", 0.45),
                       ("M_pc_c", 0.55), ("M_pg_c", 0.6), ("M_galfur12dgr_c", 0.6),
                       ("M_12dgr_c", 0.5), ("M_pa_c", 0.5), ("M_cdpdag_c", 0.5)]

# in_out.memProtList (93 JCVISYN3A ids), in its order. 0779 counts as ptsg + ptsg_P.
const SYN3A_MEM_PROT_IDS = [
    "0005", "0008", "0009", "0010", "0011", "0030", "0034", "0060", "0095", "0113", "0114",
    "0116", "0117", "0132", "0143", "0146", "0164", "0165", "0166", "0167", "0168", "0169",
    "0195", "0196", "0197", "0235", "0239", "0248", "0249", "0296", "0304", "0314", "0317",
    "0326", "0332", "0338", "0345", "0346", "0371", "0372", "0379", "0388", "0398", "0399",
    "0411", "0425", "0426", "0427", "0428", "0439", "0440", "0478", "0481", "0505", "0516",
    "0601", "0639", "0641", "0642", "0643", "0652", "0685", "0686", "0691", "0696", "0706",
    "0707", "0708", "0774", "0777", "0778", "0779", "0787", "0789", "0790", "0791", "0792",
    "0795", "0797", "0822", "0827", "0830", "0835", "0836", "0839", "0852", "0870", "0872",
    "0876", "0878", "0879", "0881", "0908"]
_syn3a_mem_prot_species(id) = id == "0779" ? ["ptsg", "ptsg_P"] : ["M_PTN_JCVISYN3A_$(id)_c"]

# writeResults' cost counters, in its order.
const SYN3A_ATP_HYDRO_COUNTERS = ["ATP_translat", "ATP_trsc", "ATP_mRNAdeg", "ATP_DNArep",
                                  "ATP_transloc"]
const SYN3A_NTP_COUNTERS = [("ATP_mRNA", "M_atp_c"), ("CTP_mRNA", "M_ctp_c"),
                            ("UTP_mRNA", "M_utp_c"), ("GTP_mRNA", "M_gtp_c"),
                            ("ATP_tRNA", "M_atp_c"), ("CTP_tRNA", "M_ctp_c"),
                            ("UTP_tRNA", "M_utp_c"), ("GTP_tRNA", "M_gtp_c"),
                            ("ATP_rRNA", "M_atp_c"), ("CTP_rRNA", "M_ctp_c"),
                            ("UTP_rRNA", "M_utp_c"), ("GTP_rRNA", "M_gtp_c")]
const SYN3A_NMP_COUNTERS = [("AMP_mRNAdeg", "M_amp_c"), ("UMP_mRNAdeg", "M_ump_c"),
                            ("CMP_mRNAdeg", "M_cmp_c"), ("GMP_mRNAdeg", "M_gmp_c")]
const SYN3A_DNTP_COUNTERS = [("dATP_DNArep", "M_datp_c"), ("dTTP_DNArep", "M_dttp_c"),
                             ("dCTP_DNArep", "M_dctp_c"), ("dGTP_DNArep", "M_dgtp_c")]
const SYN3A_AATRNA_COUNTERS = [("FMET_cost", "M_fmettrna_c", "M_trnamet_c")]

"""
    syn3a_payments(names) -> Vector{Tuple{Int, Int, Vector{Tuple{Int, Float64}}}}

The hook's payments, resolved to indices into `names`: for each cost counter, its
index, the pool it is paid from (0 for the NMP counters, which the hook pays without
a clamp), and the changes per unit paid.
"""
function syn3a_payments(names)
    idx = Dict(s => i for (i, s) in enumerate(names))
    out = Tuple{Int, Int, Vector{Tuple{Int, Float64}}}[]
    for c in SYN3A_ATP_HYDRO_COUNTERS
        pool, made = occursin("translat", c) ? ("M_gtp_c", "M_gdp_c") : ("M_atp_c", "M_adp_c")
        push!(out, (idx[c], idx[pool],
                    [(idx[c], -1.0), (idx[pool], -1.0), (idx[made], 1.0), (idx["M_pi_c"], 1.0)]))
    end
    for (c, m) in vcat(SYN3A_NTP_COUNTERS, SYN3A_DNTP_COUNTERS)
        push!(out, (idx[c], idx[m], [(idx[c], -1.0), (idx[m], -1.0), (idx["M_ppi_c"], 1.0)]))
    end
    for (c, m) in SYN3A_NMP_COUNTERS
        push!(out, (idx[c], 0, [(idx[c], -1.0), (idx[m], 1.0)]))
    end
    for (c, ch, un) in SYN3A_AATRNA_COUNTERS
        push!(out, (idx[c], idx[ch], [(idx[c], -1.0), (idx[ch], -1.0), (idx[un], 1.0)]))
    end
    return out
end
