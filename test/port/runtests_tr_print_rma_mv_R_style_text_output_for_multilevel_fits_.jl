# SPDX-License-Identifier: GPL-2.0-only
# Group test for "print.rma.mv (R-style text output for multilevel fits)": loads Metafor, includes the group file
# into Metafor, then runs the oracle comparison in runtests_tr_print_rma_mv.jl (exact text, 42 R 5.3-4 cases).
# Run: julia --project=test/port test/port/runtests_tr_print_rma_mv_R_style_text_output_for_multilevel_fits_.jl
push!(LOAD_PATH, @__DIR__)
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
isdefined(Metafor, :rtext_mv) || Base.include(Metafor, joinpath(@__DIR__, "..", "..", "src", "port",
    "tr_print_rma_mv_R_style_text_output_for_multilevel_fits_.jl"))
include(joinpath(@__DIR__, "runtests_tr_print_rma_mv.jl"))
