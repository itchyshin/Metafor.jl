# SPDX-License-Identifier: GPL-2.0-only
# print.rma.mv (metafor 5.3-4; original R code Copyright (C) Wolfgang Viechtbauer), group
# "print.rma.mv (R-style text output for multilevel fits)". The translation lives in tr_print_rma_mv.jl
# (rtext_mv, r_abbreviate, _print_mv); this file is the group entry point, so the code exists only once.
# The integrator should include exactly one of the two files into module Metafor.
isdefined(@__MODULE__, :rtext_mv) || include(joinpath(@__DIR__, "tr_print_rma_mv.jl"))
