# SPDX-License-Identifier: GPL-2.0-only
#
# Group "rma model-object utilities (formula/model.matrix/update/simulate)": Julia version of formula.rma(),
# model.matrix.rma(), update.rma() and simulate.rma() from metafor 5.3-4 (Copyright (C) Wolfgang Viechtbauer;
# GPL-2.0-or-later). The translation itself lives in tr_rma_model_object_utilities.jl; this file is the group-named
# entry point and only includes it, so the code exists once. Include INSIDE module Metafor (not yet included by
# src/Metafor.jl). Include only one of the two files.
include(joinpath(@__DIR__, "tr_rma_model_object_utilities.jl"))
