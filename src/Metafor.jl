# SPDX-License-Identifier: GPL-2.0-or-later
#
# Metafor: Julia port of the R package metafor (5.3-4, pinned commit 0031b3e).
# Ported code is derived from metafor, Copyright (C) Wolfgang Viechtbauer,
# licensed under GPL-2.0-or-later. See PROVENANCE.md for what follows the R
# structure closely and what was adapted. Provisional module name.

module Metafor

using Distributions: Normal, quantile, pdf, cdf
using Distributions.SpecialFunctions: loggamma

export escalc, Escalc,
       transf_logit, transf_ilogit, transf_rtoz, transf_ztor, transf_arcsin, transf_iarcsin

# slice W1: transf_*, fmt/conv helpers, reshape, escalc and the escalc-class methods
# (names from W1-EXPORTS-*.txt; the pilot exports above are kept). `escalc`, `Escalc` and the
# pilot transf_* names are already exported above; Julia ignores a repeated export.
export head, cmicalc, rwidth,
       transf_abt, transf_ahw, transf_arcsin, transf_clestod, transf_dtobesd, transf_dtocles,
       transf_dtocles_int, transf_dtocliffd, transf_dtolnor_logis, transf_dtolnor_norm, transf_dtomd, transf_dtoovl,
       transf_dtorbis, transf_dtorpb, transf_dtou1, transf_dtou2, transf_dtou3, transf_exp_int,
       transf_exp_mode, transf_iabt, transf_iabt_int, transf_iabt_mode, transf_iahw, transf_iahw_int,
       transf_iahw_mode, transf_iarcsin, transf_iarcsin_int, transf_iarcsin_mode, transf_iirft, transf_ilogit,
       transf_ilogit_int, transf_ilogit_mode, transf_ipft, transf_ipft_hm, transf_iprobit, transf_iprobit_int,
       transf_iprobit_mode, transf_irft, transf_isqrt, transf_lnortod_logis, transf_lnortod_norm, transf_lnortord,
       transf_lnortorr, transf_lnortortet_digby, transf_lnortortet_pearson, transf_logit, transf_pft, transf_probit,
       transf_r2toz, transf_rpbtod, transf_rpbtorbis, transf_rtod, transf_rtorpb, transf_rtoz,
       transf_ztor, transf_ztor_int, transf_ztor_mode, transf_ztor2, conv_2x2, conv_delta,
       conv_fivenum, conv_wald, fmtp, fmtp2, fmtt, fmtx,
       replmiss, dfround, NamedVec, RFun, HelperFrame, HFactor,
       HMatrix, FmtChar, RCall, escalc, Escalc, es_frame,
       es_rownames_auto, eattr, EsFrame, EsCol, EsFactor, to_long,
       to_table, to_wide, rcalc, blsplit, bldiag, RFrame,
       RFactor, RArray, RList, RFormula, MatrixColumn, EscalcFrame,
       EFactor, ECol, nrow, ncol, rownames, attr,
       setattr!, colattrs, rsubset, cbind, rbind, aggregate,
       print_escalc, rclass

# slice S2
export rma_uni, rma, Rma, RmaUni, RmaLs, RmaMh, RmaPeto, rma_mh, rma_peto, NotImplementedInPort,
       Confint, AnovaWald, AnovaLRT,
       predict, confint, anova, fitstats, logLik, leave1out, blup, ranef, rstandard, rstudent,
       hatvalues, cooks_distance, influence, weights

# slice S3
export vcalc, rma_mv, RmaMv, robust

# slice S6
export rma_glmm, RmaGlmm

# slices S4 (plots) and S7 (permutest, selmodel)
export forest, funnel, permutest, PermutestRmaUni, selmodel, RmaUniSelmodel

# slice W1 (helpers): transf, fmt, conv. escalc.jl (below) pulls in tetrachoric.jl.
# Forward declarations: EscalcMethods imports these by name at load time; their methods are defined in later files.
function _rnum end
include("port/transf.jl")
include("port/fmt.jl")
include("port/conv.jl")
include("port/reshape.jl")       # submodule Reshape (self-contained); names re-exported below
include("port/escalc.jl")
include("port/optim_s2.jl")
include("port/rma_uni.jl")
include("port/uni_methods.jl")
include("port/rma_mh_peto.jl")
include("port/print_s5.jl")      # slice S5: R-identical text output
include("port/escalc_methods.jl")  # slice W1: methods of the "escalc" class (submodule EscalcMethods)
include("port/rcontainers.jl")   # R-style rclass/head/attr/show for RList, RArray, RFactor, NamedVec
using .Reshape: to_long, to_table, to_wide, rcalc, blsplit, bldiag,
                RFrame, RFactor, RArray, RList, RFormula, MatrixColumn
using .EscalcMethods: EscalcFrame, EFactor, ECol, nrow, ncol, rownames, attr, setattr!, colattrs,
                      rsubset, cbind, rbind, aggregate, print_escalc, rclass

"""
    cmicalc(mi; correct=true)

Small-sample bias correction factor for standardized mean differences (R: `cmicalc`); `mi` are the
degrees of freedom. `correct` is `true`/`false` or `"exact"`/`"approx"`. NA is returned as `NaN`.
"""
cmicalc(mi; correct=true) = _cmicalc(mi isa Real ? [float(mi)] : mi, correct)

# slice S3
include("port/optim_mv.jl")
include("port/vcalc.jl")
include("port/rma_mv.jl")
include("port/robust.jl")

# slice S6
include("port/glmm_engine.jl")
include("port/rma_glmm.jl")

# slices S4 and S7
include("port/plot_utils.jl")
include("port/funnel.jl")
include("port/forest.jl")
include("port/permutest.jl")
include("port/selmodel.jl")

# ---- Overnight lane merge (W2 to W6). Order follows the lanes EXPORTS files. W4Influence stays a submodule that is
# NOT used unqualified (it defines the same generics as uni_methods.jl); decision pending, see planning/overnight/MORNING.md.
export coef, vcov, fitted, residuals, nobs, df_residual, deviance, AIC, BIC, dfbetas, RmaList, SummaryRmaX, FitStats, PredictRma, Leave1outRma, rtext
export radial, labbe, baujat, llplot, qqnorm, regplot, forest_trace, forest_cumul_trace, addpoly_default, addpoly_rma,
       addpoly_predict, funnel_trace, plot_rma, plot_infl, plot_gosh, plot_cumul, plot_profile, forest_default_trace,
       funnel_default_trace
export matreg, Matreg, matreg_coef, matreg_vcov, matreg_sigma, matreg_AIC, matreg_BIC
export print_rma_glmm, SummaryGlmm, getmfopt, setmfopt, reset_mfopt, set_mfopt_raw, reporter, emmprep_args, emmprep,
       read_metadat

# slice W3 (plots)
for f in ("w3_trace.jl", "w3_rutil.jl", "w3_render.jl", "w3_radial.jl", "w3_labbe.jl", "w3_baujat.jl", "w3_llplot.jl",
          "w3_qqnorm.jl", "w3_regplot.jl", "w3_forest_trace.jl", "w3_forest_default.jl", "w3_funnel_trace.jl",
          "w3_funnel_c.jl", "w3_plot_rma.jl")
    include(joinpath("port", f))
end
# slice W4 (bias, influence, profile, permutest.rma.ls)
include("port/w4_bias.jl")
include("port/w4_influence.jl")
include("port/w4_profile.jl")
include("port/w4_permutest_ls.jl")
include("port/w4_profile_ls.jl")
include("port/w4_profile_sel.jl")
# W4 public names (planning/w4/W4-EXPORTS-*.txt). The influence generics (leave1out, hatvalues, ...) stay qualified
# as W4Influence.*; only the new name cumul is brought in unqualified (the pilot has no cumul).
using .W4Influence: cumul
using .W4Profile: profile_rma_uni, profile_rma_mv
using .W4ProfileLs: profile_rma_ls
using .W4ProfileSel: profile_selmodel
using .W4PermutestLs: permutest_ls
export trimfill, regtest, ranktest, fsn, tes, hc, hettest, vif, cumul,
       profile_rma_uni, profile_rma_mv, profile_rma_ls, profile_selmodel, permutest_ls
# slice W5 (matreg) and W6 (glmm CM.EL, methods, utilities, datasets)
include("port/w5_matreg.jl")
include("port/w6_cmel.jl")
include("port/w6_methods.jl")
include("port/w6_util.jl")
include("port/w6_datasets.jl")

# Docstrings written inside a submodule live in that submodule's doc table; copy them to this module's table so that
# `?name` and the docs generator (which looks up Docs.meta(Metafor)) find them for the names re-exported above.
for n in names(@__MODULE__)
    isdefined(@__MODULE__, n) || continue
    owner_mod = Base.binding_module(@__MODULE__, n)
    owner_mod === (@__MODULE__) && continue
    b = Base.Docs.Binding(owner_mod, n)
    haskey(Base.Docs.meta(owner_mod), b) && !haskey(Base.Docs.meta(@__MODULE__), b) &&
        (Base.Docs.meta(@__MODULE__)[b] = Base.Docs.meta(owner_mod)[b])
end

end # module
