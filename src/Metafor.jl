# SPDX-License-Identifier: GPL-2.0-only
#
# Metafor: Julia version of the R package metafor (5.3-4, pinned commit 0031b3e).
# Translated code is derived from metafor, Copyright (C) Wolfgang Viechtbauer,
# licensed under GPL-2.0-or-later (GPL (>= 2) in R). This package is distributed under GPL-2.0-only, because it also
# contains translations of GPL-2-only code (Rsolnp, metaBLUE); see NOTICE. See PROVENANCE.md for what follows the R
# structure closely and what was adapted. Provisional module name.

module Metafor

using Distributions: Normal, quantile, pdf, cdf
import Tables          # data= accepts any Tables.jl table (a DataFrame, for example)
import DataFrames      # load_dataset() returns a DataFrame (used qualified; nrow/ncol are its functions, extended in escalc_methods.jl)
using Distributions.SpecialFunctions: loggamma, digamma

export escalc, Escalc,
       transf_logit, transf_ilogit, transf_rtoz, transf_ztor, transf_arcsin, transf_iarcsin

# transf_*, fmt/conv helpers, reshape, escalc and the escalc-class methods
# (the pilot exports above are kept). `escalc`, `Escalc` and the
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
export set_seed

# Helpers: transf, fmt, conv. escalc.jl (below) pulls in tetrachoric.jl.
# Forward declarations: EscalcMethods imports these by name at load time; their methods are defined in later files.
function _rnum end
include("port/transf.jl")
include("port/fmt.jl")
include("port/conv.jl")
include("port/reshape.jl")       # submodule Reshape (self-contained); names re-exported below
include("port/escalc.jl")
include("port/mv_rorder.jl")      # rma_mv in R's arithmetic: default on for macOS arm64 when vecLib is found (R's libRlapack if present, else Julia translations of its routines), off elsewhere (METAFOR_MV_VECLIB=0 opts out, =1 forces)
include("port/nlminb_drmnf.jl")   # R's nlminb(): PORT routine DRMNF (submodule NlminbDrmnf)
include("port/optim_s2.jl")
include("port/rma_uni.jl")
include("port/rmath_nmath.jl")   # R's qgamma()/qchisq() and what they call (nmath), bit for bit on macOS arm64; used for the rma.ls scale CIs by refit
include("port/ls_rorder.jl")      # rma.ls (log link) in R's arithmetic: default on for macOS arm64 when vecLib is found (R's libRlapack if present, else Julia translations of its routines), off elsewhere (METAFOR_LS_VECLIB=0 opts out, =1 forces)
include("port/rma_ls_extras.jl")  # location-scale: link="identity", optbeta, randhet (JLFIX12)
include("port/uni_methods.jl")
include("port/rma_mh_peto.jl")
include("port/print_s5.jl")      # slice S5: R-identical text output
include("port/escalc_methods.jl")  # methods of the "escalc" class (submodule EscalcMethods)
include("port/rcontainers.jl")   # R-style rclass/head/attr/show for RList, RArray, RFactor, NamedVec
using .Reshape: to_long, to_table, to_wide, rcalc, blsplit, bldiag,
                RFrame, RFactor, RArray, RList, RFormula, MatrixColumn
using .EscalcMethods: EscalcFrame, EFactor, ECol, nrow, ncol, rownames, attr, setattr!, colattrs,
                      rsubset, cbind, rbind, aggregate, print_escalc, rclass

"""
    cmicalc(mi; method="exact")

Small-sample bias correction factor for standardized mean differences (R: `cmicalc`); `mi` are the
degrees of freedom. `method` is `"exact"` or `"approx"` (partial matching as in R), or `true` (exact) /
`false` (no correction, all ones). `correct` is an older name for the same argument and takes precedence
when given. NA is returned as `NaN`.
"""
cmicalc(mi; method="exact", correct=nothing) =
    _cmicalc(mi isa Real ? [float(mi)] : mi, correct === nothing ? method : correct)

# slice S3
include("port/optim_mv.jl")
include("port/vcalc.jl")
include("port/rma_mv.jl")
include("port/rma_mv_extras.jl")   # rma_mv: vccon, nearpd, restart helpers (JLFIX12)
include("port/robust.jl")

# slice S6
include("port/glmm_engine.jl")
include("port/bobyqa.jl")         # minqa::bobyqa (Powell's BOBYQA), stage 1 of glmer(); lane jl-bobyqa-r2-13dec
include("port/glmm_lme4.jl")      # lme4::glmer() emulation used by rma_glmm
include("port/glmm_lme4_exact.jl") # glmer() in lme4's own arithmetic: default on for macOS arm64 when R's libraries are found, off elsewhere (METAFOR_GLMM_VECLIB=0 opts out, =1 forces)
include("port/rma_glmm.jl")

# slices S4 and S7
include("port/plot_utils.jl")
include("port/funnel.jl")
include("port/forest.jl")
include("port/permutest.jl")
include("port/solnp.jl")            # Rsolnp::solnp() (submodule SolnpPort), JLFIX15
include("port/selmodel.jl")
include("port/sel_rorder.jl")       # selmodel in R's arithmetic: default on for macOS arm64 when vecLib is found (R's libRlapack if present, else Julia translations of its routines), off elsewhere (METAFOR_SEL_VECLIB=0 opts out, =1 forces)
include("port/optim_lbfgsb.jl")     # R optim(method="L-BFGS-B"): lbfgsb.c (submodule OptimLbfgsb), JLFIX15
include("port/conv_blue.jl")        # conv_fivenum method blue (metaBLUE) and the hook for the add-on MetaforEstmeansd, JLFIX15
include("port/forest_regplot_mv_selmodel.jl")  # forest/regplot for rma.mv and selmodel fits (before forest_trace.jl, regplot.jl)

# ---- Merged groups, in the order of their export lists. InfluenceFamily stays a submodule that is
# NOT used unqualified (it defines the same generics as uni_methods.jl); decision pending, see planning/overnight/MORNING.md.
export coef, vcov, fitted, residuals, nobs, df_residual, deviance, AIC, BIC, dfbetas, RmaList, SummaryRmaX, FitStats, PredictRma, Leave1outRma, rtext
export radial, labbe, baujat, llplot, qqnorm, regplot, forest_trace, forest_cumul_trace, addpoly_default, addpoly_rma,
       addpoly_predict, funnel_trace, plot_rma, plot_infl, plot_gosh, plot_cumul, plot_profile, forest_default_trace,
       funnel_default_trace
export matreg, Matreg, matreg_coef, matreg_vcov, matreg_sigma, matreg_AIC, matreg_BIC
export print_rma_glmm, SummaryGlmm, getmfopt, setmfopt, reset_mfopt, set_mfopt_raw, reporter, emmprep_args, emmprep,
       read_metadat

# plots
for f in ("plot_trace.jl", "plot_r_helpers.jl", "plot_render.jl", "radial.jl", "labbe.jl", "baujat.jl", "llplot.jl",
          "qqnorm_plot.jl", "regplot.jl", "forest_trace.jl", "forest_default.jl", "funnel_trace.jl",
          "funnel_extras.jl", "plot_rma.jl")
    include(joinpath("port", f))
end
# bias, influence, profile, permutest.rma.ls
include("port/bias.jl")
include("port/influence.jl")
include("port/profile.jl")
include("port/permutest_ls.jl")
include("port/profile_ls.jl")
include("port/profile_sel.jl")
# Public names of the bias and influence functions. The influence generics (leave1out, hatvalues, ...) stay qualified
# as InfluenceFamily.*; only the new name cumul is brought in unqualified (the pilot has no cumul).
using .InfluenceFamily: cumul
using .ProfileLikelihood: profile_rma_uni, profile_rma_mv
using .ProfileLikelihoodLs: profile_rma_ls
using .ProfileLikelihoodSel: profile_selmodel
using .PermutestLs: permutest_ls
export trimfill, regtest, ranktest, fsn, tes, hc, hettest, vif, cumul,
       profile_rma_uni, profile_rma_mv, profile_rma_ls, profile_selmodel, permutest_ls, profile
# matreg and glmm CM.EL, methods, utilities, datasets)
include("port/matreg.jl")
include("port/glmm_cmel.jl")
include("port/glmm_methods.jl")
include("port/options_util.jl")
include("port/datasets.jl")

# ---- Translation groups (tr_*). One file per group; where an older copy of the same code exists under another
# name (tr_list_rma_vcovmat.jl, tr_print_permutest_gosh_profile_selmodel.jl, tr_missing_plot_methods.jl,
# tr_selmodel_confint_plot.jl), only the group-named file is included. Two group files are thin wrappers that include
# tr_rma_model_object_utilities.jl and tr_print_rma_mv.jl.
include("port/tr_contrast_pair_vector_matrix_helpers.jl")
include("port/tr_deltamethod_and_se_generics.jl")
include("port/tr_rma_model_object_utilities_formula_model_matrix_update_simulate_.jl")
include("port/tr_list_rma_vcovmat_container_methods_and_as_data_frame_coercions.jl")
include("port/tr_matreg_methods.jl")
include("port/tr_print_rma_mv_R_style_text_output_for_multilevel_fits_.jl")
include("port/tr_confint_rma_mv.jl")
include("port/tr_other_rma_mv_extractor_diagnostic_methods.jl")
include("port/rma_mv_diagnostics.jl")
include("port/tr_r_style_printing_of_bias_heterogeneity_influence_results.jl")
include("port/tr_Missing_plot_methods_and_plot_family_exports.jl")
include("port/plot_rma_gosh_qq_rbase.jl")
include("port/tr_Printing_of_permutest_gosh_profile_selmodel_objects.jl")
include("port/tr_Selection_model_confint_and_plot.jl")
include("port/show_r.jl")        # R-style show methods and typed results (lane Jl-A)
include("port/robust_cs.jl")     # anova() and predict() of robust(clubSandwich = TRUE) fits: tests and degrees of freedom worked out afresh, as R does
include("port/cumul_bridge.jl")  # cumul results accepted by plot_cumul and forest_cumul_trace
include("port/plots_glmm.jl")    # forest, regplot and labbe for rma.glmm fits; baujat stub
include("port/emmprep.jl")       # emmprep(): reference grid (EmmGrid) and emmeans() for rma.uni, rma.ls, rma.mv, rma.glmm fits
include("port/uni_classes.jl")   # rma.uni methods on trimfill() and robust() results (R: classes on top of rma.uni); after all methods are defined
export contrmat, pairmat, vec2mat
export deltamethod, DeltaMethod, coef_deltamethod, vcov_deltamethod, print_deltamethod, se, se_rma
export formula_rma, model_matrix_rma, update_rma, simulate_rma, update_formula, deparse_formula, fit_call, RmaCall,
       rnorm_r, rcall
export tail, formula
export subset_list_rma, set_list_rma, head_list_rma, tail_list_rma, as_data_frame_list_rma, as_matrix_list_rma,
       as_vcovmat, vcov_mat, subset_vcovmat, format_vcovmat, as_data_frame_anova, as_data_frame_list_anova,
       format_list_anova, as_data_frame_confint, as_data_frame_list_confint, as_data_frame_vif, as_data_frame,
       as_matrix, anova_list, ListAnovaRma
export matreg_summary, matreg_print, matreg_confint, matreg_predict, MatregSummary, MatregConfint, MatregPredict
export rtext_mv, r_abbreviate
export confint_rma_mv, ConfintMvError
export rtext_fsn, rtext_regtest, rtext_ranktest, rtext_tes, rtext_hc, rtext_hettest, rtext_vif, rtext_infl
export plot_permutest, plot_vif, points_regplot, points, plot_rma_mv, plot_rma_glmm, qqnorm_rma_mv, qqnorm_rma_glmm, gosh,
       addpoly
export rtext_permutest, rtext_gosh, rtext_profile, rtext_selmodel, format_real
export confint_selmodel, plot_selmodel, SelmodelCIError, SelmodelConfint, ListSelmodelConfint
# R generic names for the class-dispatched methods (profile is exported with the influence and bias names). `plot` is a method
# of Metafor's own generic but is not exported, so `using Plots` alongside keeps its own. `formula` is exported (R users
# call formula(fit)); with `using StatsModels` as well, write `Metafor.formula` or `StatsModels.formula`.
export model_matrix, update, simulate, sigma
# typed results of the bias, influence, robust, profile and summary methods (show_r.jl) and of AIC/BIC (uni_methods.jl)
export RResult, TrimfillRma, RobustRma, RegtestResult, RanktestResult, FsnResult, TesResult, HcResult, HettestResult,
       CumulRma, InflRma, ProfileRma, SummaryRmaMv, SummarySelmodel, ICTable
# the bundled metadat datasets (datasets.jl)
export load_dataset, list_datasets, dataset_info, vcv_phylo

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
