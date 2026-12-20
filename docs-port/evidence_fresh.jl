# SPDX-License-Identifier: GPL-2.0-only
# Fresh evidence records (Phase 1 and Phase 2 runs of December 2026) wired into the generator.
#
# The records are the files written by the fresh comparison runs against R 5.3-4, unchanged, in the format of evidence.jl. They are READ FROM
# THEIR OWN FOLDERS under planning/w5 (FRESH_SOURCES below; METAFOR_W5 moves the root), so a record that is rewritten later is picked up by the next
# build. evidence_fresh/ holds copies for a checkout that has no planning folder (used only when the original is missing, and logged). One record
# is not a file but a run log: the clubSandwich comparison (jl-fits-club); club_record() turns its log into a record in the same format.
# The old records stay in evidence.jl (and in EVIDENCE_OLD). Rules applied here, in this order:
#   1. A name that a fresh record covers is taken out of the old record that held it. An old record with no name left is dropped;
#      an old record with names left stays, with a note in its title, and is judged by its own old figures as before.
#   2. A name sits in exactly one displayed group. Where two fresh records cover the same name, FRESH_OWNER says which record keeps it
#      (else the record that comes first in FRESH_SOURCES); the other record's figures are added to the keeper's note, so nothing is lost,
#      and the other record is remembered in SECOND_OF. gen.jl then gives the name the WEAKEST label among all the records that cover it.
#   3. The fresh records are placed where the old record they replace stood.
# Two record files use the same id: FRESH_RENAME gives the later one a new id (the figures are not touched).
# No rule that decides a label is touched here: the fresh records go through group_kind() like every other record.
# Re-run: see docs-port/integrate_fresh.sh (builds to a temporary folder and writes the label counts).

using JSON

const EVIDENCE_OLD = copy(EVIDENCE)
# 16 Dec 2026 (lane L2): commit and basis sentence of the records rerun with the lme4-order path of rma_glmm
const L2_COMMIT = "0800ed7"   # merge C: the lanes were rerun on the merged tree (its Julia source is the same in every later commit of merge C)
const L2_BASIS = " BASIS OF THE 16 DECEMBER RERUN: every figure was measured on macOS arm64, where the glmer() fits of rma_glmm use lme4's own order of arithmetic by default (METAFOR_GLMM_VECLIB not set; Julia commit $(L2_COMMIT)) and rma_mv uses R's order of arithmetic by default. On other systems these paths are off and the earlier arithmetic is used; the comparison with R behind this record was not run there. METAFOR_GLMM_VECLIB=0 opts out and =1 opts in."
# 19 Dec 2026 (merge E): commit and basis sentence of the five lanes rerun on the merged tree (fits, argument sweep, update and simulate, simulate, fit printing)
const E_COMMIT = "c43e2ee"
const E_BASIS = " BASIS OF THE 19 DECEMBER RERUN: every figure was measured on macOS arm64, where rma.ls fits (location-scale fits of rma_uni) follow R's order of arithmetic by default (METAFOR_LS_VECLIB not set; Julia commit $(E_COMMIT)), rma_mv uses R's order of arithmetic by default and the glmer() fits of rma_glmm use lme4's own order of arithmetic by default. On other systems, or where vecLib or R's own libRlapack is not found, these paths are off and the earlier arithmetic is used; the comparison with R behind this record was not run there. METAFOR_LS_VECLIB=0 opts out and =1 opts in."
const W5 = get(ENV, "METAFOR_W5", joinpath(PLAN, "w5", "julia-merge-e-19dec", "w5view"))   # merge E (19 Dec 2026): the view of merge D with the records of the ten lanes of the rma.ls work (17 Dec 2026, local commit 402c0dd) and of the five lanes rerun on the merged tree (19 Dec 2026) laid over the old ones, planning/w5/julia-merge-e-19dec/scripts/make_view_e.py; before: merge D view   # merge D (17 Dec 2026): the view of merge C with three record files replaced by new copies (update, model utils: rerun of the update lane; plots: labbe_lty_fresh), planning/w5/julia-merge-d-16dec/scripts/make_records_view.py; before: merge C view (planning/w5/julia-merge-c-16dec/w5view)   # merge C (16 Dec 2026): the same eight lanes rerun on the merged tree, same view builder (planning/w5/julia-merge-c-16dec/rerun/scripts/build_view.py, view in planning/w5/julia-merge-c-16dec/w5view); before:   # 16 Dec 2026 (lane L2): the view below with the seven lane folders rerun on macOS arm64 with the default lme4-order path of rma_glmm replaced (planning/w5/julia-l2-build-16dec, scripts/build_view.py; mh, fits, result classes, text and formula utilities, list.rma coercions, plot data, emm core); before:   # 14 Dec 2026: the lane folders rerun on commit c37b705 (planning/w5/docs-wire-jl-14dec, scripts/build_view.py), with the objects lane replaced by its rerun with one name-map entry added (planning/w5/docs-wire-jl-14dec-b) and the fit-printing lane replaced by its rerun on commit 785d036 (planning/w5/jl-fitprints-rerun-14dec, copied to docs-wire-jl-14dec-d/fitprints with the wording of its "Matched by Julia" and Source lines corrected); every other folder of planning/w5 is linked in unchanged
# (path under W5, lane); the order is the order of the keeper rule above
# post-fix rerun lane => the lane of the first comparison it replaces (the tables below are keyed by the first lane)
const _R9_BASE = Dict("jl-lastnames-r2" => "jl-lastnames", "jl-resid-influence-allclasses-r2" => "jl-resid-influence-allclasses",
                      "jl-predict-confint-allclasses-r2" => "jl-predict-confint-allclasses", "jl-update-simulate-allclasses-r2" => "jl-update-simulate-allclasses",
                      "jl-fit-prints-sel-r2-r2" => "jl-fit-prints-sel-r2", "jl-matrix-helpers-r2-r2" => "jl-matrix-helpers-r2",
                      # round 11: the third runs (r3) supersede the -r2 ones above
                      "jl-lastnames-r3" => "jl-lastnames", "jl-resid-influence-allclasses-r3" => "jl-resid-influence-allclasses",
                      "jl-fit-prints-sel-r2-r3" => "jl-fit-prints-sel-r2", "jl-matrix-helpers-r2-r3" => "jl-matrix-helpers-r2")
# round 12 (6 Dec 2026): eight post-fix reruns replace the records of the same comparisons. The tables of the earlier rounds (renames, owners, wording rules, notes) are keyed by the
# lane of the record that is replaced, so a round 12 lane is read through the lane it supersedes (_R12_PREV); the record ids lose the suffix _r2 / _r3 / _r4 that the new files add.
const _R12_PREV = Dict("jl-resid-influence-allclasses-r4" => "jl-resid-influence-allclasses-r3", "jl-w2-listrma-coercion-thin-r2" => "jl-w2-listrma-coercion-thin",
                       "jl-w2-plot-data-thin-r2" => "jl-w2-plot-data-thin", "jl-w2-summary-sel-matreg-objects-r2" => "jl-w2-summary-sel-matreg-objects",
                       "jl-w2-escalc-frame-containers-r2" => "jl-w2-escalc-frame-containers", "jl-w2-result-classes-r3" => "jl-w2-result-classes-r2",
                       "jl-w2-text-formula-utils-r3" => "jl-w2-text-formula-utils-r2", "jl-argsweep-r3" => "jl-argsweep-r2")
_r12id(lane::AbstractString, id::AbstractString) = lane in keys(_R12_PREV) || occursin(r"-r\d$", lane) && endswith(id, r"_fresh_r\d") ? replace(String(id), r"_r\d$" => "") : String(id)
_L0(lane) = get(_R9_BASE, lane, lane)
const FRESH_SOURCES = [("jl-escalc-j24/evidence-jl-escalc-fresh.jl", "jl-escalc-j24"),
                       ("jl-helpers-reshape-j24/evidence-jl-helpers-reshape-fresh.jl", "jl-helpers-reshape-j24"),
                       ("jl-mh-methods-j24/evidence-jl-mh-methods-fresh.jl", "jl-mh-methods-j24"),
                       ("jl-influence-bias-j24/evidence-jl-influence-bias-fresh.jl", "jl-influence-bias-j24"),
                       ("../../docs-wire-jl-16dec-l3b/records/evidence-jl-l3-infl-16dec-fresh.jl", "jl-l3-infl-16dec"),   # 16 Dec 2026 (lane L3): rerun on macOS arm64 with the default R-order path (no environment variable), new record copy, replaces the record(s) of the lane above
                       ("jl-robust-profile-j24/evidence-jl-robust-profile-fresh.jl", "jl-robust-profile-j24"),
                       ("jl-matreg-deep-postfix-13dec/run/matreg/evidence-jl-matreg-postfix-13dec-fresh.jl", "jl-matreg-postfix-13dec"),   # 13 Dec 2026: post-fix rerun, not blind, of the Julia side only on commit b0a18f4 (clean export); matreg, matreg_predict, bldiag, blsplit; replaces those four records of the lane above (robust and profile stay)
                       ("jl-conv-fivenum-j24/evidence-jl-conv-fivenum-fresh.jl", "jl-conv-fivenum-j24"),
                       ("jl-matreg-methods-fix1-j24/evidence-jl-matreg-methods-fresh-fix1.jl", "jl-matreg-methods-fix1-j24"),     # 5 Dec 2026: coef, vcov, sigma, AIC, BIC of matreg fits
                       ("jl-model-utils-fix1-j24/evidence-jl-model-utils-fresh-fix1.jl", "jl-model-utils-fix1-j24"),             # 5 Dec 2026 (Day 4): formula, model.matrix, update, simulate, rnorm, set.seed, refused plot methods
                       ("jl-listrma-fix1-j24/evidence-jl-listrma-fresh-fix1.jl", "jl-listrma-fix1-j24"),                         # 5 Dec 2026 (Day 4): list.rma / vcovmat containers, as.data.frame coercions
                       ("jl-bias-infl-prints-r2-fix1-j23/evidence-jl-bias-infl-prints-fresh-fix1.jl", "jl-bias-infl-prints-r2-fix1-j23"),   # round 13 (7 Dec 2026): post-fix rerun, not blind; replaces the 5 Dec record: rtext_* printing of bias / influence results, subset_list_rma
                       ("../../docs-wire-jl-16dec-l1c/records/evidence-jl-l1-bias-infl-prints-16dec-fresh.jl", "jl-l1-bias-infl-prints-16dec"),   # 16 Dec 2026 (lane L1): new record copy of the records of the lane above that carry a set-aside case, with the tolerance written as a token; the old records are dropped below (same ids)
                       ("jl-tolerance-records-r2-13dec/evidence-jl-rtext-hettest-fresh-r2-13dec.jl", "jl-rtext-hettest-13dec"),   # 12 Dec 2026: rtext_hettest post-fix rerun on commit c728c1d (clean export) with the tolerance written as tokens; replaces the rtext_hettest record of the lane above (the other names of that lane stay)
                       ("jl-fit-prints-sel-r2-r3-fix1-j24/evidence-jl-fit-prints-sel-fresh-r3-fix1.jl", "jl-fit-prints-sel-r2-r3-fix1-j24"),   # round 11 (6 Dec 2026): third run on the current source, supersedes the -r2-r2 record (5 Dec 2026, round 6, clean redo; the first jl-fit-prints-sel folder is not used): rtext of fits, confint_rma_mv / selmodel, plot_selmodel, plot_permutest, points_regplot, addpoly
                       ("../../docs-wire-jl-16dec-l1c/records/evidence-jl-l1-fit-prints-16dec-fresh.jl", "jl-l1-fit-prints-16dec"),   # 16 Dec 2026 (lane L1): new record copy of the records of the lane above that carry a set-aside case, with the tolerance written as a token; the old records are dropped below (same ids)
                       ("jl-matrix-helpers-r2-r3-fix1-j24/evidence-jl-matrix-helpers-fresh-r3-fix1.jl", "jl-matrix-helpers-r2-r3-fix1-j24"),   # round 11 (6 Dec 2026): third run on the current source, supersedes the -r2-r2 record (5 Dec 2026, round 6, clean redo; the first jl-matrix-helpers folder is not used): contrmat, pairmat, vec2mat, cmicalc, se, se_rma, getmfopt
                       ("jl-fits-j24/evidence-jl-fits-fresh.jl", "jl-fits-j24"),
                       ("jl-numderiv-postfix-13dec/run/fits/evidence-jl-fits-postfix-13dec-fresh.jl", "jl-fits-postfix-13dec"),   # 13 Dec 2026: post-fix rerun, not blind, of the Julia side only on commit b0a18f4 (clean export); permutest and rma.mv records of the fits comparison; replaces those two records of the lane above (the others stay)
                       ("../../docs-wire-jl-16dec-l3b/records/evidence-jl-l3-fits-16dec-fresh.jl", "jl-l3-fits-16dec"),   # 16 Dec 2026 (lane L3): rerun on macOS arm64 with the default R-order path (no environment variable), new record copy, replaces the record(s) of the lane above
                       ("jl-plots-j24/evidence-jl-plots-fresh.jl", "jl-plots-j24"),
                       ("jl-resid-influence-allclasses-r4-j24/evidence-jl-resid-influence-allclasses-fresh-r4.jl", "jl-resid-influence-allclasses-r4-j24"),   # round 12 (6 Dec 2026): fourth run, supersedes the third run (same counts); earlier: third run (round 11, one harness fix) and the -r2 record (5 Dec 2026, round 7): residuals ... ranef on all six model classes
                       ("../../docs-wire-jl-16dec-l3b/records/evidence-jl-l3-resid-16dec-fresh.jl", "jl-l3-resid-16dec"),   # 16 Dec 2026 (lane L3): rerun on macOS arm64 with the default R-order path (no environment variable), new record copy, replaces the record(s) of the lane above
                       ("jl-predict-confint-allclasses-r2-j24/evidence-jl-predict-confint-allclasses-fresh-r2.jl", "jl-predict-confint-allclasses-r2-j24"),   # 5 Dec 2026 (round 7): predict, confint, anova, coef, vcov, fitstats, logLik, AIC, BIC, summary on all six classes
                       ("jl-update-simulate-allclasses-r2-j24/evidence-jl-update-simulate-allclasses-fresh-r2.jl", "jl-update-simulate-allclasses-r2-j24"),
                       ("../../docs-wire-jl-16dec-l1c/records/evidence-jl-l1-update-simulate-16dec-fresh.jl", "jl-l1-update-simulate-16dec"),   # 16 Dec 2026 (lane L1): new record copy of the records of the lane above that carry a set-aside case, with the tolerance written as a token; the old records are dropped below (same ids)
                       ("jl-simulate-allclasses-r2-12dec/evidence-jl-simulate-allclasses-fresh-r2-12dec.jl", "jl-simulate-allclasses-r2-12dec"),   # 12 Dec 2026: fresh record of the simulate comparison with the tolerance written as rtol tokens (user decision); replaces the simulate record of the lane above (update, formula, model_matrix, rnorm_r stay with that lane)
                       ("jl-lastnames-r3-fix1-j24/evidence-jl-lastnames-fresh-r3-fix1.jl", "jl-lastnames-r3-fix1-j24"),   # round 11 (6 Dec 2026): third run on the current source, same counts as -r2, supersedes it (5 Dec 2026, round 7): 32 names that had no R evidence (deltamethod family, datasets, list/frame helpers, se_rma, rtext_*, format helpers)
                       ("../../docs-wire-jl-16dec-l1c/records/evidence-jl-l1-lastnames-16dec-fresh.jl", "jl-l1-lastnames-16dec"),   # 16 Dec 2026 (lane L1): new record copy of the records of the lane above that carry a set-aside case, with the tolerance written as a token; the old records are dropped below (same ids)
                       ("jl-tolerance-records-r2-13dec/evidence-jl-format-real-fresh-r2-13dec.jl", "jl-format-real-13dec"),   # 12 Dec 2026: format_real post-fix rerun on commit c728c1d (clean export) with the tolerance written as tokens; replaces the format_real record of the lane above (the other names of that lane stay)
                       # round 10 (6 Dec 2026): six wide comparisons, appended after the round 9 ones, so a name that an earlier record covers stays with that record and the weakest label wins
                       ("jl-w2-result-classes-r4-j24/evidence-jl-w2-result-classes-r4-j18-fresh.jl", "jl-w2-result-classes-r4-j24"),   # round 13: post-fix rerun, not blind; 23 result types
                       ("jl-trimfill-deep-postfix-13dec/run/evidence-jl-trimfill-postfix-13dec-fresh.jl", "jl-trimfill-postfix-13dec"),   # 13 Dec 2026: post-fix rerun, not blind, of the Julia side only on commit b0a18f4 (clean export); TrimfillRma only (same counts, corrected cause text); optional lane, integrated 13 Dec 2026 after the independent review
                       ("jl-regtestresult-deep-postfix-13dec/run/result-classes/evidence-jl-regtestresult-postfix-13dec-fresh.jl", "jl-regtestresult-postfix-13dec"),   # 13 Dec 2026: post-fix rerun, not blind, of the Julia side only on commit b0a18f4 (clean export); RegtestResult only; replaces that record of the lane above (the other 22 result types stay)
                       ("jl-matreg-selconfint-r2-12dec/reporter/evidence-jl-w2-text-formula-utils-r4-12dec-fresh.jl", "jl-text-formula-utils-r4-12dec"),   # 12 Dec 2026 post-fix rerun (folder jl-matreg-selconfint-r2-12dec/reporter), replaces the j24 run of the same comparison;   # round 13: post-fix rerun, not blind; text, formula and utility helpers
                       ("../../julia-mhfix-16dec/records/evidence-jl-mhfix-emm-16dec-fresh.jl", "jl-mhfix-emm-16dec"),   # 16 Dec 2026: emmprep and emmprep_args of the text-and-formula comparison after emmprep() handles rma.mh and rma.peto fits; replaces those two records of the lane above (same ids)
                       ("jl-w2-listrma-coercion-thin-r3-j24/evidence-jl-w2-listrma-coercion-thin-r3-j21-fresh.jl", "jl-w2-listrma-coercion-thin-r3-j24"),   # round 13: post-fix rerun, not blind; coercions of list.rma-like results, vcov_mat, matreg predict and sigma
                       ("jl-plot-class-errors-r2-12dec/evidence-jl-plot-class-errors-r2-12dec.jl", "jl-plot-class-errors-r2-12dec"),   # 12 Dec 2026 post-fix rerun (folder jl-plot-class-errors-r2-12dec), replaces the j24 run of the same comparison;   # round 12: post-fix rerun, supersedes the first comparison;                           # plot data of 22 thinly covered plot names
                       ("jl-matreg-selconfint-r2-12dec/objects/evidence-jl-w2-summary-sel-matreg-objects-12dec-fresh.jl", "jl-summary-sel-matreg-objects-12dec"),   # 12 Dec 2026 post-fix rerun (folder jl-matreg-selconfint-r2-12dec/objects), replaces the j24 run of the same comparison;   # round 13: post-fix rerun, not blind; summary, call, selmodel confint and matreg objects
                       ("../../docs-wire-jl-16dec-l3b/records/evidence-jl-l3-objects-16dec-fresh.jl", "jl-l3-objects-16dec"),   # 16 Dec 2026 (lane L3): rerun on macOS arm64 with the default R-order path (no environment variable), new record copy, replaces the record(s) of the lane above
                       ("jl-l2-objects-16dec-s3/evidence-jl-l2-objects-16dec-fresh-s3.jl", "jl-l2-objects-16dec"),   # merge E (19 Dec 2026): the record of the rerun of 17 Dec 2026 (local commit 402c0dd), read through the view; before: ../../julia-merge-c-16dec/rerun/records/evidence-jl-l2-objects-16dec-fresh.jl   # 16 Dec 2026 (lane L2): rerun on macOS arm64 with the default lme4-order path of rma_glmm (no environment variable), new record copy, replaces the record(s) of the lane above
                       ("jl-w2-escalc-frame-containers-r3-fix1-j24/evidence-jl-w2-escalc-frame-containers-r3-fresh-j21.jl", "jl-w2-escalc-frame-containers-r3-fix1-j24"),   # round 13: post-fix rerun, not blind; escalc, frame, factor and container classes
                       # round 11 (6 Dec 2026): appended after round 10, so a name that an earlier record covers stays with that record and the weakest label wins
                       ("jl-w2-glmm-permls-gosh-r2-j24/evidence-jl-w2-glmm-permls-gosh-r2-fresh.jl", "jl-w2-glmm-permls-gosh-r2-j24"),   # 10 Dec 2026: permutest of location-scale models (permutest_ls_fresh); replaces the 22-case lane-report record permutest_ls of evidence.jl by name
                       ("jl-mv-cholesky-r2-j24/evidence-jl-mv-cholesky-fresh.jl", "jl-mv-cholesky-r2-j24"),                                         # Cholesky residuals and NA rows of rma.mv fits (confirmation rerun; the first run's source changed during it)
                       ("jl-progbar-j24/evidence-jl-progbar-fresh.jl", "jl-progbar-j24"),                                                              # progbar / parallel / ncpus / cl arguments of the influence functions
                       ("jl-emmprep-r3-fix1-j24/evidence-jl-emmprep-r3-fresh-fix1.jl", "jl-emmprep-r3-fix1-j24"),                                                  # emmprep and emmeans: post-fix rerun of 7 Dec 2026, not blind (replaces jl-emmprep)
                       ("jl-emm-deep-postfix-13dec/run/core/evidence-jl-emm-postfix-13dec-core-fresh.jl", "jl-emm-core-postfix-13dec"),   # 13 Dec 2026: post-fix rerun, not blind, of the Julia side only on commit b0a18f4 (clean export); emmprep and emmeans core and extra cases; replaces every record of the lane above
                       ("jl-predict-print-r2-12dec/evidence-jl-argsweep-fresh-r4-12dec.jl", "jl-predict-print-r2-12dec"),   # 12 Dec 2026 post-fix rerun of the whole sweep (folder jl-predict-print-r2-12dec; the folders jl-regplot-digits-r2-12dec and jl-matreg-selconfint-r2-12dec/argsweep hold two more runs of the same sweep on the same source, with the same verdicts, and are not read twice) replaces the j26 run;   # 11 Dec 2026 post-fix rerun of the whole sweep (folder jl-argsweep-regtest-r2-j26) replaces the j23 run; the j23 file only lists the functions and the number of R calls per function
                       ("jl-selmodel-fmtt-r3-13dec/evidence-jl-argsweep-fresh-r4-13dec.jl", "jl-selmodel-fmtt-r3-13dec"),   # 12 Dec 2026 post-fix rerun (not blind) of the two argument sweeps fmtt and plot.rma.uni.selmodel after commit c728c1d (folder jl-selmodel-fmtt-r3-13dec); its two records replace argsweep_fmtt_fresh and argsweep_plot_selmodel_fresh of the 12 Dec run (_ARGSWEEP_13DEC_IDS), every other record of the sweep stays with the 12 Dec run
                       ("jl-docs-wire-j26-11dec/evidence-jl-j25fixes-fresh-r4-j26.jl", "jl-j25fixes-r4-j26"),
                       ("jl-l3-j25-16dec-s3/evidence-jl-l3-j25-16dec-fresh-s3.jl", "jl-l3-j25-16dec"),   # merge E (19 Dec 2026): the record of the rerun of 17 Dec 2026 (local commit 402c0dd), read through the view; before: ../../docs-wire-jl-16dec-l3b/records/evidence-jl-l3-j25-16dec-fresh.jl   # 16 Dec 2026 (lane L3): rerun on macOS arm64 with the default R-order path (no environment variable), new record copy, replaces the record(s) of the lane above
                       ("jl-notcovered-r3-j25/evidence-jl-notcovered-fresh.jl", "jl-notcovered-r3-j25"),   # 11 Dec 2026: robust(rma.mv) methods, unnamed coefficients, emmeans specs, coef(summary) of rma.ls / rma.mh / rma.peto (post-fix rerun; the first record of this comparison on the site)                                                  # argument sweep (round 13 rerun), rewritten to one record per Julia name (argsweep_records below)
                       ("jl-port-records-19dec/evidence-jl-anova-more-models-19dec-fresh.jl", "jl-port-records-19dec"),   # 19 Dec 2026: anova with more than two models (30 live-R cases); the record file is the tracked copy in evidence_fresh/ (made in docs-port/records/port-records-19dec/anova-more-models)
                       ("jl-p100-ruled-20dec/evidence-jl-sel-identical-inputs-ruled-20dec-fresh.jl", "jl-p100-ruled-20dec"),   # 20 Dec 2026 (owner ruling B1): the comparison with identical inputs on both sides for S_negexppow/confint and S_halfnorm/profile; the record file is the tracked copy in evidence_fresh/ (made in docs-port/records/ruled-p100/b1-sel-identical-inputs)
                       ("jl-p100-profile2-20dec/evidence-jl-profile2-20dec-fresh.jl", "jl-p100-profile2-20dec"),   # 20 Dec 2026 (lane jl-p100-profile2): profile() plot output, parallel / ncpus and rma.mv profiles by component (59 live-R cases, identical inputs); the record file is the tracked copy in evidence_fresh/ (made in docs-port/records/p100/profile2)
                       ("jl-p100-profile2-ls17-20dec/evidence-jl-profile-ls-exact17-20dec-fresh.jl", "jl-p100-profile2-ls17-20dec")]   # 20 Dec 2026 (lane jl-p100-profile2): the 5 profile.rma.ls cases of the argument sweep with identical 17-digit inputs; the record file is the tracked copy in evidence_fresh/ (made in docs-port/records/p100/profile-ls-exact17)
# Round 9 (6 Dec 2026): the six lanes ending in -r2 above are post-fix reruns (the Julia code was changed after the first comparison, with the failing cases in view; R was not rerun).
# Each SUPERSEDES the record of the same comparison from 5 Dec 2026 at the same place in this list; the first record is no longer read. _R9_BASE gives the 5 Dec lane
# name that the round 6 and round 7 tables below (renames, wording rules, notes) are keyed by.
# the id of a record that two files both use: (lane, id) => the new id of the later file's record
# lanes left out of this build (METAFOR_FRESH_SKIP="jl-fits,jl-plots,jl-fits-club"): only for the before/after label counts of integrate_fresh.sh
const FRESH_SKIP = Set(String.(split(get(ENV, "METAFOR_FRESH_SKIP", ""), ','; keepempty = false)))
# 20 Dec 2026 (merge p100): the records of the six lanes rerun by lane jl-p100-a on local commit 5fedd0e (jl-merge-g2-20dec) on macOS arm64 with the default paths are read from their tracked
# copies under docs-port/records/p100 (pinned in check.jl) instead of the lane's own file; the stored R results, runners and comparison scripts of those lanes are unchanged. The copy must hold
# exactly the ids of the lane's file (the build STOPS otherwise); the drops below then apply to it as to the lane's own records. For the fit-printing lane only rtext_fresh is read from its copy
# (records/p100/print-token: the same record with the tolerance of its comparison script written as a token, 44 of 44 as before); the lane's other records stay as they were (owner question jg2 Q9
# on repointing the fit-printing, last-names and residual records is not ruled).
const P100_COPIES = Dict("jl-w2-result-classes-r4-j24" => ("rerun/result-classes/evidence-jl-w2-result-classes-r4-j18-fresh.jl", nothing),
                         "jl-matrix-helpers-r2-r3-fix1-j24" => ("rerun/matrix-helpers/evidence-jl-matrix-helpers-fresh-r3-fix1.jl", nothing),
                         "jl-text-formula-utils-r4-12dec" => ("rerun/text-formula-utils/evidence-jl-w2-text-formula-utils-r4-12dec-fresh.jl", nothing),
                         "jl-l2-objects-16dec" => ("rerun/l2-objects/evidence-jl-l3-objects-16dec-fresh.jl", nothing),
                         "jl-w2-listrma-coercion-thin-r3-j24" => ("rerun/list-coercion/evidence-jl-w2-listrma-coercion-thin-r3-j21-fresh.jl", nothing),
                         "jl-fits-j24" => ("rerun/fits/evidence-jl-fits-fresh.jl", nothing),
                         "jl-fit-prints-sel-r2-r3-fix1-j24" => ("print-token/evidence-print-token-p100-fresh.jl", ["rtext_fresh"]))
const P100_SRC = ". The figures of this record come from a rerun of the Julia side on 20 December 2026 on local commit 5fedd0e on macOS arm64 with the default paths (a copy of the record is kept with the site's records)"
const P100_BASIS = " BASIS OF THE 20 DECEMBER RERUN: every figure was measured on macOS arm64, where rma.ls fits, continuous selection models, rma.mv and the glmer() fits of rma_glmm follow R's order of arithmetic by default. On other systems, or where vecLib or R's own libRlapack is not found, the earlier arithmetic is used and the comparison with R behind this record was not run there."
# 20 Dec 2026 (merge p100, owner ruling B1): the record of the new comparison with identical inputs (selmodel_identical_inputs_fresh) says that the two older cases are shown as replaced by it.
# In the rerun of 20 Dec 2026 both older cases match R (records/p100/rerun/fits), so nothing is replaced; the sentence is reworded here, in the text the generator reads (the record file is not edited).
const B1_OLD = "the two older cases are shown as replaced by this comparison, not set aside."
const B1_NEW = "the two older cases were to be shown as replaced by this comparison (not set aside); in the rerun of the older comparison on 20 December 2026 (Julia commit 5fedd0e, macOS arm64, default paths, inputs and R results of that comparison unchanged) both older cases match R as well, so nothing is replaced and this comparison is shown as further evidence."
const FRESH_RENAME = Dict(("jl-fits", "robust_fresh") => "robust_fits_fresh", ("jl-fits", "profile_fresh") => "profile_fits_fresh",
                          # round 7 (5 Dec 2026): jl-model-utils (earlier in FRESH_SOURCES) already uses these four ids; the later, all-class record gets a new id (figures not touched)
                          ("jl-update-simulate-allclasses", "update_fresh") => "update_allclasses_fresh",
                          ("jl-update-simulate-allclasses", "simulate_fresh") => "simulate_allclasses_fresh",
                          ("jl-update-simulate-allclasses", "formula_fresh") => "formula_allclasses_fresh",
                          ("jl-update-simulate-allclasses", "rnorm_r_fresh") => "rnorm_r_allclasses_fresh",
                          # the last-names comparison repeats four ids of the fit-printing and matrix-helper records (earlier in FRESH_SOURCES)
                          ("jl-lastnames", "se_rma_fresh") => "se_rma_lastnames_fresh", ("jl-lastnames", "rtext_profile_fresh") => "rtext_profile_lastnames_fresh",
                          ("jl-lastnames", "rtext_selmodel_fresh") => "rtext_selmodel_lastnames_fresh", ("jl-lastnames", "points_regplot_fresh") => "points_regplot_lastnames_fresh")
# round 10 (6 Dec 2026): three of the new wide records repeat ids of earlier records (earlier in FRESH_SOURCES); the later one gets a new id (figures not touched)
for (lane, suf, names) in (("jl-w2-text-formula-utils-r2", "textutils", ["formula", "formula_rma", "update_formula", "deparse_formula", "r_abbreviate", "rtext", "rtext_infl", "rtext_ranktest", "rtext_tes",
                                                                       "rclass", "rwidth", "attr", "setattr_bang", "colattrs", "fit_call", "set_seed", "rnorm_r"]),
                           ("jl-w2-listrma-coercion-thin", "coercion", ["as_data_frame", "as_data_frame_list_rma", "as_data_frame_confint", "as_data_frame_list_confint", "as_data_frame_anova",
                                                                       "as_data_frame_list_anova", "anova_list", "format_list_anova", "as_data_frame_vif", "as_matrix", "as_matrix_list_rma", "head_list_rma",
                                                                       "tail_list_rma", "subset_list_rma", "vcov_mat", "subset_vcovmat", "format_vcovmat", "matreg_predict", "matreg_sigma"]),
                           ("jl-w2-summary-sel-matreg-objects", "objects", ["confint_rma_mv", "confint_selmodel"]))
    for n in names; FRESH_RENAME[(lane, "$(n)_fresh")] = "$(n)_$(suf)_fresh"; end
end
# the plot-data records carry the id suffix _w2_fresh; the site's check refuses names that start with a work-package letter and number, so they get _data_fresh (no id of the other records ends so)
_r10id(lane::AbstractString, id::AbstractString) = lane == "jl-w2-plot-data-thin" ? replace(id, r"_w2_fresh$" => "_data_fresh") : String(id)
# a name in a record that is not an export of the package (round 7): the summary record names summary(), which is Base.summary extended by the package, so
# there is no page for it. The results of summary() are the exported summary types; the record is attached to the two that the print record already
# covers (the keeper rule and the weakest-label rule then apply as for any shared name). Only the name list changes, no figure.
const FRESH_NAME_MAP = Dict(("jl-predict-confint-allclasses", "summary") => ["SummaryRma", "SummaryRmaX"])
# names covered by two fresh records: the record that keeps the name (every other overlap goes to the first record in FRESH_SOURCES)
# 4 Dec 2026: the group record methods_fresh was split into one record per function (planning/w5/jl-mh-methods/gen-evidence.py). Its 31 fit cases are
# calls of rma.uni() and rma.mv(), so that record names those two functions; the fits records stay their keepers. conv_fivenum has a 10-call record
# from the escalc run and the 76-call record of its own lane; the larger one keeps the name.
const FRESH_OWNER = Dict("bldiag" => "reshape_bldiag", "blsplit" => "reshape_blsplit", "weights" => "infl_weights_fresh",
                         "rma_uni" => "rma_uni_fits_fresh", "rma_mv" => "rma_mv_fits_fresh", "conv_fivenum" => "conv_fivenum_fresh")
# round 10: the independent check of the coercion comparison reads its record ids as "replace, do not add" for the names that the earlier list/coercion comparison also covered; the new record is displayed (the earlier one goes to its note)
for n in ("as_data_frame", "as_data_frame_list_rma", "as_data_frame_confint", "as_data_frame_list_confint", "as_data_frame_anova", "as_data_frame_list_anova", "anova_list", "format_list_anova",
          "as_data_frame_vif", "as_matrix", "as_matrix_list_rma", "head_list_rma", "tail_list_rma", "vcov_mat", "subset_vcovmat", "format_vcovmat")
    FRESH_OWNER[n] = "$(n)_coercion_fresh"
end
# 12 Dec 2026: result types that a methods record lists only as loose members (no figures of their own) while the comparison of the type itself is itemised in its own record.
# The first record in FRESH_SOURCES keeps a name, so the methods record kept the type name as "Group member, not itemised" and the type's own record was dropped (its figures went to the note).
# The type's own record keeps its name here, as for the names above; the methods record is remembered in SECOND_OF, so the weakest label of the two still wins.
for n in ("AnovaLRT", "RmaList")
    FRESH_OWNER[n] = "$(n)_fresh"
end
# 19 Dec 2026: the same rule for the other six result types and helpers that a methods or print record lists only as loose members while their own comparison is itemised in a
# record of their own (AnovaWald_fresh 49 cases, Confint_fresh 89, FitStats_fresh 84, PredictRma_fresh 118, SummaryGlmm_fresh 14, rtext_fresh 44). All six are listed, whether their own
# record is clean or not: the name then carries the weakest label of its own record and of the record that lists it as a member (SECOND_OF), not "Group member, not itemised".
for n in ("AnovaWald", "Confint", "FitStats", "PredictRma", "SummaryGlmm", "rtext")
    FRESH_OWNER[n] = "$(n)_fresh"
end
const RESIDUAL_SUFFIX = " (names the fresh run did not cover)"
const FRESH_IDS = Set{String}()
const FRESH_LOG = String[]                       # what changed, for the build summary
const OLD_TITLE_FRESH = Dict{String,Vector{String}}()   # old group title => ids of the fresh records that replaced (part of) it
const FRESH_ALIAS = Dict{String,String}()        # old id => the fresh id that stands for it in sentences that name the old id
const SECOND_OF = Dict{String,Vector{Ev}}()      # name => the fresh records that also cover it but do not display it (weakest label wins)
const FRESH_ALL = Ev[]                           # every fresh record as read (before names are moved), for the audit
const FRESH_LANE = Dict{String,String}()         # fresh id => the folder (lane) it was read from
const FRESH_SOURCE_FILE = Dict{String,String}()  # fresh id => the file or log it was read from

# wording only: where a record names the Julia version as "port" without the words "the port" (which the site's wording filter already turns
# into plain words), say "Julia". No figure is changed.
const _FRESH_WORDS = r"(?<!the )(?<!The )(?<!Julia )\bport\b"
# 4 Dec 2026: the records of the reruns name the project's own report files (FIXES-julia.md item 5, REPORT-jl-robust-profile.md item 3) and a test
# file (runtests_w5_wp4_plots.jl) as the source of a cause. A reader of the site cannot open those, and check.jl refuses such names on a page,
# so the name is replaced by plain words here. Wording only: no figure, case id or cause is changed, and the record files stay as written.
const _FRESH_FILE = r"\b(?:FIXES|REPORT)-[A-Za-z0-9-]+\.md(?: item \d+)?"
const _FRESH_FILES = Regex("$(_FRESH_FILE.pattern)(?: and $(_FRESH_FILE.pattern))*")
_fw(x::AbstractString) = replace(replace(replace(replace(x, _FRESH_WORDS => "Julia"), r"planning/w5/[A-Za-z0-9_-]+/" => ""),   # and no project folder paths on a public page
    _FRESH_FILES => "the project's fix notes of December 2026"), r"\btest runtests_\w+\.jl" => "checked by a test in the package",
    r"\bTOLERANCE\.md\b" => "the comparison plan", r"\bSPEC\.md\b" => "the case list", r"\bthe earlier lanes\b" => "the earlier records", r" \(strict\.py\)" => " (recounted at the stricter tolerance)",   # 5 Dec 2026 (rounds 5, 6): plan and case-list file names and the word lane in a record
    r"(?:[A-Za-z0-9_-]+/)?PLATFORM-NOTE\.md" => "the platform note in records/noise-evidence-12dec/jl-matreg-deep-13dec")   # 13 Dec 2026: the matreg post-fix records name their platform note file; the page names the copy in the repository (wording only)

# Round 6 wording pass (5 Dec 2026, from the independent checks of the two redone records jl-fit-prints-sel-r2 and jl-matrix-helpers-r2):
# wording only, applied to those two lanes before _fw. No figure, case id, tolerance or count is changed; the record files stay as written.
# Internal file names go, "R 5.3-4" becomes R 4.6.0 with metafor 5.3-4, and causes the checks did not establish are no longer called noise.
const _R2_LANES = ("jl-fit-prints-sel-r2", "jl-matrix-helpers-r2")
const _R2_CNE = "Cause not established. In the jitter check R's own value moved less than the gap, but other single 1e-12 changes move R's location-scale scale standard error by up to 1.5e-4, so R's numerical Hessian is itself unstable at this size; this is not evidence of a Julia error."
const _R2_RULES = Pair{Regex,String}[
    r"R's own numerical noise \(class B\): the rma\.glmm UM\.FS fit is a glmer optimisation; " => "cause not shown to be a Julia error: the glmer fit converges only to about 1e-5 in tau^2, and Julia's solution has the lower deviance; ",
    r"R-noise test \(rnoise-glmm\.R, the counts are the input here\): moving one count" => "Moving one count",
    r", more than the gap; R does not reproduce itself at the printed precision\." => ".",
    r"R's own numerical noise \(class B\): the 3rd grid value" => "the value sits on a printed-digit boundary: the 3rd grid value",
    r" R itself prints 0\.26894593 \(rnoise\.tsv\)" => " R itself prints 0.26894593",
    r" \(minimal reproduction: repro-port-bugs\.jl item \d+\)" => "",
    r"an R fault that the port does not copy: with a single group level R's model\.matrix.*?\(repro-port\.jl\)\." => "R stops with an error (a stats message about factors with fewer than 2 levels); Julia returns a value instead (the one all-zero contrast column).",
    r"an R fault that the port does not copy: with a non-list option state.*?repro-port\.jl\)\." => "R stops with an error (R's 'subscript out of bounds' on a non-list option state, options(metafor = 5)); Julia returns a value instead (nothing; its setmfopt reproduces R's error for the same state, its getmfopt does not).",
    r" \(repro-port\.jl\)" => "",
    r", rnoise\.tsv\)" => ")",
    r"; failing numeric or text cases got the R-noise test \(R against R with one input moved by 1e-12; rnoise\.tsv, rnoise-glmm-R\.log\)" => "; failing numeric or text cases got a jitter check (R against R with one input moved by 1e-12)",
    r"Case ids \(SPEC\.md\) and tolerances \(TOLERANCE\.md, with a time-stamped copy\) were written before either side ran; the comparison was run once and frozen \(first-compare/\)" =>
        "The case ids and adapters were carried over from an earlier comparison that had already run, so the comparison is not blind to them; the tolerances were written before this comparison's first R run; the comparison was run once and frozen",
    r"R moves by less than the gap, so by the jitter rule it is a port difference, although R itself amplifies a 1e-12 input change by about 1e7 \(ill-conditioned numerical Hessian\)\." => _R2_CNE,
    r"R moves by less than the gap, so by the jitter rule it is a port difference \(the beta selection model matches\)\." => _R2_CNE * " The beta selection model matches.",
    r" \(the GLMM optimisers differ\)" => " (cause not investigated)",
    r" in glmm_methods\.jl, which returns" => ", which returns",
    r"\(se\(x::RmaGlmm\) in glmm_methods\.jl\)" => "(the method se(x::RmaGlmm))",
    r"fresh R 5\.3-4 calls: " => "calls in R 4.6.0 with metafor 5.3-4: ",
    r"\(fresh run, same inputs both sides\)" => "(same inputs both sides)",
    r"^fresh run 5 Dec 2026 \(oracle of 5 Dec 2026\): .*$" => "run of 5 December 2026 against R output of the same day",
    r"the port-R gap" => "the gap between Julia and R",
    r"R-noise test \(R against R" => "Jitter check (R against R"]
_r2w(lane, x::AbstractString) = lane in _R2_LANES ? foldl((s, r) -> replace(s, r), _R2_RULES; init = String(x)) : String(x)
# Round 7 wording pass (5 Dec 2026): the four records of the all-class and last-names comparisons. Wording only, applied before _fw; no figure, case id,
# tolerance or count is changed and the record files stay as written. Internal file names, repro item numbers and the word lane go; causes the
# independent checks did not establish are no longer called R noise.
const _R7_LANES = ("jl-resid-influence-allclasses", "jl-predict-confint-allclasses", "jl-update-simulate-allclasses", "jl-lastnames")
const _R7_RULES = Pair{Regex,String}[
    r"`" => "'",                                   # a Julia error text cut at 100 characters leaves one unmatched backtick; the page filter refuses raw backticks
    r"\s*\((?:repro|minimal reproduction)[^()]*\)" => "",
    r"\s*\((?:rnoise|rnoise-glmm-R)[^()]*\)" => "",
    r"\s+repro \([a-z]\)(?:, \([a-z]\))*(?=\.)" => "",
    r"\s*\(first-compare/\)" => "",
    r"frozen in first-compare/" => "frozen",
    r"; rnoise\.tsv\)" => ")",
    r"the jitter column in rnoise-summary\.tsv" => "the jitter check",
    r"were written in [^.]*? before the first run" => "were written before the first run",
    r"harness fixes in REPORT\.md" => "harness fixes are logged with before and after counts",
    r"\blisted in REPORT\.md" => "listed in the comparison report",
    r"\bREPORT\.md\b" => "the comparison report",
    r"R-noise test" => "jitter check",
    r"the typed deltamethod constants of lane py-deltamethod" => "the typed deltamethod constants of the earlier deltamethod tests",
    r"design of lane py-deltamethod" => "design of the earlier deltamethod tests",
    r"in lane jl-fit-prints-sel-r2" => "in the fit-printing comparison",
    r"[Ww]ith lane jl-fit-prints-sel-r2" => "with the fit-printing comparison",
    r"the port-R gap" => "the gap between Julia and R",
    r"R's own numerical noise \(class B\): the 3rd grid value" => "the value sits on a printed-digit boundary: the 3rd grid value",
    r"R's own numerical noise \(class B\): the standard errors of the scale coefficients" => "the standard errors of the scale coefficients",
    r"moves R's own values by up to 4\.6e-5 relative, more than the gap" => "moves R's own values by up to 4.6e-5 relative, more than the relative gap, but the absolute gap of 8.5e-5 is larger than R's own absolute move, so by the rule it stays a failure",
    r"\(R's own noise\)" => "",
    r"optimiser-size difference in rma\.glmm UM\.FS \(class B\)" => "optimiser-size difference in rma.glmm UM.FS (class B; cause not established, not shown to be R noise)"]
const _R7_NOTE = " Ran against the Julia code as it stood on 5 December 2026 between about 10:51 and 11:06, while other changes were being made to the same working copy, so the comparison is not blind to fixes made in that period and no source version was recorded. An independent check recounted the cases from the stored results and found the tolerances applied as written, with no silent loosening."
const _R7_LANE_NOTE = Dict(
    "jl-resid-influence-allclasses" => " Four faults in the comparison script were repaired after the first comparison (passing cases rose from 318 to 418 of 527); no tolerance, input or oracle changed, and the first comparison is kept. Names of vectors are not compared, error texts are compared with white space collapsed, a Julia-only digits element is ignored, and printed text is compared only for list and influence results. The order of the R run could not be confirmed from file times, only from the tolerance and script times.",
    "jl-predict-confint-allclasses" => " Warnings and messages are not compared; some results are compared as text only (anova with a btt list, list.anova objects). Not run: confint of rma.mv for tau2, rho, gamma2 and phi; rma.mv with a structure other than CS; rma.glmm with PLO, PR and IRLN. The case list and ids were edited after the tolerance file and before the first R run (disclosed); the independent check could not confirm the case list was written before the tolerance file.",
    "jl-update-simulate-allclasses" => " Two repairs to the comparison script after the first comparison moved passing cases from 609 to 619 of 659; no tolerance or oracle changed. Thirteen of the 16 cases called R faults (an NA in a two-by-two table with rma.mh or rma.peto, where R returns the rows of all studies) are a judgement: by the strict rule they would count as differences from Julia to R, and they fail either way. R noise is judged from one 1e-12 change, which can show noise but cannot exclude it. Error-path passes test the error text only.",
    "jl-lastnames" => " 1488 of 1544 cases matched over the 32 names; 14 further cases of kind X (R returns data of a dataset that Julia does not bundle, and Julia must raise; it raised in 14 of 14) are outside that figure. Names without R evidence that this comparison did not cover (for example eattr, es_frame, rtext, set_seed, rnorm_r, update_formula, vcov_mat, anova_list, FitStats, Confint and the class names) are not claimed.")
# extra caveats for single records of the last-names comparison
const _R7_REC_NOTE = Dict(
    ("jl-lastnames", "deltamethod_fresh") => " Passes with zero variance (se, vcov and confidence limits at the 1e-8 absolute tolerance) say nothing about accuracy, because the absolute tolerance swamps values that small; the 9 failing zero-variance z-value and print cases are a weakness of the case design, not a clean difference of Julia from R.",
    ("jl-lastnames", "coef_deltamethod_fresh") => " Passes with zero variance say nothing about accuracy, because the absolute tolerance swamps values that small.",
    ("jl-lastnames", "print_deltamethod_fresh") => " The jitter check for printed text is weak and is not offered as an excuse for the zero-variance print cases.",
    ("jl-lastnames", "vcov_deltamethod_fresh") => " The 24 misses are a documented gap: vcov() returns a matrix without dimnames (the names are kept in the object's vcov_names); the values match.",
    ("jl-lastnames", "list_datasets_fresh") => " Julia lists 110 of R's 114 dataset names.",
    ("jl-lastnames", "se_rma_fresh") => " The rma.glmm miss has no established cause and is not called R noise; the rma.ls miss is called noise only on a relative basis and counts as a failure.",
    ("jl-lastnames", "sigma_fresh") => " 14 sigma cases compare an R NULL with a NULL (with a warning text).",
    ("jl-lastnames", "head_fresh") => " The kind labels of head and tail were changed from A to B after the first R run and before any Julia run; every such case has a gap of 8.5e-13 or less, so they pass under either label.",
    ("jl-lastnames", "tail_fresh") => " The kind labels of head and tail were changed from A to B after the first R run and before any Julia run; every such case has a gap of 8.5e-13 or less, so they pass under either label.",
    ("jl-lastnames", "fit_call_fresh") => " The kind label of the REML case was changed from A to B after the first R run and before any Julia run (gap 8.5e-13 or less, so it passes under either label).")
# Round 7 (5 Dec 2026): the rnorm_r / set_seed record of the all-class update-simulate comparison states its tolerance only in the note
# ("kind A rtol 1e-10 + atol 1e-12 ... rnorm_r cases: A" in the comparison plan, fixed before the first run). The label rule reads the R cases text, so the
# tolerance is written there too, in the form the rule reads. Wording and field only: the 24 of 24 and every other figure are untouched.
const _R7_TOL_ADD = Dict(("jl-update-simulate-allclasses", "rnorm_r_fresh") => "; rtol 1e-10 (plus atol 1e-12) for every draw (the comparison plan's closed-form class: |port - R| <= 1e-12 + 1e-10 |R|)")
# the tolerance as the all-class records write it (|port - R| <= atol + rtol |R|) in the form the label rule reads (rtol X (plus atol Y)); same two numbers
_r7tol(x::AbstractString) = replace(x, r"(?:\|port - R\||abs) <= (1e-\d+) \+ (1e-\d+) ?\|R\|" => m -> (c = match(r"(1e-\d+) \+ (1e-\d+)", m); "rtol $(c[2]) (plus atol $(c[1]))"))
_r7w(lane, x::AbstractString) = lane in _R7_LANES ? _r7tol(foldl((s, r) -> replace(s, r), _R7_RULES; init = String(x))) : String(x)
# Round 9 (6 Dec 2026): six post-fix reruns (lanes ending in -r2 in FRESH_SOURCES). Wording only, as in rounds 6 and 7: no figure, case id, tolerance or count is changed, and the
# record files stay as written. The note says what kind of evidence this is (the code was changed with the failures in view, so it is not blind), what the first comparison
# counted, and what source state the run saw. The counts of the first comparison are written from the comparison reports of 6 Dec 2026.
const _R9_NOTE = " Post-fix rerun of 6 December 2026, not blind: after the first comparison of 5 December 2026 the Julia code was changed by someone who could see which cases failed, and only the Julia side was run once more on that code against the unchanged R results of 5 December (R was not run again; cases, tolerances and R results are unchanged). A match here shows that a known difference is gone, not that Julia agrees on unseen inputs. This record replaces the record of the first comparison; the counts of the first comparison are given below. The Julia code was read as it stood at about 02:15 to 02:43 on 6 December 2026 (the files did not change during the run) while other edits were being made to the same working copy, so no source version was recorded and the result holds for that state only. The full Julia test suite was not run."
const _R9_LANE_NOTE = Dict(
    "jl-lastnames-r2" => " First comparison: 1488 of 1544 matched; after the fix 1528 of 1544 (40 cases went from fail to pass, none the other way). 14 further cases of kind X (R returns data of a dataset that Julia does not bundle, and Julia must raise; it raised in 14 of 14) are outside that figure. The 16 cases that still fail show the same difference as at the first comparison. Names without R evidence that this comparison did not cover (for example eattr, es_frame, rtext, set_seed, rnorm_r, update_formula, vcov_mat, anova_list, FitStats, Confint and the class names) are not claimed.",
    "jl-resid-influence-allclasses-r2" => " First comparison (frozen): 318 of 527 matched. The comparison script was then repaired (four faults in the script, found after the first comparison; no tolerance, input or R result changed), which gave 418 of 527 on the same Julia code; after the fix of the Julia code it is 515 of 527 (97 cases went from fail to pass against the 418 run, none the other way). The runner and compare script used here are the repaired ones, not the scripts of the frozen first comparison, and the runner was started through a small wrapper that replaces one folder path in it. Four of the 12 cases that still fail are a fault of the comparison script that was found and not repaired: Julia now returns the logical vector with NA at the same places as R, but the script writes a logical vector that holds an NA as numeric, so these four count as failing here (an inference, not run: 519 of 527 without it). Names of vectors are not compared, error texts are compared with white space collapsed, a Julia-only digits element is ignored, and printed text is compared only for list and influence results.",
    "jl-predict-confint-allclasses-r2" => " First comparison: 1282 of 1350 matched; after the fix 1303 of 1350 (21 cases went from fail to pass, none the other way). The 47 that still fail show the same recorded difference as at the first comparison. Warnings and messages are not compared; some results are compared as text only (anova with a btt list, list.anova objects). Not run: confint of rma.mv for tau2, rho, gamma2 and phi; rma.mv with a structure other than CS; rma.glmm with PLO, PR and IRLN. The case list and ids were edited after the tolerance file and before the first R run (disclosed); the first independent check could not confirm the case list was written before the tolerance file. The text-only cases have a weak jitter check, and for the rma.ls scale part the cause is not established.",
    "jl-update-simulate-allclasses-r2" => " First comparison: 609 of 659 matched; after a repair of the comparison script on the same day (10 model_matrix cases with as.data.frame data) 619; after the fix of the Julia code 622 of 659. The runner used here is the repaired one and differs by one line from the runner of the frozen first comparison (disclosed). Against the repaired script 3 cases went from fail to pass and none the other way. Thirteen of the 15 cases called R faults (an NA in a two-by-two table with rma.mh or rma.peto, where R returns the rows of all studies) are a judgement: by the strict rule they would count as differences from Julia to R, and they fail either way. R noise is judged from one 1e-12 change, which can show noise but cannot exclude it. Error-path passes test the error text only.",
    "jl-fit-prints-sel-r2-r2" => " First comparison: 159 of 169 matched; after the fix 166 of 169 (7 cases went from fail to pass, none the other way). The 3 that still fail show the same difference as at the first comparison: for the two rma.glmm cases the cause is not established (the check of R's own movement was not rerun here).",
    "jl-matrix-helpers-r2-r2" => " First comparison: 245 of 265 matched; after the fix 253 of 265 (8 cases went from fail to pass, none the other way); counted with the standard errors of rma.ls and selmodel at rtol 1e-10 instead of 1e-6, 251 of 265. The 12 that still fail are all standard errors; for 10 of them the difference is unchanged and the cause is not established, and for the two rma.glmm cases the names now match and the value gap is unchanged. Across the seven records of this comparison, 17 of the 245 matches of the first comparison compared an NA, NULL or empty value with the same; this was not recounted for the rerun.")
# records of the last-names comparison: the notes of round 7, except the vcov one (all 252 cases now match; the 24 misses of the first comparison were the missing dimnames)
const _R9_REC_NOTE = merge(filter(p -> p.first != ("jl-lastnames", "vcov_deltamethod_fresh"), _R7_REC_NOTE),
    Dict(("jl-lastnames", "vcov_deltamethod_fresh") => " 252 of 252 matched after the fix; at the first comparison the 24 misses were a documented gap (vcov() returned a matrix without dimnames; the values matched)."))
# generic wording for the reruns: internal file names and the word lane go (after the round 6 and round 7 rules of the first comparison have been applied)
const _R9_RULES = Pair{Regex,String}[
    r"; first comparison in planning/w5/[A-Za-z0-9_-]+" => "; the first comparison is superseded by this one",
    r"\s*\((?:first comparison in )?planning/w5/[^()]*\)" => "",
    r"[Pp]lanning/w5/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+" => "the stored results",
    r"first-compare/" => "the frozen first comparison",
    r"\bgen-evidence(?:-r2)?\.py\b" => "the record script",
    r"\b(?:results|oracle|port|rnoise|per-function-counts|flips)[A-Za-z0-9_-]*\.(?:json|tsv|log|txt)\b" => "the stored results",
    r"\bport-state\.txt\b" => "the recorded source state",
    r", repro P\d+\)" => ")",
    r"\blane (?:jl|py)-[a-z0-9-]+" => "the comparison",
    r"\b[Tt]he lane's\b" => "the earlier comparison's",
    r"\bthe lane\b" => "the earlier comparison",
    r"\blanes\b" => "comparisons",
    r"\blane\b" => "comparison"]
_r9w(lane, x::AbstractString) = lane in keys(_R9_BASE) ? foldl((s, r) -> replace(s, r), _R9_RULES; init = String(x)) : String(x)
# Round 10 (6 Dec 2026): six wide comparisons of names that had few or no R cases (result types, text and formula helpers, list/coercion helpers, plot data,
# summary / selmodel / matreg objects, escalc and container classes). Wording only, as in rounds 6, 7 and 9: no figure, case id, tolerance or count is changed, the record
# files stay as written. Two of the six are reruns after a fault in the comparison harness (the first comparison of the same names is superseded by them); the notes
# give both counts. Nothing here says that a rerun was blind: the harness was repaired with the failing cases in view.
const _R10_LANES = ("jl-w2-result-classes-r2", "jl-w2-text-formula-utils-r2", "jl-w2-listrma-coercion-thin", "jl-w2-plot-data-thin", "jl-w2-summary-sel-matreg-objects", "jl-w2-escalc-frame-containers")
# the tolerance as these records write it (|port - R| <= atol + rtol |R|, also bare "atol + rtol |R|" for kind B) in the form the label rule reads (rtol X (plus atol Y)); same two numbers
_r10tol(x::AbstractString) = replace(_r7tol(x), r"(?<![\w.])(1e-\d+) \+ (1e-\d+) ?\|R\|" => s -> (c = match(r"(1e-\d+) \+ (1e-\d+)", s); "rtol $(c[2]) (plus atol $(c[1]))"))
const _R10_NOTE = " Run of 6 December 2026 against R 4.6.0 with metafor 5.3-4, on the Julia code as it stood that day: another team was changing the same working copy, so the comparison is not blind to fixes made in that period, and the result holds for that source state only, not for a commit. The full Julia test suite was not run."
const _R10_LANE_NOTE = Dict(
    "jl-w2-result-classes-r2" => " Post-fix rerun, not blind. First comparison: the comparison script stopped with an error in every one of the 1017 cases where R returns a result and wrote them as failed, so only the 177 cases where R stops were really compared (177 of 1194 matched; the first comparison is void for the rest and is not a result for Julia). The fault was in the script (one key used twice in the per-case counter), not in Julia: it was repaired in three lines, the repaired script passed an R-against-R self check (1194 of 1194), and the same stored R results and the same Julia output were compared once more without running Julia again. The counts on this page are from that second comparison: 431 of 1194 matched, 254 of the 1017 result cases in full. An independent check recounted every case from the stored results with its own script and found no disagreement (verdict: OK WITH CAVEATS). Caveats in plain words. (1) 431 of 1194 is the figure; 'every compared number within tolerance in 1006 of 1017 result cases' is a reading made after the comparison, and it counts one logical flag that differs in 58 cases (FALSE in R, true in Julia) as a difference in representation. (2) 'Numbers agree' covers only compared elements: 1265 elements of R's objects are not carried by Julia and are not compared, and the nested model inside 67 regtest cases was never compared in full. (3) 177 of the 431 matches (41%) are cases where both sides stop; 34 of those are the same two failed fits counted once per calling function, so they test the fit, not the result type. (4) ConfintMvError (16 of 16) is stop-only: no result object is compared for it. (5) A full match checks top-level names only; the 9 full matches of ListAnovaRma lack R's nested class element. (6) The full matches of ICTable for rma.glmm pass at relative 3.7e-7 on the same optimiser difference that fails FitStats, PredictRma and DeltaMethod for the same fit (about 3e-5), so rma.glmm should not be described as matching. (7) Some matched elements are echoes of the input, so the element total overstates computed agreement. (8) Type identity is not part of pass or fail: ListRma is the type in 0 of 50 cases, RmaList in 24 of 82, and the 26 full matches of Leave1outRma are not Leave1outRma objects. (9) The jitter check is a single perturbation; by its rule 6 rma.glmm cases and 2 zero-variance DeltaMethod cases read as differences of Julia, although R itself moves about 1e-5 for rma.glmm. 11 cases show a numeric or behavioural difference. Three faults of the comparison script remain (they change no pass count). A full match says that the object has R's element names and numbers; it does not test printing, plotting or methods. rma.glmm is covered by 3 fits; selection models and matreg objects are not covered. The Julia code was being edited by another team while the run was made, and one printing file was written while Julia was loading, so which version was loaded cannot be shown.",
    "jl-w2-text-formula-utils-r2" => " Post-fix rerun, not blind. First comparison: 992 of 1173 matched; after two faults of the comparison harness were corrected, 1035 of 1173 (44 more cases matched, 1 fewer: 44 cases failed only because the R script had switched off R's default quotes, and one reporter case had passed on a heading alone because its marker was too short). The faults were in the harness, not in Julia; no tolerance, stored R value or compare rule was changed after results were seen. An independent check re-ran Julia and recompared all 1173 cases with its own script and found no disagreement (verdict: OK WITH CAVEATS). The rerun is not blind: the results of the first comparison were known, the comparison code was written after R's output existed, and the planned smoke test left nothing that could be checked. Caveats in plain words. Quote 1035 of 1173 as 'matched', not as 'numerically verified': 114 matches are only 'Julia also stops' (30 of them with another message than R's, and 4 are a Julia method error rather than an argument check), and 93 are R returning nothing or empty against Julia returning nothing or empty. formula has only 28 real text matches over 9 distinct formulas and formula_rma 29 over 10, both compared without blanks, so they are not strongly tested; the same holds for colattrs, attr and reset_mfopt (3 of 8 reset_mfopt matches, 9 of 16 colattrs and 6 of 24 attr are nothing against nothing). emmprep is compared with the formula's blanks removed. emmprep (83 of 134) is dominated by one fact (44 cases with no data element) and reporter (190 of 220) by one documented sentence (28 cases that name Julia); without them emmprep reads 83 of 90 and reporter 190 of 192. 7 reporter matches are one R error split over 7 fragments. The reporter is fed R's own call text and a study name, so its notes partly echo R's input, and only intercept-only rma.uni fits are covered. 5 cases typed as stops are in fact text comparisons (the type label is misleading, the comparison is right). Printed legend lines match R's default UTF-8 quotes only. 33 passes (15 emmprep, 15 emmprep_args, 3 fit_call) have gaps above 1e-10 and pass only under the looser iterative-fit tolerance. Open Julia items: rtext of blup and ranef raises an error (8 cases); an rma.glmm coefficient differs by 3.0e-5 (3 cases) and an rma.ls scale standard error by 5.9e-4 (2 cases), neither established as R noise (the 2 rma.ls cases are not set aside although R's own text moves under the jitter, because R's movement is 11 times smaller than the gap). Text records (kind S) exercise no numeric tolerance. The Julia code was an uncommitted working copy that another team had edited shortly before the runs, so the result is not tied to a commit.",
    "jl-w2-listrma-coercion-thin" => " One comparison, run once and frozen. An independent check re-ran the Julia calls and recompared all 1484 record-cases with its own script and found no disagreement (verdict: OK WITH CAVEATS). Caveats in plain words. Counted per record, as.data.frame and as.matrix cases count once for each Julia name, so the same R call appears in several records and the records are not independent: quote 1218 of 1484 record-cases or 910 of 1086 R cases. No failing case is a wrong number made by a coercion function; every coercion failure is a missing method, a missing element or an index rule, and every numeric failure is inherited from the fit. 95 of the 1218 matches are an empty result in R against an empty result in Julia (23 in head_list_rma, 46 in tail_list_rma, 26 in subset_list_rma, which is 26 of its 50), and head, tail and the bracket method are compared only through as.data.frame of the result, so they are not shown to work on that many cases. 6 subset_vcovmat matches are empty matrices, 15 of 39 matreg_sigma matches are nothing against nothing, 59 matches are both sides stopping with the same text, and 15 of the as_data_frame matches stop before the coercion is reached. Only format_list_anova, matreg_predict, matreg_sigma and subset_list_rma match in every case. The coercions fail for cumul results, for leave1out of rma.mh and rma.peto fits, for matreg predict results and for selection-model confint results, and for none of these should list-like coercion be described as working. Failures are counted as 235 differences of Julia by the report's classing and 228 by the strict jitter rule: 7 cases with R values that change under the jitter (5 for a cumul case with zero variance, 2 for a selection model) are classed as a missing method, which is defensible because Julia stops whatever R's numbers are. Two classes are very close calls: one rma.mv case is called R noise by 3.55e-8 against 3.54e-8, and two cases are called R-stable although R itself moves 77% and 85% of the gap, so the rma.glmm and rma.ls numeric failures should not be firmly attributed. Passing iterative-fit numbers match to 1e-6 relative, which is the tolerance, not proof of the same algorithm. R warnings and messages are not compared, NA and NaN are not told apart. This record replaces the earlier record of the same functions: the independent check reads the record ids as 'replace, do not add', so this record is the one displayed for the names that an earlier comparison also covered. The Julia code was an uncommitted working copy (35 modified source files), so the result is not tied to a commit.",
    "jl-w2-plot-data-thin" => " One comparison, run once and frozen. An independent check re-ran 27 Julia calls and rechecked the counts (verdict: OK WITH CAVEATS; the counts are right). The result is 543 of 588 R cases matched; 45 did not, and 5 of those are faults of the comparison harness. Caveats in plain words. The 5 harness faults were not rerun, and only 2 of the 5 were confirmed in corrected form, so they are not claimed to pass. Three of them are about the number of digits: Julia drops trailing zeros of axis labels for an integer (digits = 3 gives -2.5) and keeps them for a decimal (3.0 gives -2.500), whereas an R user typing digits = 3 gets -2.500, so a Julia user typing the natural form sees different axis labels from R; this is a user-visible difference, not only a harness matter. In another case the runner followed the plan in passing R's NA as NaN and Julia drew a line; passing nothing or missing gives R's result, so the NaN behaviour differs from R's NA. One further case is a fault of an R helper in the comparison, so the split is 476 R returns and 112 R stops, not 475 and 113 (588, 543 and 45 are unaffected). 113 cases are error cases, and 40 of them (plot_rma_glmm, plot_rma_mv, qqnorm_rma_glmm, qqnorm_rma_mv) are 'R only stops': those four names have no numeric evidence, only that Julia stops with R's message. The largest relative gaps quoted (6.6e-12 for the closed-form cases, 7.5e-7 for the others) count only gaps above the absolute tolerance. The 10 plot_cumul plotmath labels are tallied, not compared, because Julia draws a plain string where R draws an expression. For baujat of rma.mh and rma.peto fits no numeric case matched (7 failures): Julia needs the tables passed where R needs nothing, a real calling-form difference. The 4 cases called R noise and the 2 called undetermined (plot_profile of rma.ls) do not change pass or fail; the 10 rma.glmm differences (1e-6 to 2.5e-5) are differences of Julia at the looser tolerance, not R noise by the rule. The remark that llplot would also pass at the stricter tolerance comes from a diagnostic after the freeze, not from the frozen comparison. What is compared is plot data and recorded graphics calls, not pixels or the drawing path. Kind B (1e-6) is applied to every number of a kind B case, so a pass there does not show 1e-10 agreement. The Julia code was an uncommitted working copy that another team was editing, so the result is not tied to a commit.",
    "jl-w2-summary-sel-matreg-objects" => " One comparison, run once and frozen. 702 of 880 matched; 11,086 of 11,554 single comparisons agree. An independent check re-ran Julia and recompared every case (verdict: OK WITH CAVEATS). Caveats in plain words. (a) 10 of the 108 matreg predict value cases pass because R returns an empty result and Julia returns an empty result too (R's real behaviour when the intercept is NA); they compare no numbers or only the degrees of freedom. (b) The 6 matreg predict cases with a repaired matrix match on a prediction of about 4.3e7 with standard errors and bounds NA on both sides, and the 2 matreg summary cases with a repaired matrix have all of those NA; these agree on meaningless values. (c) The summary records are not independent of the rma record: for all 146 non-error fits the numbers of summary and of the fit are identical on both sides, so the summary records add only the type check, and the 36 fit and summary failures are 18 fits counted twice. (d) The 109 R-error cases have about 33 distinct messages: MatregConfint's 18 are one message on 18 fits, 21 are 7 failed fits counted 3 times. (e) 9 matched errors (optimizer did not converge, for three rma.glmm fits) rest on a knife edge: with R's inputs moved by 1e-12, R fits one of them successfully. (f) 42 values pass at a relative gap above 1e-3 because both values are below 1e-8, so the largest relative gaps quoted for the looser tolerance (8e-4, and 6e21 for a case near zero) are not accuracy figures; agreement of the closed-form fits to 3.0e-12 is accurate. (g) The optional degrees of freedom are not exposed by rma.glmm fits (11 fit and 11 summary cases; R has NA there); recorded, not failed. (h) RmaCall is weak evidence: of its 18 matches 7 are fits that stop on both sides and 11 are rma.glmm fits only; for rma.mh and rma.peto the earlier run took the compared call from the update fallback; at Julia commit c37b705 rcall() returns the stored call of rma.mh and rma.peto fits (checked by running it), so that remark no longer holds, and the counts of this sentence (18 matches, 7 and 11) are from the earlier run and are not restated. (i) In about 9 fits R's own movement under the jitter is 65 to 99 percent of the gap, and for the rma.glmm fits the noise rule fires on one statistic while the coefficient gap is a real optimiser end-point difference: these should be read as 'ill-conditioned, unresolved', not as R noise or as a bug of Julia. (j) Only these are clear differences of Julia: the 135 call cases, the Wald statistic of one rma.glmm fit (2 cases), and two selection-confint cases and the NaN upper bound of one rma.mv case. Summary records test little beyond the fit, and printed text and digits are not compared. Kind B has an absolute part of 1e-8, so numbers near zero pass whatever their relative gap. Three passing fits fail when both sides get the jittered inputs, so those passes are fragile. The Julia code was an uncommitted working copy (35 modified source files) that another team had edited shortly before the run, so the result is not tied to a commit.",
    "jl-w2-escalc-frame-containers" => " One comparison, run once and frozen. Independently checked: OK WITH CAVEATS. The check re-ran Julia, recomputed every verdict with its own comparator (no disagreement) and recounted 2219 of 2358 matched and 139 not matched. None of the 139 is a numeric difference; all are differences of class, attribute, row name, text or a stop, and the largest relative gap among matching numbers is 6.6e-12. 4 of the 139 are faults of the comparison harness (not repaired) and 6 are cases where R stops with an internal error and Julia returns a result; the 139 is therefore not a count of Julia bugs. Caveats in plain words. 178 of the matches are an absent or empty result against nothing (128 of the 490 eattr cases are checks of absent attributes, and 50 EscalcFrame cases), and 17 more have one empty part beside real parts. Julia also stops in 58 of the 64 cases where R stops, 53 with R's message; a stop counts as a match whatever the error, so the stops are not claimed to be equivalent. Text was compared exactly in effect; an integer against a double is one class except in the class part; NA and NaN are not told apart. Several names are container labels exercised only through other functions (MatrixColumn through to.wide, RFactor through to.long, RArray through to.table and rcalc, NamedVec through transf.*.int). The comparison code was last saved after a smoke run and the list of changes after it is not on disk, so that it was unchanged after results were seen is shown for the real run only. The stored results hold verdicts, not Julia's values. Only 10 of the 90 escalc measures are used here. The Julia code was an uncommitted working copy (35 modified source files), so the result is not tied to a commit.")
# extra caveats for single records
const _R10_REC_NOTE = Dict(
    ("jl-w2-summary-sel-matreg-objects", "RmaCall_fresh") => " Only the stored content of the call is compared. 135 of the 153 cases fail on the order or content of the stored call: 60 only in the order of the same arguments, 23 rma.mv cases store a test argument that the caller did not give, 23 rma.mh and rma.peto cases return no call, and 29 selection-model cases store no call (the 11 informative matches are rma.glmm fits; the other 7 are fits that stop on both sides).",
    [("jl-w2-escalc-frame-containers", "$(n)_fresh") => " This is a Julia-side container with no export of the same name in metafor, so the reference here is the behaviour of base R, not a metafor function; it is exercised only through other functions." for n in ("HelperFrame", "HFactor", "HMatrix", "MatrixColumn", "NamedVec", "FmtChar", "ECol", "EFactor", "EsFactor")]...,
    ("jl-w2-escalc-frame-containers", "eattr_fresh") => " The 490 matched cases are 362 with content plus 128 checks that an attribute is absent on both sides.")
const _R10_RULES = Pair{Regex,String}[
    r"`" => "'",
    r"\s*\((?:state[^()]*|[^()]*port-(?:source-)?state[^()]*)\)" => "",                       # where the source state of the run was written down
    r"its state at run time is in port-source-state\.txt" => "its state at run time was recorded",
    r"\s*\(first-compare/(?:, SHA256SUMS)?\)" => "",
    r"\s*\(case-ids\.txt\)" => "",
    r"\s*\(rnoise\.tsv\)" => "",
    r"\s*\(triage-per-key\.tsv\)" => "",
    r"\s+repro2(?=\.)" => "",
    r"the -r2 compare with that crash fixed" => "the second comparison with that crash fixed",
    r"(?<=\. )SPEC\.md\b" => "The case list",
    r"TOLERANCE\.md rule (?:2|4)\b" => "the rules of the comparison plan",
    r"\bR 5\.3-4\b" => "metafor 5.3-4",
    r"; rnoise\.tsv\)" => ")",
    r"\s*\((?:repro|minimal reproduction)[^()]*\)" => "",
    r"\(repro item \d+; " => "(",
    r"[;,]? repro (?:item )?(?:\([a-z]\)|[A-Z]?\d+)(?:, (?:item )?(?:\([a-z]\)|[A-Z]?\d+))*(?=[.;,)])" => "",
    r"(?<=: )repro item 1 shows" => "an extra run shows",
    r"repro item 1 shows" => "an extra run shows",
    r"\s*\(print_s5\.jl, _rdigits: " => " (in the digit-counting helper: ",
    r"\s*`?src/port/[A-Za-z0-9_.]+`? was modified at (\d\d:\d\d) on the run day by the other team" => " The source of rma.mv was changed by another team at 02:07 on the run day",
    r"\bcases\.R and keys\.R\b" => "the case definitions and the list of required components",
    r"\band cases\.R\b" => "and the case definitions",
    r"\bA component of keys\.R\b" => "A component of the list of required components",
    r"\bfresh R 5\.3-4 (calls|cases)" => "calls in R 4.6.0 with metafor 5.3-4",
    r"\bthe first lane's results\b" => "the results of the first comparison",
    r"\bthe -r2 rerun of lane jl-w2-[a-z-]+" => "this post-fix rerun of the first comparison",
    r"\boracle and port output of lane jl-w2-[a-z-]+, compare script with the crash fix of the -r2 lane" => "stored R results and Julia output of the first comparison, compared again with the comparison script repaired",
    r"\bof lane jl-w2-[a-z-]+" => "of the first comparison",
    r"\blane jl-predict-confint-allclasses\b" => "the predict, confint and anova comparison",
    r"\blane jl-lastnames\b" => "the last-names comparison",
    r"\ban? -r2 lane\b" => "a later comparison",
    r"\bThe first compare of lane jl-w2-[a-z-]+ was void\b" => "The first comparison was void",
    r"\bearlier lanes\b" => "earlier comparisons",
    r"\bthe lane's rule\b" => "the comparison plan's rule",
    r"\bof this lane\b" => "of this comparison",
    r"\bthis lane\b" => "this comparison"]
_r10w(lane, x::AbstractString) = lane in _R10_LANES || lane in _R11_LANES ? foldl((s, r) -> replace(s, r), vcat(lane in _R11_LANES ? _R11_RULES : Pair{Regex,String}[], _R10_RULES, _R9_RULES); init = _r10tol(String(x))) : String(x)
# ---------------------------------------------------------------------------------------------------------------------------------------------
# Round 11 (6 Dec 2026). Wording only, as in rounds 6, 7, 9 and 10: no figure, case id, tolerance or count of a record file is changed, and the record files stay as written.
#   (a) the four third runs (r3) of earlier comparisons replace the -r2 records of the same comparisons (same place in FRESH_SOURCES). Counts of the earlier runs are in the notes.
#   (b) four new comparisons: the Cholesky / NA-row cases of rma.mv (confirmation rerun), progbar / parallel / ncpus / cl, emmprep and emmeans, and the argument sweep.
#   (c) two optimum checks (glmm-optimum, ls-optimum) are NOTES only: they do not enter any count or label (NAME_NOTES below).
# ---------------------------------------------------------------------------------------------------------------------------------------------
const _R11_RERUN3 = ("jl-lastnames-r3", "jl-resid-influence-allclasses-r3", "jl-fit-prints-sel-r2-r3", "jl-matrix-helpers-r2-r3")
const _R11_NOTE3 = " Third run of the Julia side on 6 December 2026 (about 03:04 to 03:15), against the same unchanged R results of 5 December (R was not run again; cases, tolerances and R results are unchanged). It is a post-fix rerun, not blind: the failing cases were known before it. It replaces the earlier rerun of the same comparison; the counts of the earlier runs are given below. The Julia code was an uncommitted working copy that other people were editing, so the result holds for that state only. The full Julia test suite was not run."
const _R11_LANE_NOTE = Dict(
    "jl-lastnames-r3" => " First comparison: 1488 of 1544 matched; second run (after the fix) 1528; this third run also 1528 of 1544. No case changed in either direction and the 16 that fail show the same difference as before, so nothing was fixed in this run. 14 further cases of kind X (R returns data of a dataset that Julia does not bundle, and Julia must raise; it raised in 14 of 14) are outside that figure. The 16 that still fail: 9 zero-variance cases of deltamethod and print_deltamethod (the exact standard error is 0, so z is not finite, and both sides return a rounding residue; R's residue depends on the BLAS and the fused multiply-add of the machine that made R's result, and it was reproduced bit for bit in Julia from R's weights, which is an inference from that match; copying it would tie Julia to one BLAS, so the nine stay counted as failing, which is a deliberate choice of this project); 3 cases where R's own text or numbers move under a 1e-12 change of the input (se_rma of an rma.ls fit, two cases, and the 8th digit of one printed grid value of rtext_profile); 1 rma.glmm case of se_rma (0.1755625 against R's 0.1755651; cause not established); 2 list_datasets cases (R lists 114 dataset names, Julia bundles and lists 110; four are not bundled for rights reasons and the gap is kept on purpose, as a choice of this project); 1 format_real case (R's NA and NaN reach Julia as the same value and Julia prints NA for both: a documented difference of Julia, counted as failing, not a fault of the comparison). Caveats of the independent check, in plain words. Nothing was fixed, so the aim of closing these cases was not met. The nine zero-variance cases are called R noise by the jitter check for the 7 printed-text cases and a difference of Julia for the 2 numeric cases; all nine count as failing either way. The same rma.glmm fit is classed differently in different comparisons (R numerical noise in the fit-printing comparison, a difference of Julia or not blamed on R alone here), so the cause is not settled. Differences outside the code this work owned (rma.ls, selmodel, rma.glmm optimiser end points) are not shown to be free of a Julia fault. Six zero-variance passes pass only through the absolute tolerance, and 14 sigma cases compare R's NULL with NULL. Names without R evidence that this comparison did not cover (for example eattr, es_frame, rtext, set_seed, rnorm_r, update_formula, vcov_mat, anova_list, FitStats, Confint and the class names) are not claimed.",
    "jl-resid-influence-allclasses-r3" => " First comparison (frozen): 318 of 527 matched; after four repairs of the comparison script, 418; second run (after the fix of the Julia code) 515; this third run 519 of 527. The 4 extra matches are all influence cases of rma.uni fits with NA or zero variance: the runner adapter wrote a logical vector with NA as numeric (harness fix H5; the Julia code did not change for these 4 cases and the compare script is unchanged); no case went from pass to fail. H5 was made with the failing cases in view, so the run is not blind. The 8 that still fail: 5 cases of one ill-conditioned fit (uncentred year, condition number 1.8e11): Julia and R differ by 1e-10 to 2.4e-9 relative; in 256-bit arithmetic the exact coefficients lie between the two (R is off by 3.6e-11, Julia by 2.7e-11), and R's own movement under a 1e-12 jitter is smaller than the gap, so this is not R noise and the cases count as failing (read it as an ill-conditioned test fit, not shown to be a fault of Julia; the exact check covers the coefficients and one z value only); 1 dfbetas case of a konstantopoulos fit (up to 1.9e-6 relative against the 1e-6 limit; that the conditioning explains it is an inference, not measured); 2 cases of the rma.glmm fit (fitted and residuals, the UM.FS optimum differs in the fifth digit, 2.2e-5 absolute). Per model class: rma.uni and rma.ls 291 of 291, rma.mh 70 of 70, rma.peto 38 of 38, rma.mv 84 of 90, rma.glmm 36 of 38. Caveats of the independent check, in plain words. Write 519 of 527, not 'all pass'. 131 of the 527 are error cases, and most of those test the text of a dispatch message. One pass compares all-NA with all-NA. Names of plain vectors are not compared and a Julia-only digits element is ignored. The largest relative gaps among values with |R| of at least 1e-3 are 1.19e-10 (kind A) and 1.3e-6 (kind B); a larger headline figure comes from near-zero values that pass on the absolute part. One open fault is outside these counts: residuals of type rstudent of the berkey UN fit with NA rows stops in Julia ('Specified value(s) of rho must be in [-1,1].') where R returns 10 values.",
    "jl-fit-prints-sel-r2-r3" => " First comparison: 159 of 169 matched; second run (after the fix) 166; this third run also 166 of 169. No case changed in either direction and the 3 that fail show the same difference, so nothing was fixed in this run. The 3: rtext of two rma.glmm fits (tau^2 0.2949088 in Julia against 0.2949026 in R, so I^2 prints 0.5431 against 0.5430; R's own tau^2 moves by 9.0e-6 when one count is changed by 1e-12, more than the gap, in a check of 5 December that was not rerun here) and one printed profile grid value (0.26894593 against R's 0.26894592; R itself prints 0.26894593 under the jitter; the grid comes from the fitted tau^2, which is an optimiser result, not a rounding fault of rtext_profile). All three count as failing. Caveat of the independent check, in plain words: the same rma.glmm fit is called R numerical noise here and 'not blamed on R alone' in other comparisons (a standard-error gap of 1.5e-5 against R's own move of 8.8e-6 or 1.5e-6); the verdict here rests on the 5 December test, so the cause is not settled and 'no fault of Julia' is not shown.",
    "jl-matrix-helpers-r2-r3" => " First comparison: 245 of 265 matched; second run (after the fix) 253; this third run also 253 of 265 (251 if the standard errors of rma.ls and selmodel are held to rtol 1e-10 instead of 1e-6). No case changed in either direction and the 12 that fail show the same difference, so nothing was fixed in this run. All 12 are standard errors read from a fit whose optimiser end point differs (se and se_rma return the square root of the diagonal of the fit's covariance matrix): 2 for rma.glmm (0.17556247 against R's 0.17556510, 1.5e-5 relative), 8 for the scale coefficients of rma.ls (3.4e-5 to 6.1e-5 relative) and 2 for the logistic selection model (1.3e-5 to 1.5e-5). R's own movement under the jitter is smaller than the gap, so these count as differences of Julia; the cause lies in the fit, not in se, and is not established. Across the seven records of this comparison, 17 of the 245 first matches compare an NA, NULL or empty value with the same; this was not recounted. Caveat of the independent check: the same rma.glmm fit is classed differently in different comparisons, so its cause is not settled.")
const _R11_REC_NOTE = Dict(
    ("jl-lastnames", "se_rma_fresh") => " The record states rtol 1e-6 for every number, but 10 of its cases are kind A and were compared at 1e-10.")
# --- new comparisons ---
const _R11_LANES = ("jl-mv-cholesky-r2", "jl-progbar", "jl-argsweep-r2")
const _R11_NOTE = " Run of 6 December 2026 against R 4.6.0 with metafor 5.3-4, on the Julia code as it stood that day: the working copy was uncommitted and other people were editing it, so the result holds for that source state only, not for a commit. The full Julia test suite was not run."
const _R11_LANE_NOTE2 = Dict(
    "jl-mv-cholesky-r2" => " Confirmation rerun, not blind. The first run of these 12 cases (12 of 12) read a source tree that was changed while it ran, so this rerun, made on a source state that was the same before and after, is the one cited; the same 12 cases, R results, tolerances and scripts, and the Julia output of all 12 cases is identical in the two runs. Case design and tolerances were written before the first run, but the author had read the Julia source of these code paths, and the fit with fixed variance components has no moderator because the uncentred-year fit of an earlier comparison is known to fail at 1e-10: say 12 of 12, not blind. Two source changes were made in the same work (residuals of rma.mv fits with type rstandard or rstudent under na.exclude now return one value per row with NA for dropped rows as R does; ranef of rma.mv fits under na.fail now leaves the element of each random-effects term empty as R does). These 12 cases change under neither, so they do not measure them; the evidence for the two changes is a probe of 67 further R calls on the same fits (61 matched before the changes, 66 after; the cases were written after the results were known and the changes with the failing list in view) and a test file of 30 tests. Do not read 12 of 12 as a check of those two fixes. One probe case still fails: residuals of type rstudent of the UN fit with NA rows stops in Julia with 'Specified value(s) of rho must be in [-1,1].' where R returns 10 values (a correlation computed in another order of operations gives 1.0000000000000002, which the next fit rejects). Independent check: OK WITH CAVEATS; the 12 were recounted with its own comparator and the counts agree.",
    "jl-progbar" => " Comparison made after the change, not blind in the strict sense: before the change 19 of the 20 call forms stopped with a method error (progbar, parallel); the Julia code was then changed and the 20 R calls were compared once, with the tolerance written before the first R output. All 20 cases are kind A, 20 of 20 matched. What this shows: the arguments progbar, parallel, ncpus and cl are accepted, the models are fitted one after another, and the result equals the call without the arguments and R's result. It does not show a progress bar (progbar = true draws none), real parallel processing (parallel = snow or multicore is accepted and run serially) or a cluster object. The evidence is for progbar = false and serial settings of parallel, on closed-form fits (14 of the 20 cases pass only progbar = false, and three rma.mv cases pass parallel, ncpus or cl); an rma.mv fit with estimated variance components is not covered. The numbers would match R for the call without the arguments before the change as well. No case triggers R's warning for extra arguments or its argument errors; those are covered by a test file only. Known differences of Julia, in plain words: rstandard of rma.uni, rma.mh and rma.peto fits still stops with a method error when given progbar or parallel (R ignores them silently; only rma.mv is silent); the warning for parallel, ncpus and cl on rma.uni, rma.mh and rma.peto fits lists the names in a fixed order where R uses the order of the call; other unknown keyword arguments still raise a method error where R warns and disregards them; a progbar that is not a logical is accepted where R stops. Independent check: OK WITH CAVEATS (recount 20 of 20 with its own comparator; 15 of 18 edge calls against R equal, the three differences being the Julia items above).",
    "jl-argsweep-r2" => "")
# the two optimum checks: notes only (no count, no label)
const _GLMM_OPT_NOTE = " Optimum check of 6 December 2026 (a diagnosis; no source change; this is a note only and enters no count or label). The question was whether R's own refit with tighter settings reaches Julia's value in the rma.glmm cases where Julia and R differ. The criterion set before the run (the coefficients within 1e-7 of R's tightened refit) was NOT met: 5 of 20 fits (18 were needed; the 20 are 10 fits run in Julia and 10 run in another implementation of the same method); for Julia 3 of 10 (three fits whose tau^2 is 0 on both sides); in 1 further Julia case R and Julia both stop with the same text, so no coefficient exists. Measured: for all 13 glmer fits with tau^2 above 0, R's default fit is 2e-6 to 2.8e-4 away from R's own tightened optimum, so R's default end point is not at the optimum of its own objective to 1e-7; R's tightened refits do not agree with each other to 1e-7 (spread up to 5.4e-6, above 1e-7 in 14 of 19 fits); the coefficients lie within 1e-7 of R's default end point in 12 of 19 fits (Julia and the other implementation together) and differ from it by 1.3e-7 to 1.5e-4 in 7. So neither side is at the optimum to 1e-7 and R's tightened refit does not confirm Julia's value either: the differences are not confirmed as an artefact of R's end point. This holds for these 20 chosen fits only. 'Meets the criterion' is not 'matches R' and these figures must not be added to match totals (a fit that matches R in its own comparison fails the criterion here). All five that meet it are fits where Julia already sat on R's default end point. Independent check: OK WITH CAVEATS (recounted 5 of 20 with its own comparator; the check that R's direct call reproduces the objective was applied only to the coefficients and tau^2, not to the objective, for four fits; one fit is a knife edge between two classes; the standard-error differences of several fits are Hessian differences that this check does not address)."
const _LS_OPT_NOTE = " Optimum check of 6 December 2026 (a diagnosis; no source change; this is a note only and enters no count or label). 25 rma.ls models taken from four earlier comparisons were fitted in R and in Julia, and R's own log-likelihood was computed at each end point. Julia: 18 of 25 end points equal R's (coefficients and scale agree at kind B); 5 have the same likelihood as R's to 1e-10 relative although the scale coefficients differ (gaps from 4e-7 up to 4.3, on a flat likelihood where the scale is not identified); 1 is lower than R's by 3.7e-10 in log-likelihood, while R's own end point moves by 4.0e-10 under a 1e-12 jitter, so by the written rule it is R numerical noise; 1 stops (a model with 3 studies: Julia stops with a convergence error where R fits it; R itself stops with the same message on a similar model when 1e-12 is subtracted from the first estimate, but on the unperturbed data this is a real difference of Julia). The criterion that no counted case is a fault of Julia was not met, by this one case. Over the 49 end points that exist the largest log-likelihood difference is 3.7e-10; Julia's own log-likelihood equals R's function evaluated at Julia's scale (kind A, all 49) and Julia's coefficients equal R's weighted least squares at Julia's scale (largest difference 1.1e-11), so Julia computes the same likelihood function as R, and the differences are in where the optimiser stops. Caveats of the independent check, in plain words: '23 of 25' means 'no fault of Julia shown', not 'equal to R' (18 of 25 equal R's end point); the 25 models hold only 22 distinct fits, so the diagnosis rests on 7 models; standard errors and printed text of the scale coefficients, non-default optimisers and the global maximum were not tested."
const NAME_NOTES = [(("rma_glmm", "RmaGlmm", "SummaryGlmm"), _GLMM_OPT_NOTE), (("RmaLs", "permutest_ls", "profile_rma_ls"), _LS_OPT_NOTE)]

# ---- the argument sweep (jl-argsweep-r2): 279 records of the comparison, one per R function, are rewritten to one record per Julia name -------------
# The rows are read from the comparison's own tables (rows-jl-argsweep.tsv: every formal argument of every R function, with its verdict;
# classification.tsv: cause and class of every row that did not match). Counts are made here from those rows; nothing is typed in except the wording.
#   judged = every row that is swept or supplied by the base call (not the '...' rows and not the rows with no value possible: 'not swept').
#   matched = match + both stop (R and Julia stop with the same error text; the error path only).
#   unmatched = differs, rejected by Julia, not comparable (a harness limit, kept as unmatched).
#   The rows of the open question on ignored arguments (Julia has no such keyword and stops; R takes the argument without any effect on the compared output) are LEFT OUT of
#   judged, matched and unmatched, listed in an 'Open question' block with the counts both ways, so they raise or lower no label.
#   (Round 11 reclassified two rows as differences of Julia, ARGSWEEP_RECLASS; in the third run none is left, see below.)
# round 12: the two rows that the independent check of the second run reclassified (profile of rma.mv gamma2, showfit of print.summary.rma) no longer apply: showfit matches in the third run, and
# gamma2 of profile now differs only in one printed line at a variance of 4e-12 (the numbers agree), so the comparison's own class (R numerical noise by the written rule) is used and explained in the note.
const ARGSWEEP_RECLASS = Dict{Tuple{String,String},String}()
const ARGSWEEP_WEAK = Set([("permutest.rma.ls", "btt"), ("selmodel.rma.uni", "prec")])
const ARGSWEEP_WEAK_FN = Set(["rma.glmm", "print.rma.glmm"])
const _ARGSWEEP_13DEC_IDS = Set(["argsweep_fmtt_fresh", "argsweep_plot_selmodel_fresh"])
_tsv(path) = [split(l, '\t'; keepempty = true) for l in readlines(path)]
function argsweep_records(recs::Vector{Ev}, rowsf::AbstractString, clsf::AbstractString; nowlane::AbstractString = "jl-argsweep-r4-j18")
    rows = _tsv(rowsf); rh = rows[1]; ci(h, n) = findfirst(==(n), h)
    R = [Dict(rh[j] => r[j] for j in eachindex(rh)) for r in rows[2:end]]
    cls = _tsv(clsf); ch = cls[1]
    C = Dict((c[ci(ch, "fn")], c[ci(ch, "arg")]) => Dict(ch[j] => c[j] for j in eachindex(ch)) for c in cls[2:end])
    fn2names = Dict{String,Vector{String}}(); fn2ncalls = Dict{String,Int}()
    for e in recs
        m = match(r"^(.*): argument sweep$", e.title); m === nothing && continue
        fn2names[m[1]] = e.names
        c = match(r"; (\d+) R calls", e.rcases); c === nothing || (fn2ncalls[m[1]] = parse(Int, c[1]))
    end
    isE3(r) = r["verdict"] == "rejected" && r["r_effect"] == "False" && occursin("has no such keyword", get(get(C, (r["fn"], r["arg"]), Dict()), "cause", ""))
    nm2rows = Dict{String,Vector{Dict{String,String}}}(); nm2fns = Dict{String,Vector{String}}()
    for r in R, n in get(fn2names, r["fn"], String[])
        push!(get!(nm2rows, n, Dict{String,String}[]), r)
        r["fn"] in get!(nm2fns, n, String[]) || push!(nm2fns[n], r["fn"])
    end
    ne3 = count(isE3, R); ne3 == 7 || warn!("argument sweep: $ne3 rows of the open question on ignored arguments found, 7 expected")
    sanit(x) = replace(replace(replace(String(x), ';' => ','), r"\bthe port\b" => "Julia"), "gap to Julia" => "difference from Julia")
    history = argsweep_history(nowlane)
    out = Ev[]
    for n in sort(collect(keys(nm2rows)))
        rs = nm2rows[n]
        e3 = [r for r in rs if isE3(r)]
        rj = [r for r in rs if r["verdict"] != "not_swept" && !isE3(r)]
        ns = [r for r in rs if r["verdict"] == "not_swept"]
        isempty(rj) && (push!(FRESH_LOG, "argument sweep: no record for $n (every judged row belongs to the open question on ignored arguments: $(join([r["fn"] * "(" * r["arg"] * ")" for r in e3], ", ")))"); continue)
        nv(v) = count(r -> r["verdict"] == v, rj)
        m, d, rej, b, nc = nv("match"), nv("differs"), nv("rejected"), nv("both_stop"), nv("not_comparable")
        J = length(rj); M = m + b; U = J - M
        nswept = count(r -> r["status"] == "swept", rj); nbase = count(r -> r["status"] == "in_base", rj)
        weakm = count(r -> r["verdict"] == "match" && r["status"] == "swept" && r["r_effect"] == "False", rj)
        kinds = unique([r["kind"] for r in rj if r["kind"] in ("A", "B")])
        tolt = join([k == "A" ? "kind A rtol 1e-10 (plus atol 1e-12) for exact-arithmetic results" : "kind B rtol 1e-6 (plus atol 1e-8) for iterative fits" for k in sort(kinds)], "; ")
        isempty(tolt) && (tolt = "text equal after trailing blanks only")
        fns = nm2fns[n]; ncalls = sum(get(fn2ncalls, f, 0) for f in fns)
        ndots = count(r -> r["status"] == "dots", ns); nother = length(ns) - ndots
        rcases = "$J judged arguments (formal arguments of R's $(join(fns, ", ")) in metafor 5.3-4; one R call per argument with ONE value that is not R's default, $nswept swept and $nbase supplied by the base call of the function; not judged: $(length(ns)) ($ndots '...' and $nother with no value possible); $ncalls R calls, calls in R 4.6.0 with metafor 5.3-4). Compared: the numbers and character elements of the returned value, printed text where Julia prints the class as R does, graphics calls for plots; $tolt; text equal after trailing blanks"
        julia = "$M of $J judged arguments match R (post-fix rerun, not blind; same inputs both sides): match $m, both stop with the same error text $b (counted as matches of the error path only), differs $d, rejected by Julia (R returns, Julia stops) $rej, not comparable $nc" * (weakm > 0 ? "; in $weakm of the $m matching swept arguments R's compared output does not change with the argument (they show only that Julia accepts it)" : "")
        # unmatched rows grouped by class and cause
        un = [r for r in rj if r["verdict"] in ("differs", "rejected", "not_comparable")]
        groups = Dict{Tuple{String,String},Vector{Dict{String,String}}}(); order = Tuple{String,String}[]
        for r in un
            c = C[(r["fn"], r["arg"])]; k = (r["fn"], r["arg"])
            cl = haskey(ARGSWEEP_RECLASS, k) ? "port bug" : c["class"]
            ca = haskey(ARGSWEEP_RECLASS, k) ? ARGSWEEP_RECLASS[k] : c["cause"]
            weak = cl == "R numerical noise" && (r["fn"] in ARGSWEEP_WEAK_FN || k in ARGSWEEP_WEAK)
            key = (weak ? "weak noise" : cl, sanit(ca))
            haskey(groups, key) || push!(order, key)
            push!(get!(groups, key, Dict{String,String}[]), r)
        end
        segs = String[]
        for (i, key) in enumerate(order)
            rr = groups[key]; cl, ca = key
            ids = join(["$(r["fn"])/$(r["arg"]): " * sanit(first(get(C[(r["fn"], r["arg"])], "first_difference", ""), 140)) for r in rr], "; ")
            head = cl == "R numerical noise" ? "R numerical noise (written rule): " :
                   cl == "weak noise" ? "R numerical noise by the written rule, but weak (the independent check found that a failing number differs from R by about as much as R moves under the jitter, so read it as the same order as R's own instability, not clear noise): " :
                   cl == "harness limit" ? "harness limit (the call returns an object with nothing to compare; kept as unmatched): " : cl == "port bug" ? "fault of Julia: " : "difference of Julia ($cl): "
            push!(segs, "($i) $(length(rr)) case$(length(rr) == 1 ? "" : "s"), $head$ca. Case id and first recorded difference: $ids.")
        end
        gaps = U == 0 ? "none" : "$U case$(U == 1 ? "" : "s") do$(U == 1 ? "es" : "") not match. " * join(segs, " ")
        # note
        flag(fnlist) = any(f -> f in fns, fnlist)
        note = "One case here is one formal argument of an R function with this Julia name (the rows of every such R function are added). An argument is given ONE value that is not R's default, so a match shows that Julia takes the argument and agrees for that value, not that it agrees for every value. $nbase of the $J judged arguments are carried by the base call of the function (required arguments such as the object), which is weaker evidence than a swept argument. This record rewrites the comparison's per-function records to one record per Julia name; the counts are made from the comparison's table of rows and the table of causes. $history 'Both stop' rows test the error text only. A match is not full-object parity: only elements that both sides carry are compared, printed text is left out of the verdict for functions whose Julia print is not R's, and plots are judged on recorded graphics calls, not pixels; do not quote a largest relative gap for kind B (near-zero values pass on the absolute part)."
        adapt = ""
        flag(["fsn", "hettest", "ranktest", "regtest", "tes", "rcalc"]) && (adapt *= " Some calls were written in Julia's own form (column names given as f(:yi; vi = :vi, data = dat), RFormula for rcalc, boot = false in the base call of hettest), so a match there does not show that R's literal call form works.")
        any(f -> occursin("transf", f) || f in ("predict.rma", "confint.rma.uni", "hc.rma.uni", "forest.rma", "addpoly.rma", "funnel.rma", "cumul.rma.uni", "leave1out.rma.uni", "blup.rma.uni", "ranef.rma.uni", "labbe.rma", "radial.rma", "regplot.rma"), fns) &&
            (adapt *= " The targs convention differs by function in Julia (some call transf(x; targs = ...), others transf(x, targs)), and the calls were written in the form each function takes; a function written in R's form can stop.")
        rcases *= adapt
        if !isempty(e3)
            list = join([r["fn"] * " (" * r["arg"] * ")" for r in e3], ", ")
            julia *= ". OPEN QUESTION (whether Julia should accept these arguments is not yet decided): $(length(e3)) row$(length(e3) == 1 ? "" : "s") of this name are left out of the counts above and move no label: $list. In each, the argument is one that R takes without any effect on the compared output (R ignores it, in one case with a warning) while the Julia method has no such keyword and stops with a method error. Counts both ways: left out (as shown) $M of $J; counted as unmatched $M of $(J + length(e3)); counted as matches $(M + length(e3)) of $(J + length(e3)). The label of this page is the one that follows from the counts without them"
        end
        any(k -> k in ARGSWEEP_WEAK_FN, fns) && (note *= " The rma.glmm rows called R numerical noise are weak: in the independent check of an earlier run many of them had a failing number whose difference from R is larger than R's own movement under the jitter (for example a coefficient gap of 2.2e-5 against an R move of 9.9e-6); the rule counts them as noise because it requires only that SOME number of R moves by more than the gap, and the jitter makes the first count non-integer (4 + 1e-12), which may show lme4's reaction to a non-integer count rather than optimiser noise. Read them as the same order as R's own instability.")
        "profile.rma.mv" in fns && (note *= " The row for gamma2 of profile of rma.mv still counts as differing, but only in one printed line (a value near 4e-12), which R itself changes under the jitter; the numbers agree.")
        push!(out, Ev("argsweep_$(n)_fresh", "$n: argument sweep (every argument of the R function, one non-default value each)", [n], String[], rcases, julia, gaps,
                      "run of 7 December 2026 (post-fix rerun of the argument sweep, not blind): the stored results of the comparison", note))
    end
    out
end
# ids that an earlier record file already uses (the later file gets a new id; figures not touched)
FRESH_RENAME[("jl-emmprep-r3", "emmprep_fresh")] = "emmprep_jl_fresh"
# the dedicated emmprep comparison owns the name emmprep (the text-and-formula comparison also covers it and goes to its note; the weakest label wins)
FRESH_OWNER["emmprep"] = "emmprep_jl_fresh"
# names of the argument sweep that are not exports of the package: Base's show (the printing of every class) and a helper type have no page of their own, so those rows are not attached to a page
# (the print.* rows are in the record of the comparison but nowhere on the site); summary() is Base.summary extended by the package, attached to the two summary types as in round 7
for n in ("show", "Recorder"); FRESH_NAME_MAP[("jl-argsweep-r2", n)] = String[]; end
FRESH_NAME_MAP[("jl-argsweep-r2", "summary")] = ["SummaryRma", "SummaryRmaX"]
const _R11_RULES = Pair{Regex,String}[
    r"the 27 emmprep cases of the Python lane" => "the 27 core emmprep cases",     # the Julia site does not name the Python version outside its own pages
    r"the 27 cases of the Python lane" => "the 27 core cases",
    r"grid options beyond the Python lane" => "grid options beyond the core cases",
    r"\bthe Python lane\b" => "the core cases",
    r"\s*\(planning/w6, ids emmprep\.\*\)" => "",
    r"\s*\(REPORT\.md\)" => "",
    r"\bREPORT\.md\b" => "the comparison report"]
const _R2_MH_NOTE = " Across the seven records of this comparison, 17 of the 245 matches compare an NA, NULL or empty value with the same."


# ---------------------------------------------------------------------------------------------------------------------------------------------
# Round 12 (6 Dec 2026). Wording only, as in rounds 6 to 11: no figure, case id, tolerance or count of a record file is changed, and the record files stay as written.
# Eight post-fix reruns (the Julia code was changed with the failing cases in view; only the Julia side was run again, against the unchanged R results) replace the records of
# the same comparisons at the same place in FRESH_SOURCES. Each note gives the counts of the first comparison, of the previous rerun where there was one, and of this rerun.
# One rerun (text and formula utilities) has 60 cases that passed before and fail now: all are emmprep cases, and the cause is the comparison script (it needs a named tuple, and
# emmprep() now returns another type). They are counted as failing and explained in the note; downward moves are correct.
# ---------------------------------------------------------------------------------------------------------------------------------------------
const _R12_RULES = Pair{Regex,String}[
    r"\s*\(src/port/[A-Za-z0-9_.]+, mtime \d\d:\d\d, new untracked file\)" => "",
    r"\bthis lane's runner \(frozen, not repaired\)" => "the comparison script of this comparison (frozen, not repaired)",
    r"\bsrc/port/[A-Za-z0-9_.]+" => "the Julia source",
    r"\(Main\.Metafor\.EmmGrid\)" => "(EmmGrid)",
    r"\bport-state[A-Za-z0-9_-]*\.txt" => "the recorded source state",
    r"\bin lane jl-[a-z0-9-]+" => "in another comparison",
    r"\blane jl-[a-z0-9-]+" => "another comparison"]
_r12w(lane0, x::AbstractString) = lane0 in keys(_R12_PREV) ? foldl((s, r) -> replace(s, r), _R12_RULES; init = String(x)) : String(x)
const _R12_NOTE = " Post-fix rerun of 6 December 2026, not blind: after the earlier run of this comparison the Julia code was changed by someone who could see which cases failed, and only the Julia side was run once more against the unchanged R results (R 4.6.0 with metafor 5.3-4; R was not run again; cases, tolerances and compare rules are unchanged, and the files of the earlier run were kept intact and checked). A match here shows that a known difference is gone, not that Julia agrees on unseen inputs. This record replaces the record of the earlier run of the same comparison. The Julia code was an uncommitted working copy (the last commit plus about 42 modified or new files) that several people were editing that night; it did not change during the run, so the result holds for that state only, not for a commit, and a gain cannot be credited to one person's change. The full Julia test suite was not run."
const _R12_LANE_NOTE = Dict(
    "jl-w2-listrma-coercion-thin-r2" => " Counts. First comparison (run once, no rerun between): 1218 of 1484 record-cases matched (910 of 1086 R cases). This post-fix rerun: 1438 of 1484 record-cases (1057 of 1086 R cases); 220 record-cases went from fail to pass and none the other way. What now works: coercion of cumulative results, of leave-one-out results of rma.mh and rma.peto fits and of matreg predictions (as_data_frame, as_matrix, head, tail), negative and zero subscripts of the variance-matrix subset, and as_data_frame of selection-model confidence intervals. The 46 record-cases (29 R cases) that still fail: the flat scale part of rma.ls (R numerical noise by the written rule, and one optimiser difference), rma.glmm UM.FS optimiser differences, a boundary variance of rma.mv (R numerical noise), four predict cases of rma.mv with struct UN (no tau2.level), three na.exclude predict cases of rma.mv, vif of rma.glmm (returns a table without the vif entry), three k = 1 vcov(type = obs) cases (R returns a bare number, Julia a one-by-one matrix), one case where R fails with an internal error text and Julia with another, and one new failure: confint of a selection model no longer stops, the coercion works, but one value is 3.718 in Julia and NaN in R (not investigated; the cause sentence stored for it is out of date). The cause sentences of the cases below were written for the first comparison and may describe differences that are fixed now: trust the counts, not those sentences. Independent check: OK WITH CAVEATS. It re-ran Julia on the same source and found the same pass flags for every case, and no case that went from pass to fail. Caveats in plain words. (1) The gain belongs to the working copy as a whole, not to one change. (2) 46 record-cases still fail: coercion is not matched everywhere. (3) Cases where both sides stop count as matches even when the texts differ; subset_vcovmat and format_vcovmat say 'subscript out of bounds' where R says 'incorrect number of dimensions'. (4) Matches where R returns an empty or NULL value are counted as matches (23 cases of head_list_rma, 47 of tail_list_rma, 26 of subset_list_rma); they passed before the fix as well, so they add nothing to the gain. (5) The Julia values of this comparison are not stored, so the check rests on re-running the same comparison script, not on a second comparator. The caveats of the first comparison (records are not independent, because one R call appears in several records; head, tail and the bracket method are compared only through as_data_frame of the result; NA and NaN are not told apart; R warnings are not compared) still apply.",
    "jl-w2-escalc-frame-containers-r2" => " Counts. First comparison (run once, no rerun between): 2219 of 2358 matched (139 failing). This post-fix rerun: 2309 of 2358 (49 failing); 90 went from fail to pass and none the other way. Gains by name (before to after, of total): EsFrame 273 to 280 of 280, EsFactor 18 to 23 of 23, EFactor 11 to 27 of 27, HFactor 10 to 22 of 22, rsubset 264 to 284 of 287, aggregate 88 to 106 of 106, rbind 54 to 57 of 57, cbind 56 to 57 of 57, ECol 23 to 26 of 36, FmtChar 39 to 41 of 42, print_escalc 92 to 94 of 94, EscalcFrame 222 to 223 of 227; the other names are unchanged. The 49 that still fail are none numeric: dollar access of a column on an escalc result (the struct field instead of the column, 10), setting a column to nothing (4), rsubset with drop = TRUE (R returns a list, 3), six cases where R's own to.wide stops with an internal error and Julia returns a table, integer class lost in to_wide and to_long (14), rownames of a named vector (7), four faults of the comparison script (reported, not repaired) and one empty-input case of fmtx. Independent check: OK WITH CAVEATS. It re-ran Julia on the same source and found the same pass flags for every case, and no case that went from pass to fail. Caveats in plain words. (1) The gain belongs to the working copy as a whole, not to one change. (2) The 49 still failing are mostly MatrixColumn (15), ECol (10) and NamedVec (7); the comparison is not fully matched. (3) The Julia values of this comparison are not stored, so the check rests on re-running the same comparison script. (4) The caveats recorded for the first comparison still apply: about 178 of the matches are an absent or empty result against nothing, a stop counts as a match whatever the error (Julia also stops in 58 of 64 cases where R stops, 53 with R's message), NA and NaN are not told apart, and several names are container labels exercised only through other functions.",
    "jl-w2-result-classes-r3" => " Counts. First comparison: void (the comparison script wrote every case where R returns a result as failed because of one fault in the script, so only the 177 cases where R stops were really compared). Previous rerun, after the script was repaired: 431 of 1194 matched. This rerun (third run of this comparison): 431 of 1194 again; no gain, 0 cases went from fail to pass and 0 the other way, and the per-type counts of all 23 types are identical. Only two things changed: the stop text of cumul on an rma.ls fit is now equal to R's (177 of 177 stops have R's text, 176 before), and the order element of a cumulative result is now a number as in R (it was text); 51 failing cases have a changed list of issues, none changed verdict. The 763 that fail keep their causes. Independent check: OK WITH CAVEATS. Its own comparator, written from the comparison plan, gives 431 of 1194 on both runs and agrees with the comparison on every case. Caveat in plain words: no improvement may be claimed for the result classes beyond those two changes, and the cumulative result still fails 50 of 50 R-result cases. The paragraph below is from the previous rerun; its counts hold unchanged.",
    "jl-w2-plot-data-thin-r2" => " Counts. First comparison (run once, no rerun between): 543 of 588 R cases matched (45 failing). This post-fix rerun: 552 of 588 (36 failing); 9 went from fail to pass and none the other way, and all 36 that still fail show the same difference text as before. The 9: baujat of rma.mh and rma.peto fits now works without passing the tables (7 cases), baujat of an rma.mv fit now stops with R's text (1 case), and plot_selmodel of a wrong argument class now gives R's text (1 case). None of these is among the changes the person who made the fix listed; they come from other people's edits of the baujat and selection-model plot code that night. Independent check: OK WITH CAVEATS (the counts are right; it re-ran the comparison and got the same pass flags and difference texts for all 591 case ids, and read all 9 gains: they compare real drawn numbers, not empty results). Caveats in plain words. (1) The 5 faults of the comparison script from the earlier run are still not repaired; only 2 of them were confirmed in corrected form, so they are not claimed to pass. Three of them are about the number of digits in axis labels (Julia gives -2.5 for digits = 3 where R gives -2.500, so the labels a user sees differ from R's), one is R's NA passed as NaN, and one is a fault of an R helper. (2) The 36 failures are: 5 faults of the script, 4 R faults, 4 cases called R numerical noise by the written rule, and 23 differences of Julia (10 are rma.glmm optimiser differences of 1e-6 to 2.5e-5, 2 are missing methods for addpoly of rma.glmm and rma.mv fits, 6 are error texts or argument-class checks, 1 is a plain bug, 1 a numerical difference in rma.mv, 1 a rounding-level difference and 2 are undetermined between R noise and a difference of Julia). (3) 40 of the matches are cases where only R stops (plot_rma_glmm, plot_rma_mv, qqnorm_rma_glmm, qqnorm_rma_mv): those four names have no numeric evidence. (4) What is compared is plot data and recorded graphics calls, not pixels; kind B (1e-6) is applied to every number of a kind B case. The remark that the result for baujat of rma.mh and rma.peto fits had no numeric match is out of date: those cases pass now.",
    "jl-w2-summary-sel-matreg-objects-r2" => " Counts. First comparison (run once, no rerun between): 702 of 880 matched (178 failing). This post-fix rerun: 762 of 880 (118 failing); 60 went from fail to pass and none the other way. All 60 are the stored-call cases (RmaCall went from 18 to 78 of 153 matched): the call is now stored in R's order of arguments (50 rma.uni, 9 rma.ls, 1 rma.mv fits). Every other record has the same counts as before. Of the 118 that still fail, 95 show the same difference text and 23 a changed one (the position of the test argument in the stored call of rma.mv fits moved; the difference remains). Still failing: 75 call cases (29 selection-model fits store no call, 23 rma.mv fits store test = z although the caller did not give it, 15 rma.mh and 8 rma.peto fits return no call), 18 fit and 18 summary cases (rma.glmm optimiser end points, the flat scale part of rma.ls, selection-model Hessian standard errors, one borderline rma.mv case), and 7 confint cases of rma.mv. Independent check: OK WITH CAVEATS. It re-ran the comparison and got the same pass flags and difference texts for all 880 cases, and compared 146 call cases by its own text comparison (71 equal; with 7 where both sides stop that is the 78 matches). Caveats in plain words. (1) The 60 gains come from the change that stores the call in R's order, which belongs to the fix; no number-valued case changed. (2) The summary records are still not independent of the fit record, so they add little beyond the type check. (3) What is left of the call differences is mainly Julia recording defaults such as test = z for rma.mv, not the order. (4) The caveats of the first comparison that concern empty results, repaired matrices, shared messages, knife-edge errors, near-zero values and borderline rma.glmm and rma.ls cases still apply; the statement that 135 call cases are clear differences of Julia is out of date (75 now).",
    "jl-w2-text-formula-utils-r3" => " Counts. First comparison: 992 of 1173 matched; after two faults of the comparison script were corrected, 1035 of 1173 (the previous rerun). This rerun (third run): 985 of 1173, which is 50 fewer. 10 cases went from fail to pass (formula utilities: deparse_formula 7, now 57 of 57, and update_formula 3, now 46 of 46) and 60 went from pass to fail. REGRESSIONS, stated plainly: all 60 are emmprep cases (40 argument cases and 20 keyword cases), and every one now fails with the message 'result is not a named tuple (EmmGrid)'. The cause is not a numeric difference. emmprep() was changed after the previous run to return an EmmGrid object instead of a named tuple of the inputs of the qdrg function; the comparison script, which was frozen, can read only a named tuple, so it cannot look inside the new result. Whether the new EmmGrid agrees with R was not tested here (the dedicated emmprep comparison, rerun on 7 December 2026, reads the new object). These 60 are counted as failing, as the comparison counted them: the emmprep record in this comparison goes from 83 of 134 to 23 of 134 matched, and the new figure is not a measure of emmprep; it must not be compared with the old one. Five more emmprep cases changed text and still fail (four rma.glmm cases that used to stop as not implemented and now return an EmmGrid, and one case whose earlier difference is hidden behind the same fault). The fix of the stored-call order flipped none of the 16 failing fit_call cases: they fail on a recorded default method or test, or a missing call, not on order. Independent check: OK WITH CAVEATS. It re-ran Julia on the same source and found the same pass flags and difference texts for all 1173 cases, ran R itself to confirm the oracle values of the 10 gains, and confirmed the 60 regressions and their cause. Caveats in plain words. (1) Do not quote 985 of 1173 as a fall in the quality of Julia: quote formula and update utilities 57 of 57 and 46 of 46, and say that emmprep cannot be tested with this comparison script; the dedicated emmprep comparison reads the EmmGrid. (2) The gains are from the change that the person who made the fix owns, and were confirmed against R. (3) A small remaining risk, by inspection only: the stored call of rma.mh and rma.peto fits is keyed by a number, so two fits with the same variance of the pooled estimate but different calls could share one entry; no case here tests it. The caveats of the previous rerun still apply, apart from the emmprep figures: quote matches as 'matched', not as 'numerically verified' (114 matches are only 'Julia also stops'); formula and formula_rma have few real text matches; reporter notes partly echo R's input; the rma.glmm coefficient (3.0e-5) and the rma.ls scale standard error (5.9e-4) differences are not established as R noise; text records exercise no numeric tolerance. Open Julia items: rtext of blup and ranef raises an error (8 cases).",
    "jl-resid-influence-allclasses-r4" => " Counts. First comparison (frozen): 318 of 527 matched; after four repairs of the comparison script, 418; second run (after the fix of the Julia code) 515; third run 519; this fourth run 519 of 527 again. No case went from fail to pass or from pass to fail, the 8 that fail show the same difference text character for character, and the Julia output is identical to that of the third run apart from timings. No change was expected: the changes made since (formula utilities, stored call order, confint and profile of rma.mv) do not touch the residual, influence and blup functions. Independent check: OK WITH CAVEATS. Its own comparator reproduces 519 of 527 with the same 8 failures (it disagreed on 6 influence cases at first, because it compared study labels as numbers and the logical vector of NA positions; after ignoring those type differences it agrees). The paragraph below describes the third run, of which this run is a repeat on the current source.")
# records whose own sentence is out of date after the rerun
const _R12_REC_NOTE = Dict(
    ("jl-w2-summary-sel-matreg-objects-r2", "RmaCall_fresh") => " Only the stored content of the call is compared. After the fix 78 of the 153 cases match (18 before): the 60 cases that differed only in the order of the arguments now match (50 rma.uni, 9 rma.ls, 1 rma.mv fits). The 75 that still fail: 29 selection-model fits store no call, 23 rma.mv cases store a test argument that the caller did not give, and 23 rma.mh and rma.peto cases return no call.")

# ---------------------------------------------------------------------------------------------------------------------------------------------
# Round 13 (7 Dec 2026). Seven post-fix reruns, not blind, replace the records of the same comparisons. Wording only: no case id, tolerance or count of a record file is changed
# and no rule that decides a label is touched. Every count in the notes below is read from the stored results of the runs (_passmap, argsweep_history), none is typed.
# The notes of rounds 10 to 12 for these comparisons are NOT carried over (their counts and some of their causes are out of date); the caveats that still hold are restated.
# ---------------------------------------------------------------------------------------------------------------------------------------------
const _R13_PREV = Dict("jl-bias-infl-prints-r2" => "jl-bias-infl-prints", "jl-w2-result-classes-r4" => "jl-w2-result-classes-r3",
                       "jl-w2-text-formula-utils-r4" => "jl-w2-text-formula-utils-r3", "jl-w2-listrma-coercion-thin-r3" => "jl-w2-listrma-coercion-thin-r2",
                       "jl-w2-summary-sel-matreg-objects-r3" => "jl-w2-summary-sel-matreg-objects-r2", "jl-w2-escalc-frame-containers-r3" => "jl-w2-escalc-frame-containers-r2",
                       "jl-argsweep-r4" => "jl-argsweep-r3")
# the runs of each comparison in order: (words, folder, results file); the last one is the rerun that is shown
const _R13_RUNS = let runs(file, folders...) = [(w, f, file) for (w, f) in folders]
    Dict("jl-bias-infl-prints-r2" => runs("results-jl-bias-infl-prints.json", ("first comparison", "jl-bias-infl-prints"), ("this rerun", "jl-bias-infl-prints-r2")),
         "jl-w2-result-classes-r4" => runs("results-jl-w2-result-classes.json", ("first comparison (void for the cases where R returns a result: a fault of the comparison script)", "jl-w2-result-classes"),
                                           ("after the repair of the script", "jl-w2-result-classes-r2"), ("rerun of 6 December", "jl-w2-result-classes-r3"), ("this rerun", "jl-w2-result-classes-r4")),
         "jl-w2-text-formula-utils-r4" => vcat([("first comparison", "jl-w2-text-formula-utils", "results-jl-w2-text-formula-utils.json")],
                                           runs("results-jl-w2-text-formula-utils-r2.json", ("after two faults of the script were corrected", "jl-w2-text-formula-utils-r2"), ("rerun of 6 December", "jl-w2-text-formula-utils-r3"), ("this rerun", "jl-w2-text-formula-utils-r4"))),
         "jl-w2-listrma-coercion-thin-r3" => runs("results-jl-w2-listrma-coercion-thin.json", ("first comparison", "jl-w2-listrma-coercion-thin"), ("rerun of 6 December", "jl-w2-listrma-coercion-thin-r2"), ("this rerun", "jl-w2-listrma-coercion-thin-r3")),
         "jl-w2-summary-sel-matreg-objects-r3" => runs("results-jl-w2-summary-sel-matreg-objects.json", ("first comparison", "jl-w2-summary-sel-matreg-objects"), ("rerun of 6 December", "jl-w2-summary-sel-matreg-objects-r2"), ("rerun of 7 December", "jl-w2-summary-sel-matreg-objects-r3")),
         "jl-w2-escalc-frame-containers-r3" => runs("results-jl-w2-escalc-frame-containers.json", ("first comparison", "jl-w2-escalc-frame-containers"), ("rerun of 6 December", "jl-w2-escalc-frame-containers-r2"), ("this rerun", "jl-w2-escalc-frame-containers-r3")))
end
function _passmap(folder, file)
    f = joinpath(W5, folder, file)
    isfile(f) || (warn!("stored results of a comparison run not found: $f"); return Dict{String,Bool}())
    d = JSON.parsefile(f); c = get(d, "cases", d)
    c isa AbstractDict ? Dict{String,Bool}(String(k) => get(v, "pass", get(v, "passed", false)) === true for (k, v) in c) :
                         Dict{String,Bool}(String(get(v, "id", get(v, "rcase", ""))) => get(v, "pass", get(v, "passed", false)) === true for v in c)
end
const _R13_HISTORY = Dict{String,String}()
_r13_history(lane0) = get!(_R13_HISTORY, lane0) do
    runs = _R13_RUNS[lane0]; maps = [_passmap(f, file) for (_, f, file) in runs]
    parts = ["$(runs[i][1]): $(count(values(maps[i]))) of $(length(maps[i])) matched" for i in eachindex(runs)]
    old, new = maps[end-1], maps[end]
    keys(old) == keys(new) || warn!("round 13: the case ids of the last two runs of $lane0 differ")
    up = count(k -> new[k] && !get(old, k, false), keys(new)); down = count(k -> !new[k] && get(old, k, false), keys(new))
    " Counts of the whole comparison, read from the stored results of each run: " * join(parts, "; ") * ". Against the run before it, cases that went from not matching to matching: $up; from matching to not matching: $down."
end
function argsweep_history(nowlane::AbstractString = "jl-argsweep-r4-j18")
    ok = ("match", "both_stop")
    function load(folder)
        f = _fresh_path("$folder/rows-jl-argsweep.tsv"); f === nothing && return nothing
        T = _tsv(f); h = T[1]; col(n) = findfirst(==(n), h)
        Dict((String(r[col("fn")]), String(r[col("arg")])) => String(r[col("verdict")]) for r in T[2:end])
    end
    second, third, fourth = load("jl-argsweep-r2"), load("jl-argsweep-r3"), load("jl-argsweep-r4")
    any(isnothing, (second, third, fourth)) && return ""
    say(d) = (n(v) = count(==(v), values(d)); "match $(n("match")), differs $(n("differs")), rejected by Julia (R returns, Julia stops) $(n("rejected")), both stop $(n("both_stop")), not comparable $(n("not_comparable")), not swept $(n("not_swept"))")
    up = count(k -> fourth[k] in ok && !(get(third, k, "") in ok), keys(fourth)); down = count(k -> !(fourth[k] in ok) && get(third, k, "") in ok, keys(fourth))
    "Post-fix rerun of 7 December 2026, not blind: the Julia code was changed with the failing rows in view and only the Julia side was run again, against the unchanged R results. An earlier first run showed faults of the comparison script; they were corrected with its results in view, it is superseded and not used. Counts over all $(length(fourth)) rows, read from the row tables of each run. Corrected run: $(say(second)). Rerun of 6 December: $(say(third)). This rerun: $(say(fourth)). Rows that went from not matching to matching since the rerun of 6 December: $up; the other way: $down. No independent check of this rerun is recorded. The source was an uncommitted working copy, so the result holds for that state only. Profile of rma.mv for gamma2 still counts as differing, in one printed line at a value near 4e-12 that R itself changes under the jitter." * _argsweep_j18_sentence(fourth, load("jl-argsweep-r4-j18"), nowlane == "jl-argsweep-r4-j18") * (nowlane in ("jl-argsweep-r4-j21", "jl-argsweep-r4-j23", "jl-argsweep-regtest-r2-j26", "jl-predict-print-r2-12dec", "jl-selmodel-fmtt-r3-13dec") ? _argsweep_j21_sentence(load("jl-argsweep-r4-j18"), load("jl-argsweep-r4-j21"), nowlane == "jl-argsweep-r4-j21") : "") * (nowlane in ("jl-argsweep-r4-j23", "jl-argsweep-regtest-r2-j26", "jl-predict-print-r2-12dec", "jl-selmodel-fmtt-r3-13dec") ? _argsweep_j23_sentence(load("jl-argsweep-r4-j21"), load("jl-argsweep-r4-j23"), nowlane == "jl-argsweep-r4-j23") : "") * (nowlane in ("jl-argsweep-regtest-r2-j26", "jl-predict-print-r2-12dec", "jl-selmodel-fmtt-r3-13dec") ? _argsweep_j26_sentence(load("jl-argsweep-r4-j23"), load("jl-argsweep-regtest-r2-j26"), nowlane == "jl-argsweep-regtest-r2-j26") : "") * (nowlane in ("jl-predict-print-r2-12dec", "jl-selmodel-fmtt-r3-13dec") ? _argsweep_12dec_sentence(load("jl-argsweep-regtest-r2-j26"), load("jl-predict-print-r2-12dec"), nowlane == "jl-predict-print-r2-12dec") : "") * (nowlane == "jl-selmodel-fmtt-r3-13dec" ? _argsweep_13dec_sentence(load("jl-predict-print-r2-12dec"), load("jl-selmodel-fmtt-r3-13dec/merged")) : "")
end
function _argsweep_j18_sentence(before, now, own::Bool = true)
    now === nothing && return ""
    ok = ("match", "both_stop")
    up = count(k -> now[k] in ok && !(get(before, k, "") in ok), keys(now)); down = count(k -> !(now[k] in ok) && get(before, k, "") in ok, keys(now))
    " Run once more on 8 December 2026 (not blind) after further changes of the Julia code, with the same calls, tolerances and stored R results; $(own ? "the rows of this record are those of that run" : "the rows of the later run described below replace them"). Rows that went from not matching to matching: $up; the other way: $down."
end
const _R13_NOTE = " Post-fix rerun of 7 December 2026, not blind: after the earlier run of this comparison the Julia code was changed by someone who could see which cases failed, and only the Julia side was run again against the stored R results (R 4.6.0 with metafor 5.3-4; R was not run again; the case list, tolerances and R results are unchanged copies). A match here shows that a known difference is gone, not that Julia agrees on unseen inputs. This record replaces the record of the earlier run. The Julia code was an uncommitted working copy, so the result holds for that state only, not for a commit. No independent check of this rerun is recorded, and the full Julia test suite was not run."
const _R13_LANE_NOTE = Dict(
    "jl-bias-infl-prints-r2" => " Printed text is compared after trailing blanks and outer empty lines are removed; R warnings and messages are not compared.",
    "jl-w2-result-classes-r4" => " What a full match means: the object has R's element names and values. It does not test printing, plotting or methods. A case where both sides stop counts as a match, and ConfintMvError is tested only in that way. Elements of R's object that Julia does not carry are not compared, and which Julia type is returned is not part of pass or fail. rma.glmm is covered by very few fits and should not be described as matching on the strength of these records; selection models and matreg objects are not covered. Many remaining differences are in which elements the object has, or in study labels held as text where R holds numbers.",
    "jl-w2-text-formula-utils-r4" => " The emmprep figure here is not a measure of emmprep: the comparison script is frozen and cannot read the EmmGrid object that emmprep() returns; the dedicated emmprep comparison reads it. A case where Julia also stops counts as a match whatever the message, so quote these as matched, not as numerically verified. formula and formula_rma are compared without blanks, and the reporter notes partly echo R's input. The sentence of reporter that names the software differs on purpose. Text records use no numeric tolerance.",
    "jl-w2-listrma-coercion-thin-r3" => " The records are not independent, because one R call appears in several records. A match of an empty or NULL result with the same counts as a match; head, tail and the bracket method are compared only through as_data_frame of the result; NA and NaN are not told apart; R warnings are not compared. Cases where both sides stop count as matches. The remaining differences come from the fits, from predict and vif results, from one confidence limit of a selection model (cause not investigated) and from one error text.",
    "jl-w2-summary-sel-matreg-objects-r3" => " The summary records are not independent of the fit record, so they add little beyond the type check. Some matches compare empty results or values that are NA on both sides, and numbers near zero pass on the absolute part of the tolerance. Printed text is not compared. The remaining differences are in numbers of fits that are hard to optimise (rma.glmm, location-scale and selection models, some rma.mv fits) and in confidence intervals of rma.mv fits.",
    "jl-w2-escalc-frame-containers-r3" => " None of the remaining differences is a numeric one: they are differences of the kind of object returned, cases where R's own to.wide stops with an internal error and Julia returns a table, and faults of the comparison script that were not repaired. An absent or empty result against nothing counts as a match, a stop counts as a match whatever the error, NA and NaN are not told apart, and several names are containers that are exercised only through other functions.")
# wording of the record files of round 13 that is out of date or names internal files (applied before the earlier wording rules)
const _R13_RULES = Pair{Regex,String}[
    r"\(fresh run, same inputs both sides\)" => "(post-fix rerun, not blind; same inputs both sides)",
    # result classes: the element 'digits' is now present in these four types
    r"R stores the print digits in the element 'digits'; the port's result has no such element \(or holds nothing there\); for the types without a model \(Rosenthal, Orwin, Rosenberg\) R also has" => "for the types without a model (Rosenthal, Orwin, Rosenberg) R has",
    r"R stores the print digits in the element 'digits'; the port's result has no such element \(or holds nothing there\) \(tes of a model with moderators: R's list also keeps 'theta\.lim' with the value NULL, the port holds nothing there; the harness counted that as a missing name, a harness fault that changes no count\)" =>
        "for tes of a model with moderators R's list keeps 'theta.lim' with the value NULL where the port holds nothing: the harness counted that as a missing name, a harness fault that changes no count",
    r"R stores the print digits in the element 'digits'; the port's result has no such element \(or holds nothing there\); the struct has two fields R's list has not" => "the struct has two fields R's list has not",
    r"R's 'digits' is missing in the port; the port exposes" => "the port exposes",
    # coercions: the missing method exists now; one value differs
    r"a port bug \(missing method\): confint\(\) of a selmodel fit returns.*?returns the table\." => "a port difference, cause not investigated: the coercion of the confidence interval of a beta selection model now works, but one value differs from R (shown in the recorded difference).",
    # stored calls: rma.mh, rma.peto and rma.mv now match
    r"\(method for rma_uni, test for rma_mv\)" => "(method, for rma.uni and location-scale fits)",
    r"a port gap: rcall\(\) is nothing for a fit built directly by rma_mh\(\), rma_peto\(\) or selmodel\(\).*?calls match\." => "a naming difference: for a selection model built directly, R records the function name selmodel.rma.uni in the call and the port records selmodel.",
    r" To be rerun in an -r2 lane\." => " The comparison script has not been repaired.",
    r"REGRESSION \(pass to fail\) caused by a change of the port outside this fix: " => "these passed in an earlier run and fail since a change of Julia made on 6 December 2026: ",
    r"instead of the named tuple the first run saw" => "instead of the named tuple of the earlier runs",
    # notes of the record files
    r"The first compare of lane jl-w2-result-classes was void.*?same tolerances\. " => "",
    r"The port source was being changed by another team during the (?:run|day) \([^()]*(?:\([^()]*\))?[^()]*\), so the comparison is not blind to (?:those )?fixes\." => "",
    r"The port source was being changed by another team during the (?:run|day) \([^()]*\), so the comparison is not blind to (?:those )?fixes\." => "",
    r"; the port source was being changed by another team during the run \([^()]*\), so the comparison is not blind to those fixes\." => ".",
    r"The comparison is not blind to fixes: the port source was being edited by another team \([^()]*\)\. " => "",
    r"SPEC\.md, TOLERANCE\.md, the oracle and the runner were fixed before the one port run; first-compare/ holds the frozen files\." => "The case list, tolerances, R results and comparison script were fixed before the first run.",
    r", and it is not blind to fixes made in the port source by another team up to the run \([^()]*\)" => "",
    r"the comparison was run once and frozen \(first-compare/\)" => "that run was frozen",
    r"; rdiag-jl-bias-infl-prints\.log\)" => ")",
    r"\s*\(rdiag-jl-bias-infl-prints\.log\)" => ""]
_r13w(lane0, x::AbstractString) = lane0 in keys(_R13_PREV) ? foldl((s, r) -> replace(s, r), _R13_RULES; init = String(x)) : String(x)
const _R13_SOURCE = "run of 7 December 2026 (post-fix rerun, not blind) against the stored R results of the earlier comparison"

# The clubSandwich comparison is a run log, not a record file: build the record from the log, the oracle and the harness header.
# Everything below is read from those three files; nothing is typed in except the wording. A tolerance token exists only if the harness
# header states the tolerance; a case counts as matched only if no mismatch line names it.
function club_record(folder::AbstractString = "jl-fits-club")
    dir = joinpath(W5, folder)
    logf, orf, runf = joinpath(dir, "run-club.log"), joinpath(dir, "oracle-club.json"), joinpath(dir, "run-club.jl")
    if !all(isfile, (logf, orf, runf))
        push!(FRESH_LOG, "clubSandwich record skipped: one of run-club.log, oracle-club.json, run-club.jl is missing under $(dir)")
        return nothing
    end
    lines = readlines(logf)
    m = isempty(lines) ? nothing : match(r"club comparison: (\d+) R cases, (\d+) numbers compared, (\d+) mismatches, largest relative gap among matches (\S+)", lines[1])
    if m === nothing
        push!(FRESH_LOG, "clubSandwich record skipped: the first line of run-club.log is not the expected summary line")
        return nothing
    end
    ncase, nnum, nbad = parse(Int, m[1]), parse(Int, m[2]), parse(Int, m[3]); gap = parse(Float64, m[4])
    O = JSON.parsefile(orf)
    ids = [string(c["id"]) for c in O["cases"]]
    ncase == length(ids) || warn!("clubSandwich record: run-club.log says $ncase R cases, oracle-club.json holds $(length(ids))")
    rlines = lines[2:end]
    badids = Set(id for l in rlines for id in ids if startswith(l, id * "/") || startswith(l, id * ":"))
    length(rlines) == nbad || warn!("clubSandwich record: run-club.log says $nbad mismatches but lists $(length(rlines)) mismatch lines")
    matched = length(ids) - length(badids)
    tm = match(r"Tolerance, fixed before the run: relative (\d(?:\.\d+)?e-\d+) \+ absolute (\d(?:\.\d+)?e-\d+)", read(runf, String))
    tol = tm === nothing ? "no tolerance is stated in the harness" : "rtol $(tm[1]) (plus atol $(tm[2])) for every number"
    meta = get(O, "meta", Dict()); rver = string(get(meta, "R", "R version not recorded")); cver = string(get(meta, "clubSandwich", "?")); mver = string(get(meta, "metafor", "?"))
    nuni, nmv = count(startswith("uni/"), ids), count(startswith("mv/"), ids)
    Ev("robust_club_fresh", "robust with clubSandwich = TRUE (CR2, Satterthwaite degrees of freedom)", ["robust"], String[],
       "$(length(ids)) (fresh R calls with clubSandwich = TRUE: $(nuni) REML rma.uni fits on bcg and $(nmv) rma.mv fits on konstantopoulos2011, clustered; $(nnum) numbers compared (beta, se, zval, pval, ci, vb, QM, ddf, dfs, n); made with $(rver), clubSandwich $(cver), metafor $(mver)); $(tol)",
       "$(matched) of $(length(ids)) matched (fresh run, same inputs both sides). $(nnum - nbad) of $(nnum) numbers within the tolerance (largest relative gap among the numbers that matched, where the R value is at least 1e-3: $(round(gap, sigdigits = 2))).",
       isempty(rlines) ? "none" : "$(nbad) mismatch(es): " * join(first(rlines, 5), "; "),
       "fresh run 3 Dec 2026: planning/w5/jl-fits-club/run-club.log",
       note = "A small record (6 cases). It was made with $(rver) because clubSandwich is installed only there; the other fresh records were made with R 4.6.0. Only these six calls are covered.")
end

# 8 December 2026: ten comparisons were copied to folders ending in -fix1 and run again on the current Julia code, either after a repair of a fault in the
# comparison script or to state in the record the tolerance the script already applied (not blind; REPAIRS.md in each folder). A -fix1 folder is read
# through the folder it was copied from, so the tables of the earlier rounds apply unchanged; _fix1_note says what happened since.
const _FIX1 = Dict(l * "-fix1" => (l, repaired, file) for (l, repaired, file) in (
    ("jl-matreg-methods", true, "results-jl-matreg-methods.json"), ("jl-listrma", true, "results-jl-listrma.json"),
    ("jl-model-utils", false, "results-jl-model-utils.json"), ("jl-lastnames-r3", false, "results-jl-lastnames.json"),
    ("jl-matrix-helpers-r2-r3", false, "results-jl-matrix-helpers.json"), ("jl-bias-infl-prints-r2", false, "results-jl-bias-infl-prints.json"),
    ("jl-fit-prints-sel-r2-r3", false, "results-jl-fit-prints-sel.json"), ("jl-w2-escalc-frame-containers-r3", true, "results-jl-w2-escalc-frame-containers.json"),
    ("jl-w2-plot-data-thin-r2", true, "results-jl-w2-plot-data-thin.json"), ("jl-emmprep-r3", false, "results.json")))
const _FIX1_NOTES = Dict{String,String}()
_fix1_note(lane) = get!(_FIX1_NOTES, lane) do
    orig, repaired, file = _FIX1[lane]
    function verdicts(f)
        d = JSON.parsefile(joinpath(W5, lane, f)); c = get(d, "cases", d)
        ok(v) = haskey(v, "verdict") ? v["verdict"] == "match" : get(v, "pass", get(v, "passed", false)) === true
        Dict{String,Bool}(c isa AbstractDict ? (String(k) => ok(v) for (k, v) in c) : (String(get(v, "id", get(v, "rcase", ""))) => ok(v) for v in c))
    end
    old = verdicts(replace(file, ".json" => ".before-fix1.json")); new = verdicts(file)
    keys(old) == keys(new) || warn!("$lane: the case ids differ from those of the run before")
    up = count(k -> new[k] && !get(old, k, false), keys(new)); down = count(k -> !new[k] && get(old, k, false), keys(new))
    " Since the runs described above (8 December 2026, not blind): the Julia side was run once more on the current Julia code, after the earlier results had been seen, with the same cases and tolerances. " *
    (repaired ? "Faults of the comparison script were repaired first, as stated in the records concerned; where a sentence above says such a fault is not repaired, it describes the earlier run. " :
                "The comparisons were not changed; the records concerned now state the tolerance the comparison script already applied. ") *
    "Cases of the whole comparison that matched: $(count(values(old))) of $(length(old)) before, $(count(values(new))) of $(length(new)) now; from not matching to matching: $up; from matching to not matching: $down."
end

# 8 December 2026, second round: all comparisons were run again on the Julia code as changed that day (folders ending in -j17). Only the three whose
# verdicts changed are read from there; the others gave the same verdict for every case. A -j17 folder is read through the folder it was copied from.
const _J17 = Dict(l * "-j17" => (l, file) for (l, file) in (("jl-w2-result-classes-r4", "results-jl-w2-result-classes.json"),
    ("jl-w2-text-formula-utils-r4", "results-jl-w2-text-formula-utils-r2.json"), ("jl-w2-escalc-frame-containers-r3-fix1", "results-jl-w2-escalc-frame-containers.json")))
# the escalc comparison was run once more after a repair of the factor column selection (folder ending in -j17-fix1)
_J17["jl-w2-escalc-frame-containers-r3-fix1-j17-fix1"] = pop!(_J17, "jl-w2-escalc-frame-containers-r3-fix1-j17")
function _j17_note(lane)
    orig, file = _J17[lane]
    function verdicts(l)
        d = JSON.parsefile(joinpath(W5, l, file)); c = d isa AbstractDict ? d["cases"] : d
        ok(v) = haskey(v, "verdict") ? v["verdict"] == "match" : get(v, "pass", get(v, "passed", false)) === true
        Dict{String,Bool}(c isa AbstractDict ? (String(k) => ok(v) for (k, v) in c) : (String(get(v, "id", get(v, "rcase", ""))) => ok(v) for v in c))
    end
    old = verdicts(orig); new = verdicts(lane)
    keys(old) == keys(new) || warn!("$lane: the case ids differ from those of the run before")
    up = count(k -> new[k] && !get(old, k, false), keys(new)); down = count(k -> !new[k] && get(old, k, false), keys(new))
    " Run again on 8 December 2026 (not blind) on the Julia code as changed that day, with the same cases, tolerances and stored R results. Cases of the whole comparison that matched: " *
    "$(count(values(old))) of $(length(old)) before, $(count(values(new))) of $(length(new)) now; from not matching to matching: $up; from matching to not matching: $down."
end

# 8 December 2026, third round: after further changes of the Julia code six comparisons were copied to folders ending in -j18 and run again
# (RERUN-j18.md in each). A -j18 folder is read through the folder it was copied from.
const _J18 = Dict(
    "jl-w2-result-classes-r4-j18" => ("jl-w2-result-classes-r4-j17", "results-jl-w2-result-classes.json"),
    "jl-w2-text-formula-utils-r4-j18" => ("jl-w2-text-formula-utils-r4-j17", "results-jl-w2-text-formula-utils-r2.json"),
    "jl-w2-listrma-coercion-thin-r3-j18" => ("jl-w2-listrma-coercion-thin-r3", "results-jl-w2-listrma-coercion-thin.json"),
    "jl-w2-plot-data-thin-r2-fix1-j18" => ("jl-w2-plot-data-thin-r2-fix1", "results-jl-w2-plot-data-thin.json"),
    "jl-w2-escalc-frame-containers-r3-fix1-j18" => ("jl-w2-escalc-frame-containers-r3-fix1-j17-fix1", "results-jl-w2-escalc-frame-containers.json"),
    "jl-argsweep-r4-j18" => ("jl-argsweep-r4", "results-jl-argsweep.json"))
function _j18_note(lane)
    orig, file = _J18[lane]
    function verdicts(l)
        d = JSON.parsefile(joinpath(W5, l, file)); c = d isa AbstractDict ? d["cases"] : d
        ok(v) = haskey(v, "verdict") ? v["verdict"] == "match" : get(v, "pass", get(v, "passed", false)) === true
        Dict{String,Bool}(c isa AbstractDict ? (String(k) => ok(v) for (k, v) in c) : (String(get(v, "id", get(v, "rcase", ""))) => ok(v) for v in c))
    end
    old = verdicts(orig); new = verdicts(lane)
    keys(old) == keys(new) || warn!("$lane: the case ids differ from those of the run before")
    up = count(k -> new[k] && !get(old, k, false), keys(new)); down = count(k -> !new[k] && get(old, k, false), keys(new))
    " Run once more later on 8 December 2026 (not blind) after further changes of the Julia code, with the same cases, tolerances and stored R results. Cases of the whole comparison that matched: " *
    "$(count(values(old))) of $(length(old)) before, $(count(values(new))) of $(length(new)) now; from not matching to matching: $up; from matching to not matching: $down. " *
    "Where a sentence above names a difference that matches now, it describes an earlier run." *
    (lane == "jl-w2-result-classes-r4-j18" ? " One fault of the comparison script was repaired after the results had been seen: an element that is NULL in R and held as nothing in Julia is no longer counted as a missing name." : "")
end

# 9 December 2026: ten comparisons were copied to folders ending in -j21 (one in -j19; the argument sweep also in an intermediate -j20 that is not read) and run again on the Julia
# code as changed since the -j18 runs. Every one is a post-fix rerun, not blind: the Julia side only, against the stored R results. A -j19 / -j21 folder is read through the
# folder of the run it replaces (second field), so the tables of the earlier rounds apply unchanged. (read-through lane, folder compared with, results file)
const _J21 = Dict(
    "jl-lastnames-r3-fix1-j21" => ("jl-lastnames-r3-fix1", "jl-lastnames-r3-fix1", "results-jl-lastnames.json"),
    "jl-lastnames-r3-fix1-j22" => ("jl-lastnames-r3-fix1", "jl-lastnames-r3-fix1-j21", "results-jl-lastnames.json"),   # counts are given against the j21 run
    "jl-w2-summary-sel-matreg-objects-r3-j21" => ("jl-w2-summary-sel-matreg-objects-r3", "jl-w2-summary-sel-matreg-objects-r3", "results-jl-w2-summary-sel-matreg-objects.json"),
    "jl-predict-confint-allclasses-r2-j21" => ("jl-predict-confint-allclasses-r2", "jl-predict-confint-allclasses-r2", "results-jl-predict-confint-allclasses.json"),
    "jl-fits-j21" => ("jl-fits", "jl-fits", "results-jl-fits.json"),
    "jl-w2-text-formula-utils-r4-j21" => ("jl-w2-text-formula-utils-r4-j18", "jl-w2-text-formula-utils-r4-j18", "results-jl-w2-text-formula-utils-r2.json"),
    "jl-w2-listrma-coercion-thin-r3-j21" => ("jl-w2-listrma-coercion-thin-r3-j18", "jl-w2-listrma-coercion-thin-r3-j18", "results-jl-w2-listrma-coercion-thin.json"),
    "jl-w2-plot-data-thin-r2-fix1-j21" => ("jl-w2-plot-data-thin-r2-fix1-j18", "jl-w2-plot-data-thin-r2-fix1-j18", "results-jl-w2-plot-data-thin.json"),
    "jl-w2-escalc-frame-containers-r3-fix1-j21" => ("jl-w2-escalc-frame-containers-r3-fix1-j18", "jl-w2-escalc-frame-containers-r3-fix1-j18", "results-jl-w2-escalc-frame-containers.json"),
    "jl-bias-infl-prints-r2-fix1-j19" => ("jl-bias-infl-prints-r2-fix1", "jl-bias-infl-prints-r2-fix1", "results-jl-bias-infl-prints.json"),
    "jl-argsweep-r4-j21" => ("jl-argsweep-r4-j18", "jl-argsweep-r4-j18", "results-jl-argsweep.json"))
const _J21_EXTRA = Dict(
    "jl-lastnames-r3-fix1-j21" => " Two cases that matched before differed in this run (format_real/allna and format_real/na-mix: format_real wrote \"NaN\" where R's NA_real_ input prints \"NA\"). This was a fault in how the comparison script read R's NA, not in the port; it is repaired in the next run (folder jl-lastnames-r3-fix1-j22). In this folder's own copy of the script that writes the record, one stale cause pattern (for format_real/nan, which no longer fails) was commented out so that the script runs; nothing else in the script, the R results or the tolerances was changed.",
    "jl-lastnames-r3-fix1-j22" => " Repair after the results were seen: the comparison script turned R's NA_real_ (JSON null) and R's NaN into the same Float64 NaN, so the port could not be told apart from R for format_real. Now null is read as missing and \"NaN\" stays NaN; only the format_real record changed. Cases changed: format_real/na-mix and format_real/allna now match, format_real/nan matched before and after. format_real: 31 of 33 before, 33 of 33 now; whole comparison 1541 of 1558 before, 1543 of 1558 now; no case went from matching to not matching. The R results, the case list and the tolerances are unchanged. The 15 cases that still differ do not come from this decoder (list_datasets 2, deltamethod zero-variance zval 2, print_deltamethod zero-variance 7, rtext_profile MV-cs-tau2 1, se_rma 3).",
    "jl-w2-summary-sel-matreg-objects-r3-j21" => " No verdict changed.",
    "jl-predict-confint-allclasses-r2-j21" => " No verdict changed.",
    "jl-fits-j21" => " No verdict changed. The run script was repaired to read the inputs from its own folder instead of the folder of the earlier run (a path, not a comparison rule).",
    "jl-w2-text-formula-utils-r4-j21" => " One case now matches (formula/glmm_mods/default).",
    "jl-w2-listrma-coercion-thin-r3-j21" => " No verdict changed. The script that writes the record now writes a file named for this run.",
    "jl-w2-plot-data-thin-r2-fix1-j21" => " Three cases now match (llplot with a zero cell: OR-zero-addviF, OR-zero-addyiF, OR-zero-onlyo1). The script that writes the record now writes a file named for this run.",
    "jl-w2-escalc-frame-containers-r3-fix1-j21" => " One case now matches (FmtChar/fmtx-empty/value). The script that writes the record now writes a file named for this run.",
    "jl-bias-infl-prints-r2-fix1-j19" => " A fault of the comparison script was repaired after the results had been seen: R's hettest() forces a bootstrap for test = \"ksn\", \"ksx2\", \"adn\" and \"adx2\", and the four cases passed no seed, so R's own p-value was a Monte Carlo value and Julia could not match it. The four cases now pass seed = 11 on both sides, and R was run again for these four cases only (R 4.6.0, metafor 5.3.4); every other R result and the tolerances are unchanged. Two cases still differ: the sign of \"-0.0000\" in one regtest print, and an R error for a flag that Julia does not raise.")
function _j21_note(lane)
    orig, base, file = _J21[lane]
    function verdicts(l)
        d = JSON.parsefile(joinpath(W5, l, file)); c = d isa AbstractDict ? d["cases"] : d
        ok(v) = haskey(v, "verdict") ? v["verdict"] == "match" : get(v, "pass", get(v, "passed", false)) === true
        Dict{String,Bool}(c isa AbstractDict ? (String(k) => ok(v) for (k, v) in c) : (String(get(v, "id", get(v, "rcase", ""))) => ok(v) for v in c))
    end
    old = verdicts(base); new = verdicts(lane)
    keys(old) == keys(new) || warn!("$lane: the case ids differ from those of the run before")
    up = count(k -> new[k] && !get(old, k, false), keys(new)); down = count(k -> !new[k] && get(old, k, false), keys(new))
    " Post-fix rerun, not blind (9 December 2026, folder $lane): the Julia side was run again on the Julia code as changed since the run before, with the same cases, tolerances and stored R results" *
    (lane == "jl-bias-infl-prints-r2-fix1-j19" ? " apart from the four re-seeded cases named below" : "") * ". Cases of the whole comparison that matched: " *
    "$(count(values(old))) of $(length(old)) before, $(count(values(new))) of $(length(new)) now; from not matching to matching: $up; from matching to not matching: $down. No independent check of this rerun is recorded." *
    get(_J21_EXTRA, lane, "")
end
function _argsweep_j21_sentence(before, now, own::Bool = true)
    now === nothing && return ""
    ok = ("match", "both_stop")
    up = count(k -> now[k] in ok && !(get(before, k, "") in ok), keys(now)); down = count(k -> !(now[k] in ok) && get(before, k, "") in ok, keys(now))
    " Run once more on 9 December 2026 (post-fix rerun, not blind; folders jl-argsweep-r4-j20 and jl-argsweep-r4-j21, $(own ? "the rows of this record are those of the second" : "the rows of the later run described below replace them")) after further changes of the Julia code, with the same calls, tolerances and stored R results. One fault of the comparison script was repaired after the results had been seen: the text of a call such as fmtt(2.5, \"z\", pval = 0.012, call = TRUE) was compared in its deparse form on the Julia side and in its print form on the R side, which are the same call; the Julia side now uses the print form. That row (fmtt, call) still counts as not comparable, because the rule for using the text of a value case is unchanged and the base call of fmtt differs. Two rows moved from rejected by Julia to differs because the Julia code now accepts those arguments (plot of permutest: alpha and QS) and the result then differs from R. Rows that went from not matching to matching since the run of 8 December: $up; the other way: $down."
end

function _argsweep_j23_sentence(before, now, own::Bool = true)
    now === nothing && return ""
    ok = ("match", "both_stop")
    up = count(k -> now[k] in ok && !(get(before, k, "") in ok), keys(now)); down = count(k -> !(now[k] in ok) && get(before, k, "") in ok, keys(now))
    " Run once more on 9 December 2026 (post-fix rerun, not blind; folder jl-argsweep-r4-j23, $(own ? "the rows of this record are those of this run" : "the rows of the later run described below replace them")) after further changes of the Julia code, with the same calls, tolerances and stored R results; the comparison script was not changed. Rows that went from not matching to matching since the run in folder jl-argsweep-r4-j21: $up; the other way: $down."
end

function _argsweep_j26_sentence(before, now, own::Bool = true)
    now === nothing && return ""
    ok = ("match", "both_stop")
    up = count(k -> now[k] in ok && !(get(before, k, "") in ok), keys(now)); down = count(k -> !(now[k] in ok) && get(before, k, "") in ok, keys(now))
    " Run once more on 11 December 2026 (post-fix rerun, not blind; folder jl-argsweep-regtest-r2-j26, $(own ? "the rows of this record are those of this run" : "the rows of the later run described below replace them")) after a fix of the Julia code (the auxiliary fit of regtest keeps the study labels), with the same calls, tolerances and stored R results; the comparison script was not changed. Rows that went from not matching to matching since the run in folder jl-argsweep-r4-j23: $up; the other way: $down."
end

# 10 December 2026: 28 comparisons were copied to folders ending in -j24 (the bias / influence printing comparison and the argument sweep to -j23 the day before) and run again on the Julia
# code as changed since the earlier run (round-23 and round-24 fixes). Every one is a post-fix rerun, not blind: the Julia side only, against the stored R results; no script was repaired.
# A -j23 / -j24 folder is read through the folder of the run it replaces (first field), so every table above applies unchanged. (read-through lane, folder compared with, results file;
# an empty file name: no count is given, because the run has no results file of its own or its file does not give a verdict per case)
const _J24 = Dict(
    "jl-conv-fivenum-j24" => ("jl-conv-fivenum", "jl-conv-fivenum", "results-jl-conv-fivenum.json"),
    "jl-emmprep-r3-fix1-j24" => ("jl-emmprep-r3-fix1", "jl-emmprep-r3-fix1", ""),
    "jl-escalc-j24" => ("jl-escalc", "jl-escalc", "results-jl-escalc.json"),
    "jl-fit-prints-sel-r2-r3-fix1-j24" => ("jl-fit-prints-sel-r2-r3-fix1", "jl-fit-prints-sel-r2-r3-fix1", "results-jl-fit-prints-sel.json"),
    "jl-fits-club-j24" => ("jl-fits-club", "jl-fits-club", ""),
    "jl-fits-j24" => ("jl-fits-j21", "jl-fits-j21", "results-jl-fits.json"),
    "jl-helpers-reshape-j24" => ("jl-helpers-reshape", "jl-helpers-reshape", "results-jl-helpers-reshape.json"),
    "jl-influence-bias-j24" => ("jl-influence-bias", "jl-influence-bias", ""),
    "jl-lastnames-r3-fix1-j24" => ("jl-lastnames-r3-fix1-j22", "jl-lastnames-r3-fix1-j22", "results-jl-lastnames.json"),
    "jl-listrma-fix1-j24" => ("jl-listrma-fix1", "jl-listrma-fix1", "results-jl-listrma.json"),
    "jl-matreg-methods-fix1-j24" => ("jl-matreg-methods-fix1", "jl-matreg-methods-fix1", "results-jl-matreg-methods.json"),
    "jl-matrix-helpers-r2-r3-fix1-j24" => ("jl-matrix-helpers-r2-r3-fix1", "jl-matrix-helpers-r2-r3-fix1", "results-jl-matrix-helpers.json"),
    "jl-mh-methods-j24" => ("jl-mh-methods", "jl-mh-methods", "results-jl-mh-methods.json"),
    "jl-model-utils-fix1-j24" => ("jl-model-utils-fix1", "jl-model-utils-fix1", "results-jl-model-utils.json"),
    "jl-mv-cholesky-r2-j24" => ("jl-mv-cholesky-r2", "jl-mv-cholesky-r2", "results-jl-mv-cholesky.json"),
    "jl-plots-j24" => ("jl-plots", "jl-plots", ""),
    "jl-predict-confint-allclasses-r2-j24" => ("jl-predict-confint-allclasses-r2-j21", "jl-predict-confint-allclasses-r2-j21", "results-jl-predict-confint-allclasses.json"),
    "jl-progbar-j24" => ("jl-progbar", "jl-progbar", "results-jl-progbar.json"),
    "jl-resid-influence-allclasses-r4-j24" => ("jl-resid-influence-allclasses-r4", "jl-resid-influence-allclasses-r4", "results-jl-resid-influence-allclasses.json"),
    "jl-robust-profile-j24" => ("jl-robust-profile", "jl-robust-profile", ""),
    "jl-update-simulate-allclasses-r2-j24" => ("jl-update-simulate-allclasses-r2", "jl-update-simulate-allclasses-r2", ""),
    "jl-w2-escalc-frame-containers-r3-fix1-j24" => ("jl-w2-escalc-frame-containers-r3-fix1-j21", "jl-w2-escalc-frame-containers-r3-fix1-j21", "results-jl-w2-escalc-frame-containers.json"),
    "jl-w2-glmm-permls-gosh-r2-j24" => ("jl-w2-glmm-permls-gosh-r2-j21", "jl-w2-glmm-permls-gosh-r2-j21", "results-jl-w2-glmm-permls-gosh-r2.json"),
    "jl-w2-listrma-coercion-thin-r3-j24" => ("jl-w2-listrma-coercion-thin-r3-j21", "jl-w2-listrma-coercion-thin-r3-j21", "results-jl-w2-listrma-coercion-thin.json"),
    "jl-w2-plot-data-thin-r2-fix1-j24" => ("jl-w2-plot-data-thin-r2-fix1-j21", "jl-w2-plot-data-thin-r2-fix1-j21", "results-jl-w2-plot-data-thin.json"),
    "jl-w2-result-classes-r4-j24" => ("jl-w2-result-classes-r4-j18", "jl-w2-result-classes-r4-j18", "results-jl-w2-result-classes.json"),
    "jl-w2-summary-sel-matreg-objects-r3-j24" => ("jl-w2-summary-sel-matreg-objects-r3-j21", "jl-w2-summary-sel-matreg-objects-r3-j21", "results-jl-w2-summary-sel-matreg-objects.json"),
    "jl-w2-text-formula-utils-r4-j24" => ("jl-w2-text-formula-utils-r4-j21", "jl-w2-text-formula-utils-r4-j21", "results-jl-w2-text-formula-utils-r2.json"),
    "jl-bias-infl-prints-r2-fix1-j23" => ("jl-bias-infl-prints-r2-fix1-j19", "jl-bias-infl-prints-r2-fix1-j19", "results-jl-bias-infl-prints.json"),
    "jl-argsweep-r4-j23" => ("jl-argsweep-r4-j21", "jl-argsweep-r4-j21", "results-jl-argsweep.json"),
    "jl-argsweep-regtest-r2-j26" => ("jl-argsweep-r4-j21", "jl-argsweep-r4-j23", "results-jl-argsweep.json"))   # 11 Dec 2026
# repairs of the comparison script made in an earlier round, still in force for the same record (from the -j21 / -j22 tables above)
const _J24_CARRY = Dict("jl-lastnames-r3-fix1-j24" => "jl-lastnames-r3-fix1-j22", "jl-bias-infl-prints-r2-fix1-j23" => "jl-bias-infl-prints-r2-fix1-j19")
const _J24_EXTRA = Dict(
    "jl-bias-infl-prints-r2-fix1-j23" => " The record of the run before (folder jl-bias-infl-prints-r2-fix1-j19) was written before the four re-seeded rtext_hettest cases were compared and still read 24 of 28 for rtext_hettest; the comparison of that run itself already had them matching (237 of 239 cases), and this record is written from the later results (rtext_hettest 28 of 28).",
    "jl-w2-glmm-permls-gosh-r2-j24" => " This comparison was not on the site before; it replaces the 22-case record of permutest.rma.ls from the lane report.",
    "jl-fit-prints-sel-r2-r3-fix1-j24" => " This record is the rerun of 14 December 2026 at Julia commit 785d036 (folder jl-fitprints-rerun-14dec; stored R results, cases, tolerances and script as before, the script differing only in one line that loads the port from a scratch copy of it). An earlier rerun of 13 December 2026 at commit c37b705 matched 156 of 169: the 10 cases of the confidence intervals of rma.mv fits failed because the comparison read the row names of the interval through hasproperty, and an earlier change had made that call answer false for the interval's row-name fields, so the comparison saw empty row names; the intervals themselves were not what differed. Commit 785d036 restores the answer, and the same 10 cases match again (16 of 16). Against that 13 December run 10 cases went from not matching to matching and none the other way; the 3 cases that still fail are the same 3 as in the 13 December run (same difference text) and as in the earlier runs of December (for one rma.glmm case, rtext/G0-summary, the first differing word of the printed text moved from word 23 in the run of 6 December 2026 to word 22 in the runs of 13 and 14 December 2026; the cause is not established).")
function _j24_note(lane)
    prev, base, file = _J24[lane]
    function verdicts(l)
        d = JSON.parsefile(joinpath(W5, l, file)); c = d isa AbstractDict ? d["cases"] : d
        ok(v) = haskey(v, "verdict") ? v["verdict"] == "match" : get(v, "pass", get(v, "passed", false)) === true
        Dict{String,Bool}(c isa AbstractDict ? (String(k) => ok(v) for (k, v) in c) : (String(get(v, "id", get(v, "rcase", ""))) => ok(v) for v in c))
    end
    counts = ""
    if !isempty(file)
        old = verdicts(base); new = verdicts(lane)
        keys(old) == keys(new) || warn!("$lane: the case ids differ from those of the run before")
        up = count(k -> new[k] && !get(old, k, false), keys(new)); down = count(k -> !new[k] && get(old, k, false), keys(new))
        counts = " Cases of the whole comparison that matched: $(count(values(old))) of $(length(old)) before, $(count(values(new))) of $(length(new)) now; from not matching to matching: $up; from matching to not matching: $down."
    end
    " Post-fix rerun, not blind (10 December 2026, folder $lane): the Julia side was run again on the Julia code as changed since the run before (folder $base), with the same cases, tolerances and stored R results." *
    counts * " No independent check of this rerun is recorded." *
    (haskey(_J24_CARRY, lane) ? " Repair of the comparison script made in an earlier run and still in force:" * get(_J21_EXTRA, _J24_CARRY[lane], "") : "") * get(_J24_EXTRA, lane, "")
end

function _argsweep_12dec_sentence(before, now, own::Bool = true)
    now === nothing && return ""
    ok = ("match", "both_stop")
    up = count(k -> now[k] in ok && !(get(before, k, "") in ok), keys(now)); down = count(k -> !(now[k] in ok) && get(before, k, "") in ok, keys(now))
    " Run once more on 12 December 2026 (post-fix rerun, not blind; folder jl-predict-print-r2-12dec, $(own ? "the rows of this record are those of this run" : "the rows of the later run described below replace them for fmtt and plot.rma.uni.selmodel")) after fixes of the Julia code (the printed columns of predict for tau2.levels and for a one-column X of a location-scale model, the digits argument of the printing of matreg objects and of regplot), with the same calls, tolerances and stored R results; the comparison script was not changed. Rows that went from not matching to matching since the run in folder jl-argsweep-regtest-r2-j26: $up; the other way: $down. Two more runs of the same sweep on the same Julia source (folders jl-regplot-digits-r2-12dec and jl-matreg-selconfint-r2-12dec/argsweep) gave the same verdict in every row except for the bootstrap rows of plot.rma.uni.selmodel, which are random."
end
function _argsweep_13dec_sentence(before, now)
    now === nothing && return ""
    ok = ("match", "both_stop")
    up = count(k -> now[k] in ok && !(get(before, k, "") in ok), keys(now)); down = count(k -> !(now[k] in ok) && get(before, k, "") in ok, keys(now))
    " Run once more on 12 December 2026 (post-fix rerun, not blind; folder jl-selmodel-fmtt-r3-13dec, the rows of this record are those of this run; only the 22 cases of fmtt and plot.rma.uni.selmodel were run again, from a clean export of the source at commit c728c1d) after two fixes of the Julia code (the bootstrap band of plot_selmodel now draws from the random number stream that R uses, which the runner seeds with 1234 for every case; the printed form of a fmtt result is now R's print of a noquote vector), with the same calls, tolerances and stored R results; the comparison script was not changed. Rows that went from not matching to matching since the run in folder jl-predict-print-r2-12dec: $up; the other way: $down."
end

# 12 December 2026: four post-fix reruns (the Julia side only, against the stored R results; not blind) replace the j24 / j26 runs of the same comparisons. A lane of this table is read
# through the lane it replaces (first field), so every table above applies unchanged. (read-through lane, results file of the run before, results file of this run, folder of this run, ids suffix to drop)
const _J26 = Dict(
    "jl-plot-class-errors-r2-12dec" => ("jl-w2-plot-data-thin-r2-fix1-j24", "jl-w2-plot-data-thin-r2-fix1-j24/results-jl-w2-plot-data-thin.json", "jl-plot-class-errors-r2-12dec/results-jl-w2-plot-data-thin.json", "jl-plot-class-errors-r2-12dec", "_12dec",
        " After the fixes of the class checks and error texts of plot_profile, plot_infl, radial, labbe and addpoly the Julia code raises the same errors as R for results of the wrong class. Six error cases flipped to a match (addpoly_predict/err-notpredict, labbe/err-mv, labbe/err-yivi, plot_infl/err-notinfl, plot_profile/err-notprofile, radial/err-mv); the other 20 cases that differ are the same as before, with the same difference text. The case plot_rma/na-mods still differs: R stops and Julia returns a result."),
    "jl-predict-print-r2-12dec" => ("jl-argsweep-regtest-r2-j26", "jl-argsweep-regtest-r2-j26/results-jl-argsweep.json", "jl-predict-print-r2-12dec/results-jl-argsweep.json", "jl-predict-print-r2-12dec", "", ""),
    "jl-selmodel-fmtt-r3-13dec" => ("jl-argsweep-regtest-r2-j26", "jl-argsweep-regtest-r2-j26/results-jl-argsweep.json", "jl-selmodel-fmtt-r3-13dec/results-jl-argsweep.json", "jl-selmodel-fmtt-r3-13dec", "", ""),
    "jl-summary-sel-matreg-objects-12dec" => ("jl-w2-summary-sel-matreg-objects-r3-j24", "jl-w2-summary-sel-matreg-objects-r3-j24/results-jl-w2-summary-sel-matreg-objects.json", "jl-matreg-selconfint-r2-12dec/objects/results-jl-w2-summary-sel-matreg-objects.json", "jl-rmacall-namemap-14dec", "",
        " This is the rerun at Julia commit c37b705 with one added entry in the runner's table of R function names (see the note on the 14 December rerun in this record). These objects are compared component by component, not as printed text, so printing changes could not change a verdict here."),
    "jl-text-formula-utils-r4-12dec" => ("jl-w2-text-formula-utils-r4-j24", "jl-w2-text-formula-utils-r4-j24/results-jl-w2-text-formula-utils-r2.json", "jl-matreg-selconfint-r2-12dec/reporter/results-jl-w2-text-formula-utils-r2.json", "jl-matreg-selconfint-r2-12dec/reporter", "",
        " One case now matches (reporter/plo/methods), after the fix of the measure label of the PLO measure."))
_J26["jl-simulate-allclasses-r2-12dec"] = ("jl-update-simulate-allclasses-r2-j24", "", "", "jl-simulate-allclasses-r2-12dec", "_r2_12dec",
    " Run for 12 December 2026 as a new record of the simulate comparison, at the user's decision, so that the tolerance is written as rtol tokens in the record text (before, 'kind B allows 1e-6' was prose only); the tolerance applied is exactly the one the earlier comparison applied (compare.py and TOLERANCE.md unchanged: kind A rtol 1e-10 plus atol 1e-12, kind B rtol 1e-6 plus atol 1e-8). The cases, the stored R results, the specification and the comparison script are byte-identical copies of the j24 comparison (sha256 checked); 119 of 122 simulate cases matched before and 119 of 122 now, the same 3 rma.mv cases on dat.konstantopoulos2011 fail. Post-fix rerun, not blind; no script fault was repaired. This record replaces the simulate record of the update / simulate comparison; the other records of that comparison are unchanged.")
_J26["jl-format-real-13dec"] = ("jl-lastnames-r3-fix1-j24", "jl-lastnames-r3-fix1-j24/results-jl-lastnames.json", "jl-tolerance-records-r2-13dec/run/results-jl-lastnames.json", "jl-tolerance-records-r2-13dec", "_13dec",
    " Run again as a new record of the format_real comparison so that the tolerance is written as a token in the record text (before, no tolerance was stated for this name); the tolerance applied is the one the comparison script always applied (run-jl-lastnames.jl: the formatted strings are compared with ==, exact, rtol 0 and atol 0). The earlier record described the rule of the printed-text comparator for this name, which the script never applied to it. Source of this run: port commit c37b705.")
_J26["jl-rtext-hettest-13dec"] = ("jl-bias-infl-prints-r2-fix1-j23", "jl-bias-infl-prints-r2-fix1-j23/results-jl-bias-infl-prints.json", "jl-tolerance-records-r2-13dec/run/results-jl-bias-infl-prints.json", "jl-tolerance-records-r2-13dec", "_13dec",
    " Run again as a new record of the rtext_hettest comparison so that the tolerance is written as a token in the record text (before, no tolerance was stated for this name); the tolerance applied is the one the comparison script always applied (run-jl-bias-infl-prints.jl: printed text equal after removing trailing blanks and surrounding empty lines, exact, rtol 0 and atol 0). Source of this run: port commit c37b705.")
# 13 December 2026: Julia post-fix reruns on commit b0a18f4 (clean export of src; the Julia side only, against the stored R results; not blind). Each lane is read through the lane of the same comparison it replaces,
# the ids of its records end in _13dec (stripped by _J26_SUFFIX), the record of the replaced lane with the same id is dropped in _load_fresh (below), and the source text of the record is kept.
const _POSTFIX13_LANES = Set(["jl-matreg-postfix-13dec", "jl-emm-core-postfix-13dec", "jl-regtestresult-postfix-13dec", "jl-fits-postfix-13dec", "jl-trimfill-postfix-13dec", "jl-summary-sel-matreg-objects-12dec"])   # the last one: rerun of 14 Dec 2026 (folder jl-rmacall-namemap-14dec), its own text replaces the round 13 note
_J26["jl-matreg-postfix-13dec"] = ("jl-robust-profile-j24", "jl-robust-profile-j24/results-jl-matreg.json", "jl-matreg-deep-postfix-13dec/run/matreg/results-jl-matreg.json", "jl-matreg-deep-postfix-13dec/run/matreg", "_13dec",
    " Run for the matreg functions on the Julia code of commit c37b705, after nearPD and the matreg code were changed. The pass flag of every case is the same as in the run before (the one failing case, matreg/cor-nearpd, still fails); its relative gap fell from 4.5e-9 to 6.6e-10. That gap depends on the platform: on Linux x86_64 (Julia 1.12.6) the same case gives 1.0e-8, and R's own movement under the jitter test (about 7.3e-9) is then smaller than the gap, so a statement that the gap is within R's numerical noise holds for the Mac (arm64) on which these records were made, not for other platforms (planning/w5/jl-matreg-deep-13dec/PLATFORM-NOTE.md).")
_J26["jl-emm-core-postfix-13dec"] = ("jl-emmprep-r3-fix1-j24", "jl-emmprep-r3-fix1-j24/results.json", "jl-emm-deep-postfix-13dec/run/core/results.json", "jl-emm-deep-postfix-13dec/run/core", "_13dec",
    " Run for the core and extra emmprep and emmeans cases on the Julia code of commit c37b705. The pass flag of every case is the same as in the run before; the one failing case (grid-glmm) comes from the rma.glmm UM.FS fit itself.")
_J26["jl-regtestresult-postfix-13dec"] = ("jl-w2-result-classes-r4-j24", "jl-w2-result-classes-r4-j24/results-jl-w2-result-classes.json", "jl-regtestresult-deep-postfix-13dec/run/result-classes/results-jl-w2-result-classes.json", "jl-regtestresult-deep-postfix-13dec/run/result-classes", "_13dec",
    " Run for the result types at Julia commit c37b705; only the RegtestResult record is replaced (the other 22 result types keep their record of the j24 run, and no case of any type went from matching to not matching). The regtest result holds R's 13 elements. The earlier run of this record, at commit b0a18f4, gave 38 of 82; the change follows commit d94c610, because slab is now an integer and x.control is the user's list, so leftover control leaves are no longer exposed.")
_J26["jl-fits-postfix-13dec"] = ("jl-fits-j24", "jl-fits-j24/results-jl-fits.json", "jl-numderiv-postfix-13dec/run/fits/results-jl-fits.json", "jl-numderiv-postfix-13dec/run/fits", "_13dec",
    " Run for the fits comparison on the Julia code of commit c37b705; only the two records whose text changes (permutest and rma.mv) are replaced. One case went from not matching to matching (V_na/predict of the rma.mv fits) and none the other way; the numDeriv change moved no gap of any case.")
_J26["jl-trimfill-postfix-13dec"] = ("jl-w2-result-classes-r4-j24", "jl-w2-result-classes-r4-j24/results-jl-w2-result-classes.json", "jl-regtestresult-deep-postfix-13dec/run/result-classes/results-jl-w2-result-classes.json", "jl-trimfill-deep-postfix-13dec", "_13dec",
    " Run for the result types at Julia commit c37b705, with the eight-name rule of 12 December 2026 applied (owner decision of 14 December 2026); only the TrimfillRma record is replaced. With the rule 50 of 50 cases match; without the rule 13 of 50 match (the 13 R errors), the same count as in the run before, because the 37 R results differ in the name-set check on the 8 R-internal elements that the port does not carry (the earlier text named 19 missing and 3 extra names).")
# lane notes that replace the round 13 lane note of the comparison (the old one is out of date for the rerun)
const _POSTFIX13_LANE_NOTE = Dict{String,String}()
_POSTFIX13_LANE_NOTE["jl-summary-sel-matreg-objects-12dec"] = " Rerun of 14 December 2026 at Julia commit c37b705 (stored R results, cases, tolerances and script as before, with one change). The runner's table of R function names, which was frozen with the first comparison, gained one entry after it: selmodel_rma_uni -> selmodel.rma.uni, approved by the owner on 14 December 2026. Since commit c37b705 the Julia code stores the call of a selection-model fit under the function name selmodel_rma_uni, and R writes selmodel.rma.uni; without the entry the 29 selection-model call cases of RmaCall failed on that name alone. With the entry they match, and no other case changed its pass flag or its difference text against the rerun of 13 December 2026 (same commit, no entry). The entry was added after the failing cases had been seen, so this record is not blind to it. Of the 880 cases, $(count(values(_passmap("jl-matreg-selconfint-r2-12dec/objects", "results-jl-w2-summary-sel-matreg-objects.json")))) matched in the rerun of 14 December 2026 (the counts above that name an earlier run are those of that run). The paragraph above dated 7 December describes the rerun of that day; its statements on an uncommitted working copy do not apply to the rerun of 14 December, which was run on commit c37b705." * _R13_LANE_NOTE["jl-w2-summary-sel-matreg-objects-r3"]
_J26_SUFFIX(lane) = haskey(_J26, lane) ? _J26[lane][5] : ""
function _j26_note(lane)
    lane == "jl-simulate-allclasses-r2-12dec" && return _J26[lane][6]
    prev, oldf, newf, folder, _, extra = _J26[lane]
    function verdicts(f)
        d = JSON.parsefile(joinpath(W5, f)); c = d isa AbstractDict ? get(d, "cases", d) : d
        ok(v) = haskey(v, "verdict") ? v["verdict"] == "match" : get(v, "pass", get(v, "passed", false)) === true
        Dict{String,Bool}(c isa AbstractDict ? (String(k) => ok(v) for (k, v) in c) : (String(get(v, "id", get(v, "rcase", ""))) => ok(v) for v in c))
    end
    old = verdicts(oldf); new = verdicts(newf)
    keys(old) == keys(new) || warn!("$lane: the case ids differ from those of the run before")
    up = count(k -> new[k] && !get(old, k, false), keys(new)); down = count(k -> !new[k] && get(old, k, false), keys(new))
    " Post-fix rerun, not blind ($(lane in _POSTFIX13_LANES || lane in ("jl-format-real-13dec", "jl-rtext-hettest-13dec") ? "14" : "12") December 2026, folder $folder): the Julia side was run again on the Julia code as changed since the run before (folder $(first(split(oldf, '/')))), with the same cases, tolerances and stored R results. " *
    "Cases of the whole comparison that matched: $(count(values(old))) of $(length(old)) before, $(count(values(new))) of $(length(new)) now; from not matching to matching: $up; from matching to not matching: $down. No independent check of this rerun is recorded." * extra
end

# 14 Dec 2026: the records of these five lanes were rerun at Julia commit c37b705 (folders of docs-wire-jl-14dec); their own text still names the earlier run. Wording only, no figure changes.
const _C37_LANES = Set(["jl-matreg-postfix-13dec", "jl-emm-core-postfix-13dec", "jl-fits-postfix-13dec", "jl-format-real-13dec", "jl-rtext-hettest-13dec"])
function _c37(s::AbstractString)
    for (a, b) in (r"\(post-fix rerun of 1[23] December 2026, not blind; (?:port|Julia) commit (?:b0a18f4|c728c1d)(?:, clean export|, run from a clean export); same inputs" => s"(rerun of 14 December 2026 at Julia commit c37b705, not blind; same inputs",
                   r"post-fix rerun of 1[23] December 2026" => "rerun of 14 December 2026", r"POST-FIX RERUN OF 1[23] DECEMBER 2026" => "RERUN OF 14 DECEMBER 2026",
                   r"Post-fix rerun, not blind \(13 December 2026" => "Rerun, not blind (14 December 2026", "fresh record of 12 Dec 2026, post-fix rerun" => "fresh record of 14 Dec 2026, rerun",
                   r", run from a clean export \(git archive of src(?: and data)? of that commit; (folder [^;)]+)(?:;[^)]*)?\)" => s", \1",
                   " run from a clean export, git archive of src;" => ";", r" run from a clean export \((folder [^)]+)\)" => s" (\1)",
                   r",? run from a clean export" => "", ", clean export" => "", r"\bcommit (?:b0a18f4|c728c1d)\w*" => "commit c37b705")
        s = replace(s, a => b)
    end
    s
end
# the file of a record: its own folder first, the unchanged copy in evidence_fresh/ if that folder is missing (logged)
function _fresh_path(rel)
    p = joinpath(W5, rel)
    isfile(p) && return p
    c = joinpath(ROOT, "evidence_fresh", basename(rel))
    isfile(c) && (push!(FRESH_LOG, "record file $(rel) not found under $(W5); the copy in evidence_fresh/ was used"); return c)
    warn!("fresh record file not found: $(p)")
    nothing
end
# 12 December 2026 (user decision in chat): a covering record MAY supersede a "Not covered" note of an earlier record, but ONLY for the part of the note that the new
# record's cases cover exactly. The old record file is not edited: its note is removed or reworded here, in the text that the generator reads, and the new record is cited
# in the record's note. A record whose cases did not all match (matched < cases), or that is missing, supersedes nothing. A failing case in any other record is untouched, so the
# weakest-label rule still holds its names. The old text is quoted in the note, so nothing is lost.
const NC_COVER = "jl-notcovered-r3-j25"
const NC_NOTE_NEW = Dict(
    "j25_regtest_nonuni" => " Comparison of 11 December 2026 (regtest on objects R has no method for), run on the Julia side three times against one R result file (the first two runs stopped on faults of the comparison script, not of the Julia code; the R results were regenerated once for a fault in the script, 12 of 77 cases changed). The case list and tolerance were written before the first run (SPEC.md of that comparison); no independent check is recorded. All 14 cases are R errors (R has no method for these fits), so what is compared is R's own error text. Left out as not designable: regtest on rma.mh and rma.peto fits (R stops with an internal error).",
    "j25_predict_extras" => " Comparison of 11 December 2026 (predict arguments), same runs and repairs as the record j25_regtest_nonuni. Left out as not designable: anova of more than two models (R binds the third model to btt).",
    "j25_rma_uni_args" => " Comparison of 11 December 2026 (rma.uni arguments), same runs and repairs as the record j25_regtest_nonuni. The weights cases were first built in R with a lazily evaluated method (all 15 ran as ML) and the R results were regenerated. The control cases set tau2.init, threshold, stepadj, maxiter, tau2.max and tau2.min; no optimizer choice was run. x86-64 was not run. The Julia side reads factor columns as its own factor type, not the helpers' HFactor type.",
    "j25_robust_club_more" => " Comparison of 11 December 2026 (robust with clubSandwich = TRUE), run in R 4.5 with clubSandwich 0.6.1, same runs and repairs as the record j25_regtest_nonuni.")
# (record id of the OLD record, regex of the exact note, replacement or "" , covering records, what they cover)
const NC_SUPERSEDE = [
    ("regtest_fresh", r"\s*Not covered: regtest on rma\.mv or rma\.ls \([^)]*\)\.", "", ["j25_regtest_nonuni"],
     "regtest on rma.mv (3 fits) and rma.ls (2 fits), and on robust(rma.uni) and robust(rma.mv), with predictors sei and ni"),
    ("rma_uni_methods_fresh", r"Not covered: pi\.type, newslab, predict with vcov = TRUE, anova of more than two models, transf functions other than exp\.", "Not covered: anova of more than two models. The other items of the earlier note (pi.type, newslab, vcov = TRUE, transf functions) are now covered by the record j25_predict_extras, 28 of 28 matched.", ["j25_predict_extras"],
     "pi.type (default, simple, t, Riley, and an unknown value), newslab, predict with vcov = TRUE, and transf functions ilogit, iarcsin, ztor, ilogit.int and exp; anova of more than two models stays not covered"),
    ("robust_fits_fresh", r"\s*Not covered here: clubSandwich = TRUE \(it has its own record\)\.", "", ["j25_robust_club_more"],
     "robust() with clubSandwich = TRUE on 6 rma.uni fits and 3 rma.mv fits"),
    ("rma_uni_fits_fresh", r"Not covered: weights= other than GENQ, control= options, vi given as matrix, data frames with factor columns other than strings, x86-64\.", "Not covered: x86-64. The other items of the earlier note (weights, vi as a matrix, factor columns, and control settings tau2.init, threshold, stepadj, maxiter, tau2.max, tau2.min; no optimizer choice was run) are now covered by the record j25_rma_uni_args, 35 of 35 matched.", ["j25_rma_uni_args"],
     "custom weights with FE, DL, HE, REML and ML, weighted = FALSE, control lists (tau2.init, threshold, stepadj, maxiter, tau2.max, tau2.min), vi as a matrix, and factor columns (default levels, releveled, ordered, a factor slab); x86-64 stays not covered")]
# 19 December 2026: the one item the 12 December step left ("anova of more than two models") is covered by the record anova_more_models_fresh (30 live-R cases).
# Same rule as above: the old record file is not edited, the note is removed here only if every case of the covering record matched, and the old text is quoted in the note.
# (record id of the OLD record, regex of the exact note left by the step above, covering record, what it covers)
const NC_SUPERSEDE_19DEC = [
    ("rma_uni_methods_fresh", r"\s*Not covered: anova of more than two models\. The other items of the earlier note \(pi\.type, newslab, vcov = TRUE, transf functions\) are now covered by the record j25_predict_extras, 28 of 28 matched\.",
     "anova_more_models_fresh", "anova with three to nine models given by position (R matches them to btt, X, att, Z, rhs, adjust, digits), for rma.uni, location-scale and rma.mv fits, with R's results, warnings, error texts and printed output")]
# 20 December 2026 (lane jl-p100-profile2): the note "Not covered: plot output, parallel, the profile of rma.mv beyond one run each." of profile_fits_fresh is covered by the
# record profile_plot_parallel_mv_fresh (59 live-R cases with identical inputs). Same rule as above: the old record file is not edited, the note is removed here only if every
# case of the covering record matched, and the old text is quoted in the note.
# (record id of the OLD record, regex of the exact note, covering record, what it covers)
const NC_SUPERSEDE_20DEC = [
    ("profile_fits_fresh", r"\s*Not covered: plot output, parallel, the profile of rma\.mv beyond one run each\.",
     "profile_plot_parallel_mv_fresh", "profile(..., plot = TRUE) with its graphics calls on rma.uni, rma.mv, rma.ls and selmodel fits; the arguments parallel and ncpus (snow and multicore, R's switches and R's errors); and 29 profiles of 15 rma.mv fits by sigma2, tau2 or rho one at a time and all at once")]
function _supersede_notcovered_20dec!(out::Vector{Ev})
    byid = Dict(e.id => i for (i, e) in enumerate(out))
    for (rec, rx, by, what) in NC_SUPERSEDE_20DEC
        (haskey(byid, rec) && haskey(byid, by)) || continue      # the old or the covering record is not in this build
        i = byid[rec]; e = out[i]
        mm = match(rx, e.gaps)
        mm === nothing && (push!(FRESH_LOG, "note of $(rec) NOT superseded on 20 Dec: the note was not found in its gap text"); continue)
        st = _nc_matched(out[byid[by]])
        (st === nothing || st[1] != st[2] || st[2] != st[3]) && (push!(FRESH_LOG, "note of $(rec) NOT superseded on 20 Dec: covering record $(by) has unmatched cases"); continue)
        newgaps = strip(replace(e.gaps, rx => ""))
        (isempty(newgaps) || occursin(r"^none found in the cases run \(no case fails\)\.?$", newgaps)) && (newgaps = "none")
        txt = " Note superseded on 20 December 2026: this record used to say \"$(strip(mm.match))\" The comparison of 20 December 2026, $(by) ($(st[1]) of $(st[2]) matched), covers $(what). The note is therefore removed."
        out[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, newgaps, e.source, strip(e.note * txt))
        push!(FRESH_LOG, "note of $(rec) superseded on 20 Dec by $(by): plot output, parallel, the profile of rma.mv beyond one run each")
    end
end
# 20 December 2026 (lane jl-p100-profile2): the 8 unmatched rows of profile.rma.ls in argsweep_profile_fresh, classified there as R numerical noise, came from unequal
# inputs (the port read R's doubles with 15 significant digits). The record profile_ls_identical_inputs_fresh reruns their 5 cases with R's own doubles on both sides,
# against the unchanged R results, cases, runner, comparison script and tolerances. When that record is fully matched and the gap text of argsweep_profile_fresh is exactly
# those 8 rows, the 8 rows are taken from the rerun: the count becomes 41 of 41 and the gap text "none"; the old count and gap text are quoted in the note. The old record
# file is not edited. Nothing is set aside.
const NC_SUPERSEDE_20DEC_ROWS = [("argsweep_profile_fresh", "profile_ls_identical_inputs_fresh",
    ["profile.rma.ls/fitted", "profile.rma.ls/alpha", "profile.rma.ls/steps", "profile.rma.ls/lltol", "profile.rma.ls/progbar", "profile.rma.ls/parallel", "profile.rma.ls/ncpus", "profile.rma.ls/plot"])]
function _supersede_rows_20dec!(out::Vector{Ev})
    byid = Dict(e.id => i for (i, e) in enumerate(out))
    for (rec, by, rows) in NC_SUPERSEDE_20DEC_ROWS
        (haskey(byid, rec) && haskey(byid, by)) || continue      # the old or the covering record is not in this build
        i = byid[rec]; e = out[i]
        st = _nc_matched(out[byid[by]])
        (st === nothing || st[1] != st[2] || st[2] != st[3] || strip(out[byid[by]].gaps) != "none") && (push!(FRESH_LOG, "rows of $(rec) NOT superseded on 20 Dec: covering record $(by) has unmatched cases"); continue)
        m = match(r"^(\d+) of (\d+) judged arguments match R", strip(e.julia)); g = match(r"^(\d+) cases? do(?:es)? not match\.", strip(e.gaps))
        ids = unique([x.captures[1] for x in eachmatch(r"(?:^|; )\s*(profile\.rma\.ls/[^\s:;]+):", split(e.gaps, "Case id and first recorded difference:"; limit = 2)[end])])
        ok = m !== nothing && g !== nothing && parse(Int, g[1]) == length(rows) && parse(Int, m[2]) - parse(Int, m[1]) == length(rows) && sort(ids) == sort(rows)
        ok || (push!(FRESH_LOG, "rows of $(rec) NOT superseded on 20 Dec: its counts or gap text are not exactly the $(length(rows)) rows of profile.rma.ls"); continue)
        n = m[2]
        julia = "$(n) of $(n) judged arguments match R when the $(length(rows)) rows of profile.rma.ls are taken from the rerun with identical inputs ($(by), $(st[1]) of $(st[2]) cases matched). The sweep itself: " * e.julia
        txt = " Rows superseded on 20 December 2026: this record used to say \"$(strip(e.gaps))\" Those $(length(rows)) rows ($(join(rows, ", "))) were not R numerical noise: the port read R's inputs with 15 significant digits while R used its own doubles. The rerun with identical inputs, $(by) ($(st[1]) of $(st[2]) matched), matches all of them, so they count as matched and nothing is set aside."
        out[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, julia, "none", e.source, strip(e.note * txt))
        push!(FRESH_LOG, "rows of $(rec) superseded on 20 Dec by $(by): $(join(rows, ", "))")
    end
end
function _supersede_notcovered_19dec!(out::Vector{Ev})
    byid = Dict(e.id => i for (i, e) in enumerate(out))
    for (rec, rx, by, what) in NC_SUPERSEDE_19DEC
        (haskey(byid, rec) && haskey(byid, by)) || continue      # the old or the covering record is not in this build
        i = byid[rec]; e = out[i]
        mm = match(rx, e.gaps)
        mm === nothing && (push!(FRESH_LOG, "note of $(rec) NOT superseded on 19 Dec: the note left by the 12 December step was not found in its gap text"); continue)
        st = _nc_matched(out[byid[by]])
        (st === nothing || st[1] != st[2] || st[2] != st[3]) && (push!(FRESH_LOG, "note of $(rec) NOT superseded on 19 Dec: covering record $(by) has unmatched cases"); continue)
        newgaps = strip(replace(e.gaps, rx => ""))
        (isempty(newgaps) || occursin(r"^none found in the cases run \(no case fails\)\.?$", newgaps)) && (newgaps = "none")
        txt = " Note superseded on 19 December 2026: the rest of the note read \"Not covered: anova of more than two models.\" The comparison of 19 December 2026, $(by) ($(st[1]) of $(st[2]) matched), covers $(what). The note is therefore removed; the other items stay covered by the record j25_predict_extras."
        out[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, newgaps, e.source, strip(e.note * txt))
        push!(FRESH_LOG, "note of $(rec) superseded on 19 Dec by $(by): anova of more than two models")
        j = get(byid, "j25_predict_extras", 0)       # its note says the item was left out as not designable; say what happened since
        j == 0 || (o = out[j]; out[j] = Ev(o.id, o.title, o.names, o.loose, o.rcases, o.julia, o.gaps, o.source, strip(o.note * " On 19 December 2026 anova of more than two models was compared after all (record $(by))."))) 
    end
end
# 19 December 2026: the print record states its comparison in words ("printed text compared line by line (exact, trailing blanks ignored)") and not as a tolerance token, so with every
# case matched its label read "Matches R, tolerance not recorded". The comparison script of that record (run-jl-mh-methods.jl) tests the printed lines for equality after removing trailing
# blanks and trailing empty lines, and R's error text for equality after white space is normalised: that is a tolerance of zero. The record file is not edited: the phrase is completed
# here, in the text the generator reads, with the token the label rule reads ("exact, rtol 0 and atol 0"), and the earlier phrase is quoted in the note. Nothing else of the record changes.
# (record id, the exact phrase of the record, the phrase with the token)
const TOL_TOKEN_19DEC = [
    ("print_fresh", "printed text compared line by line (exact, trailing blanks ignored)",
     "printed text compared line by line (exact, rtol 0 and atol 0: every line must equal R's line; trailing blanks and trailing empty lines are ignored)")]
function _tolerance_token_19dec!(out::Vector{Ev})
    for (rec, old, new) in TOL_TOKEN_19DEC
        i = findfirst(e -> e.id == rec, out); i === nothing && continue
        e = out[i]
        occursin(old, e.rcases) || (push!(FRESH_LOG, "tolerance token of $(rec) NOT written on 19 Dec: the phrase was not found in its R cases text"); continue)
        txt = " Tolerance wording of 19 December 2026: the record said \"$(old)\". Its comparison script tests the printed lines, and R's error text, for equality, so the tolerance is written here as exact, with relative and absolute tolerance zero. No case and no figure changed."
        out[i] = Ev(e.id, e.title, e.names, e.loose, replace(e.rcases, old => new), e.julia, e.gaps, e.source, strip(e.note * txt))
        push!(FRESH_LOG, "tolerance of $(rec) written as a token on 19 Dec (exact, rtol 0 and atol 0)")
    end
end
function _nc_matched(e::Ev)
    m = match(r"^(\d+) of (\d+) matched", strip(e.julia)); c = match(r"^(\d+)", strip(e.rcases))
    (m === nothing || c === nothing) && return nothing
    (parse(Int, m[1]), parse(Int, m[2]), parse(Int, c[1]))
end
function _supersede_notcovered!(out::Vector{Ev})
    byid = Dict(e.id => i for (i, e) in enumerate(out))
    haskey(byid, "j25_regtest_nonuni") || return      # the covering comparison is not in this build
    for (i, e) in enumerate(out)
        haskey(NC_NOTE_NEW, e.id) && (out[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, strip(e.note * NC_NOTE_NEW[e.id])))
    end
    for (rec, rx, repl, by, what) in NC_SUPERSEDE
        haskey(byid, rec) || (warn!("note superseding: record $(rec) not found"); continue)
        i = byid[rec]; e = out[i]
        mm = match(rx, e.gaps)
        mm === nothing && (warn!("note superseding: the note to supersede was not found in the gap text of $(rec)"); continue)
        ok = true
        for b in by
            j = get(byid, b, 0); st = j == 0 ? nothing : _nc_matched(out[j])
            (st === nothing || st[1] != st[2] || st[2] != st[3]) && (ok = false; push!(FRESH_LOG, "note of $(rec) NOT superseded: covering record $(b) is missing or has unmatched cases"))
        end
        ok || continue
        counts = join(["$(b) ($(out[byid[b]].julia[1:findfirst(" matched", out[byid[b]].julia)[end]]))" for b in by], "; ")
        newgaps = strip(replace(e.gaps, rx => repl))
        occursin(r"^none found in the cases run \(no case fails\)\.?$", newgaps) && (newgaps = "none")
        isempty(newgaps) && (newgaps = "none")
        quoted = strip(mm.match)
        txt = " Note superseded on 12 December 2026: this record used to say \"$(quoted)\" The covering comparison of 11 December 2026, $(counts), covers $(what)." *
              (isempty(repl) ? " The note is therefore removed." : " The note is therefore shortened to the part that is still not covered.")
        out[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, newgaps, e.source, strip(e.note * txt))
        push!(FRESH_LOG, "note of $(rec) superseded by $(join(by, ", ")): $(quoted)")
    end
end
function _load_fresh()
    out = Ev[]
    function add!(e::Ev, lanef, srcfile)
        lane26 = haskey(_J26, lanef) ? _J26[lanef][1] : lanef     # a 12 December folder is read through the folder of the run it replaces
        isempty(_J26_SUFFIX(lanef)) || (e = Ev(replace(e.id, Regex(_J26_SUFFIX(lanef) * "\$") => ""), e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, e.note))
        lane24 = haskey(_J24, lane26) ? _J24[lane26][1] : lane26     # a -j23 / -j24 folder is read through the folder of the run it replaces
        lane21 = haskey(_J21, lane24) ? _J21[lane24][1] : lane24     # a -j19 / -j21 folder is read through the folder of the run it replaces
        lanej = haskey(_J18, lane21) ? _J18[lane21][1] : lane21
        lanep = haskey(_J17, lanej) ? _J17[lanej][1] : lanej
        lane0 = haskey(_FIX1, lanep) ? _FIX1[lanep][1] : lanep
        lane1 = get(_R13_PREV, lane0, lane0)      # round 13 first, then round 12
        lane = get(_R12_PREV, lane1, lane1)       # round 12: a rerun is read through the lane it supersedes (tables of the earlier rounds are keyed by that lane)
        e = Ev(_r12id(lane0, e.id), e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, e.note)
        lane0 in keys(_R13_PREV) && !startswith(lane0, "jl-argsweep") &&
            (e = Ev(e.id, e.title, e.names, e.loose, _r13w(lane0, e.rcases), _r13w(lane0, e.julia), _r13w(lane0, e.gaps), lanef in ("jl-format-real-13dec", "jl-rtext-hettest-13dec") || lanef in _POSTFIX13_LANES ? e.source : _R13_SOURCE, _r13w(lane0, e.note)))
        id = _r10id(lane, e.id)
        if any(o -> o.id == id, out)
            id = get(FRESH_RENAME, (_L0(lane), e.id), "")
            isempty(id) && (warn!("two fresh records use the id '$(e.id)' (second one in lane $(lane)); add it to FRESH_RENAME"); return)
            push!(FRESH_LOG, "record id $(e.id) of lane $(lane) renamed to $(id) (another lane uses the same id)")
        end
        FRESH_LANE[id] = lanef; FRESH_SOURCE_FILE[id] = srcfile
        l0 = _L0(lane)
        w(x) = _fw(_r12w(lane1, _r10w(lane, _r9w(lane, _r2w(l0, _r7w(l0, x))))))
        note = l0 == "jl-matrix-helpers-r2" && !(lane in keys(_R9_BASE)) ? e.note * _R2_MH_NOTE : e.note
        if lane0 in keys(_R13_PREV)    # round 13: post-fix rerun (the argument sweep writes its own note)
            startswith(lane0, "jl-argsweep") || (note = note * (lanef in _POSTFIX13_LANES && lanef != "jl-summary-sel-matreg-objects-12dec" ? "" : _R13_NOTE) * _r13_history(lane0) * get(_POSTFIX13_LANE_NOTE, lanef, _R13_LANE_NOTE[lane0]) *
                (e.id == "RmaCall_fresh" ? " Only the stored content of the call is compared." : get(_R10_REC_NOTE, (lane, e.id), "")))
        elseif lane0 in keys(_R12_PREV)    # round 12: post-fix rerun that replaces the record of an earlier run
            note = note * _R12_NOTE * get(_R12_LANE_NOTE, lane0, "") * get(_R12_REC_NOTE, (lane0, e.id),
                   get(_R10_REC_NOTE, (lane, e.id), get(_R11_REC_NOTE, (l0, e.id), get(_R9_REC_NOTE, (l0, e.id), ""))))
        elseif lane in _R11_RERUN3         # round 11: third run of an earlier comparison
            note = note * _R11_NOTE3 * get(_R11_LANE_NOTE, lane, "") * get(_R9_REC_NOTE, (l0, e.id), "") * get(_R11_REC_NOTE, (l0, e.id), "")
        elseif lane in _R11_LANES
            note = note * _R11_NOTE * get(_R11_LANE_NOTE2, lane, "")
        elseif lane in keys(_R9_BASE)      # post-fix rerun: the source-state note and the first-comparison counts replace the 5 Dec "ran against" note
            note = note * _R9_NOTE * get(_R9_LANE_NOTE, lane, "") * get(_R9_REC_NOTE, (l0, e.id), "")
        elseif lane in _R10_LANES
            note = note * _R10_NOTE * get(_R10_LANE_NOTE, lane, "") * get(_R10_REC_NOTE, (lane, e.id), "")
        elseif l0 in _R7_LANES
            note = note * _R7_NOTE * get(_R7_LANE_NOTE, l0, "") * get(_R7_REC_NOTE, (l0, e.id), "")
        end
        if haskey(_FIX1, lanep)
            note = replace(note, ", cases where R's own to.wide stops with an internal error and Julia returns a table, and faults of the comparison script that were not repaired" =>
                                 " and cases where R's own to.wide stops with an internal error and Julia returns a table") * _fix1_note(lanep)
        end
        haskey(_J17, lanej) && (note *= _j17_note(lanej))
        haskey(_J18, lane21) && !startswith(lane21, "jl-argsweep") && (note *= _j18_note(lane21))
        haskey(_J21, lanef) && !startswith(lanef, "jl-argsweep") && (note *= _j21_note(lanef))
        haskey(_J24, lanef) && !startswith(lanef, "jl-argsweep") && (note *= _j24_note(lanef))
        haskey(_J26, lanef) && !startswith(lane0, "jl-argsweep") && (note *= (haskey(_J24, lane26) ? _j24_note(lane26) : "") * _j26_note(lanef))
        nm = vcat([get(FRESH_NAME_MAP, (l0, n), [n]) for n in e.names]...)
        nm == e.names || push!(FRESH_LOG, "record $(id) of lane $(lane): names $(e.names) listed as $(nm) (the first is not an export)")
        # 14 Dec 2026: a record whose file was rerun at commit c37b705 (a file of docs-wire-jl-14dec) but whose own text still carries the older provenance wording gets one factual sentence; wording only, no figure changes
        src = w(e.source)
        if lanef in _C37_LANES
            src = _c37(src); note = _c37(note)
        end
        (occursin("rerun of 8 December 2026", src) || occursin("another team was changing that tree", note)) && (occursin("docs-wire-jl-14dec", realpath(srcfile)) || occursin("jl-fitprints-rerun-14dec", realpath(srcfile))) &&
            (src *= ". The figures of this record come from a rerun of the Julia side at Julia commit " * (occursin("jl-fitprints-rerun-14dec", realpath(srcfile)) ? "785d036" : "c37b705") * " on " * (occursin("jl-fitprints-rerun-14dec", realpath(srcfile)) || occursin("docs-wire-jl-14dec-b", realpath(srcfile)) ? "14" : "13") * " December 2026")   # the fit-printing lane was rerun once more at 785d036 (folder jl-fitprints-rerun-14dec)
        # 16 Dec 2026 (L2): a record file of the L2 rerun (a lane folder of planning/w5/julia-l2-build-16dec) keeps the text of its lane, figures from the rerun; one factual sentence and the basis of the measurement are added
        if (occursin("julia-l2-build-16dec", realpath(srcfile)) || occursin("julia-merge-c-16dec", realpath(srcfile))) && !occursin("/records/", realpath(srcfile))
            src *= ". The figures of this record come from a rerun of the Julia side on 16 December 2026 at Julia commit $(L2_COMMIT) on macOS arm64 (folder $(occursin("julia-merge-c-16dec", realpath(srcfile)) ? "julia-merge-c-16dec/rerun" : "julia-l2-build-16dec"))"
            note *= L2_BASIS
        end
        # 20 Dec 2026 (merge p100): a record read from its copy under records/p100 states its rerun in its source field; where a wording rule of its lane replaced that field, the sentence is added
        if occursin(joinpath("records", "p100"), srcfile)
            occursin("20 December 2026", src) || (src *= P100_SRC)
            occursin("BASIS OF TH", note) && occursin("20 December", note) || occursin("METAFOR_SEL_VECLIB", note) || (note *= P100_BASIS)
            # the site check rejects branch names and a commit sha not marked "local commit"; the record copies are pinned, so the text is changed here
            _p100w(x) = replace(x, " (jl-merge-g2-20dec)" => "", "at Julia commit 5fedd0e" => "on local commit 5fedd0e")
            src = _p100w(src); note = _p100w(note)
            e = Ev(e.id, e.title, e.names, e.loose, e.rcases, _p100w(e.julia), _p100w(e.gaps), e.source, e.note)
        end
        # 19 Dec 2026 (merge E): a record file of the five lanes rerun on the merged tree (planning/w5/julia-merge-e-19dec/lanes) keeps the text of its lane, figures from the rerun; one factual sentence and the basis of the measurement are added
        if id == "argsweep_rma_glmm_fresh" && isfile(joinpath(@__DIR__, "records", "evidence-20dec", "argsweep-glmm", "evidence-jl-argsweep-fresh-r4-12dec.jl"))
            src *= ". The figures of this record come from a rerun of the Julia side on 20 December 2026 at Julia commit bc7f90fe on macOS arm64 with the default paths and 1 BLAS thread (record copy in docs-port/records/evidence-20dec/argsweep-glmm)"
            note *= " BASIS OF THE 20 DECEMBER RERUN: the figures of this record were measured on macOS arm64, where the glmer() fits of rma_glmm use lme4's own order of arithmetic by default; the comparison with R was not run on other systems."
        elseif occursin("julia-merge-e-19dec/lanes", realpath(srcfile))
            src *= ". The figures of this record come from a rerun of the Julia side on 19 December 2026 at Julia commit $(E_COMMIT) on macOS arm64 with the default paths (folder julia-merge-e-19dec/lanes)"
            note *= E_BASIS
        end
        push!(out, Ev(id, w(e.title), nm, copy(e.loose), w(e.rcases * get(_R7_TOL_ADD, (l0, e.id), "")), lanef in _C37_LANES ? _c37(w(e.julia)) : w(e.julia), w(e.gaps), src, lanef in _C37_LANES ? w(note) : w(note)))
    end
    for (rel, lane) in FRESH_SOURCES
        (lane in FRESH_SKIP || haskey(_J21, lane) && _J21[lane][1] in FRESH_SKIP) && (push!(FRESH_LOG, "lane $(lane) left out (METAFOR_FRESH_SKIP)"); continue)
        p = _fresh_path(rel); p === nothing && continue
        m = Module(:FreshRecords)
        Base.include(m, p)
        evs = [Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, e.note) for e in Base.invokelatest(getproperty, m, :EVIDENCE_FRESH)]
        srcof = Dict{String,String}()     # 20 Dec 2026 (merge p100): record id => the tracked copy it was read from (records/p100)
        if haskey(P100_COPIES, lane)
            rel, only = P100_COPIES[lane]; pc = joinpath(@__DIR__, "records", "p100", rel)
            isfile(pc) || error("record copy $(rel) of lane $(lane) (records/p100) not found")
            mp = Module(:FreshRecordsP100); Base.include(mp, pc)
            cp = [Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, e.note) for e in Base.invokelatest(getproperty, mp, :EVIDENCE_FRESH)]
            if only === nothing
                sort([e.id for e in cp]) == sort([e.id for e in evs]) || error("record copy $(rel): its ids are not those of the lane's file $(p)")
                evs = cp
            else
                (sort([e.id for e in cp]) == sort(only) && all(i -> any(e -> e.id == i, evs), only)) || error("record copy $(rel): exactly the records $(only) of the lane expected")
                evs = [(k = findfirst(c -> c.id == e.id, cp); k === nothing ? e : cp[k]) for e in evs]
            end
            for e in cp; srcof[e.id] = pc; end
            push!(FRESH_LOG, "lane $(lane): $(only === nothing ? "every record" : join(only, ", ")) read from the record copy records/p100/$(rel) (rerun of 20 Dec 2026)")
        end
        if lane == "jl-p100-ruled-20dec"
            (length(evs) == 1 && evs[1].id == "selmodel_identical_inputs_fresh" && occursin(B1_OLD, evs[1].note)) || error("record of ruling B1: one record selmodel_identical_inputs_fresh with the recorded sentence expected")
            e = evs[1]; evs = [Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, replace(e.note, B1_OLD => B1_NEW))]
        end
        if lane in ("jl-argsweep-r4", "jl-argsweep-r4-j18", "jl-argsweep-r4-j21", "jl-argsweep-r4-j23", "jl-argsweep-regtest-r2-j26", "jl-predict-print-r2-12dec", "jl-selmodel-fmtt-r3-13dec")     # round 11 (r2), round 12 (r3), round 13 (r4): one record per Julia name, made from the comparison's own tables of rows and causes
            mrg = lane == "jl-selmodel-fmtt-r3-13dec" ? "$lane/merged" : lane     # the later 12 Dec run (folder jl-selmodel-fmtt-r3-13dec) holds the rows of the whole sweep in merged/ (12 Dec rows, the 27 rows of fmtt and plot.rma.uni.selmodel replaced by this run)
            rf = _fresh_path("$mrg/rows-jl-argsweep.tsv"); cf = _fresh_path("$mrg/classification.tsv")
            (rf === nothing || cf === nothing) && continue
            evs = argsweep_records(evs, rf, cf; nowlane = lane)
            lane == "jl-predict-print-r2-12dec" && (evs = [e for e in evs if !(e.id in _ARGSWEEP_13DEC_IDS)])     # replaced by the later run of 12 Dec 2026 (folder jl-selmodel-fmtt-r3-13dec)
            lane == "jl-selmodel-fmtt-r3-13dec" && (evs = [e for e in evs if e.id in _ARGSWEEP_13DEC_IDS])
        end
        if lane == "jl-predict-print-r2-12dec"     # 20 Dec 2026 (merge G2): the one record argsweep_rma_glmm_fresh is taken from the rerun of 20 Dec (tracked copies, pinned in check.jl); no other record is read from that run
            gd = joinpath(@__DIR__, "records", "evidence-20dec", "argsweep-glmm")
            g = joinpath(gd, "evidence-jl-argsweep-fresh-r4-12dec.jl")
            if !isfile(g)
                warn!("record copy of argsweep_rma_glmm_fresh (records/evidence-20dec/argsweep-glmm) not found; the lane's own record is used")
            else
                mg = Module(:FreshRecordsG); Base.include(mg, g)
                raw = [Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, e.note) for e in Base.invokelatest(getproperty, mg, :EVIDENCE_FRESH)]
                new = [e for e in argsweep_records(raw, joinpath(gd, "rows-jl-argsweep.tsv"), joinpath(gd, "classification.tsv"); nowlane = lane) if e.id == "argsweep_rma_glmm_fresh"]
                (length(new) == 1 && count(e -> e.id == "argsweep_rma_glmm_fresh", evs) == 1) || error("record copy of argsweep_rma_glmm_fresh: one record with that id expected")
                evs = [e.id == "argsweep_rma_glmm_fresh" ? new[1] : e for e in evs]
            end
        end
        if lane == "jl-mh-methods-j24"     # 19 Dec 2026 (merge E): print_fresh is read from its new record copy (same record, same counts, with the tolerance of the comparison script written as a token); the lane's own record of that id is dropped
            pe = joinpath(@__DIR__, "records", "evidence-19dec", "print-token", "evidence-print-token-19dec-fresh.jl")     # a tracked file of the repository (pinned in check.jl)
            if !isfile(pe)
                warn!("record copy of print_fresh (records/evidence-19dec/print-token) not found; the lane's own record is used")
            else
                me = Module(:FreshRecordsE); Base.include(me, pe)
                cp = Dict(e.id => e for e in Base.invokelatest(getproperty, me, :EVIDENCE_FRESH))
                (collect(keys(cp)) == ["print_fresh"] && any(e -> e.id == "print_fresh", evs)) || error("record copy of print_fresh: one record with that id expected")
                evs = [haskey(cp, e.id) ? (c = cp[e.id]; Ev(c.id, c.title, c.names, c.loose, c.rcases, c.julia, c.gaps, c.source, c.note)) : e for e in evs]
            end
        end
        lane == "jl-text-formula-utils-r4-12dec" && (evs = [e for e in evs if !(e.id in ("emmprep_fresh_r4", "emmprep_args_fresh_r4"))])     # 16 Dec 2026 (L5): replaced by jl-mhfix-emm-16dec
        lane == "jl-influence-bias-j24" && (evs = Ev[])     # 16 Dec 2026 (L3): replaced by jl-l3-infl-16dec
        lane == "jl-resid-influence-allclasses-r4-j24" && (evs = Ev[])     # 16 Dec 2026 (L3): replaced by jl-l3-resid-16dec
        lane == "jl-j25fixes-r4-j26" && (evs = Ev[])     # 16 Dec 2026 (L3): replaced by jl-l3-j25-16dec
        lane == "jl-summary-sel-matreg-objects-12dec" && (evs = Ev[])     # 16 Dec 2026 (L3): replaced by jl-l3-objects-16dec
        lane == "jl-l3-objects-16dec" && (evs = Ev[])     # 16 Dec 2026 (L2): replaced by jl-l2-objects-16dec
        lane == "jl-fits-postfix-13dec" && (evs = [e for e in evs if e.id != "rma_mv_fits_fresh_13dec"])     # 16 Dec 2026 (L3): replaced by jl-l3-fits-16dec
        lane == "jl-update-simulate-allclasses-r2-j24" && (evs = [e for e in evs if !(e.id in ("simulate_fresh", "formula_fresh", "model_matrix_fresh"))])     # 16 Dec 2026 (L1): formula and model_matrix are replaced by jl-l1-update-simulate-16dec
        lane == "jl-fit-prints-sel-r2-r3-fix1-j24" && (evs = [e for e in evs if e.id != "rtext_profile_fresh"])     # 16 Dec 2026 (L1): replaced by jl-l1-fit-prints-16dec
        lane == "jl-lastnames-r3-fix1-j24" && (evs = [e for e in evs if !(e.id in ("list_datasets_fresh", "print_deltamethod_fresh", "rtext_profile_fresh"))])     # 16 Dec 2026 (L1): replaced by jl-l1-lastnames-16dec
        lane == "jl-bias-infl-prints-r2-fix1-j23" && (evs = [e for e in evs if !(e.id in ("rtext_regtest_fresh", "rtext_regtest_fresh_r2"))])     # 16 Dec 2026 (L1): replaced by jl-l1-bias-infl-prints-16dec
        lane == "jl-lastnames-r3-fix1-j24" && (evs = [e for e in evs if e.id != "format_real_fresh"])     # 12 Dec 2026: replaced by jl-format-real-13dec
        lane == "jl-bias-infl-prints-r2-fix1-j23" && (evs = [e for e in evs if e.id != "rtext_hettest_fresh_r2"])     # 12 Dec 2026: replaced by jl-rtext-hettest-13dec
        lane == "jl-robust-profile-j24" && (evs = [e for e in evs if !(e.id in ("matreg_fresh", "matreg_predict_fresh", "bldiag_fresh", "blsplit_fresh"))])     # 13 Dec 2026: replaced by jl-matreg-postfix-13dec
        lane == "jl-emmprep-r3-fix1-j24" && (evs = Ev[])     # 13 Dec 2026: every record of this lane is replaced by jl-emm-core-postfix-13dec
        lane == "jl-w2-result-classes-r4-j24" && (evs = [e for e in evs if !(e.id in ("RegtestResult_fresh_r4",))])     # 13 Dec 2026: replaced by jl-regtestresult-postfix-13dec
        lane == "jl-fits-j24" && (evs = [e for e in evs if !(e.id in ("permutest_fresh", "rma_mv_fits_fresh"))])     # 13 Dec 2026: replaced by jl-fits-postfix-13dec
        lane == "jl-w2-result-classes-r4-j24" && (evs = [e for e in evs if !(e.id in ("TrimfillRma_fresh_r4",))])     # 13 Dec 2026: replaced by jl-trimfill-postfix-13dec
        for e in evs; add!(e, lane, get(srcof, e.id, p)); end
    end
    c = "jl-fits-club" in FRESH_SKIP ? nothing : club_record("jl-fits-club-j24")
    c === nothing || add!(c, "jl-fits-club-j24", joinpath(W5, "jl-fits-club-j24", "run-club.log"))
    _supersede_notcovered!(out)
    _supersede_notcovered_19dec!(out)
    _supersede_notcovered_20dec!(out)
    _supersede_rows_20dec!(out)
    _tolerance_token_19dec!(out)
    out
end

function wire_fresh!()
    fresh = _load_fresh()
    append!(FRESH_ALL, fresh)
    # rule 2: a name that two fresh records cover stays in one (the keeper); the others are remembered in SECOND_OF
    firstown = Dict{String,String}()
    for e in fresh, n in vcat(e.names, e.loose); haskey(firstown, n) || (firstown[n] = e.id); end
    owner(n) = get(FRESH_OWNER, n, firstown[n])
    seconds = Dict{String,Vector{Ev}}()
    for (i, e) in enumerate(fresh)
        gone = unique([n for n in vcat(e.names, e.loose) if owner(n) != e.id])
        isempty(gone) && continue
        for n in gone
            push!(get!(seconds, owner(n), Ev[]), e)
            push!(get!(SECOND_OF, n, Ev[]), e)
            push!(FRESH_LOG, "name $n: kept in $(owner(n)); the record $(e.id) no longer lists it")
        end
        fresh[i] = Ev(e.id, e.title, filter(n -> !(n in gone), e.names), filter(n -> !(n in gone), e.loose), e.rcases, e.julia, e.gaps, e.source, e.note)
    end
    for (i, e) in enumerate(fresh)
        for s in unique(get(seconds, e.id, Ev[]))
            extra = (e.id in ("AnovaLRT_fresh", "RmaList_fresh", "AnovaWald_fresh", "Confint_fresh", "FitStats_fresh", "PredictRma_fresh", "SummaryGlmm_fresh", "rtext_fresh") ? " A fresh record of another comparison that lists this result type as a member of its group, without figures of its own for it (December 2026), " : " A second fresh record of the same function from another comparison (December 2026), ") * "$(s.title): R cases $(s.rcases) Result: $(s.julia)" * (isempty(strip(s.gaps)) || strip(s.gaps) == "none" ? "" : " Unmatched: $(s.gaps)")
            fresh[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, strip(e.note * extra))
            e = fresh[i]
        end
    end
    dropped = [e for e in fresh if isempty(e.names) && isempty(e.loose)]
    for e in dropped; push!(FRESH_LOG, "fresh record $(e.id) has no name left to show (every name is kept in another record); its figures are in the note of the keeper and in the weakest-label rule"); end
    fresh = [e for e in fresh if !isempty(e.names) || !isempty(e.loose)]
    covered = Dict{String,String}()     # name => fresh id
    for e in fresh, n in vcat(e.names, e.loose); covered[n] = e.id; end
    placed = Set{String}()
    union!(FRESH_IDS, [e.id for e in fresh])
    result = Ev[]
    for old in EVIDENCE_OLD
        hit = unique([covered[n] for n in vcat(old.names, old.loose) if haskey(covered, n)])
        if isempty(hit)
            push!(result, old); continue
        end
        keepn = [n for n in old.names if !haskey(covered, n)]; keepl = [n for n in old.loose if !haskey(covered, n)]
        OLD_TITLE_FRESH[old.title] = hit
        if isempty(keepn) && isempty(keepl)
            FRESH_ALIAS[old.id] = hit[1]
            push!(FRESH_LOG, "old record $(old.id) dropped: every name is covered by $(join(hit, ", "))")
        else
            push!(result, Ev(old.id in FRESH_IDS ? old.id * "_old" : old.id, old.title * RESIDUAL_SUFFIX, keepn, keepl, old.rcases, old.julia, old.gaps, old.source, old.note))
            FRESH_ALIAS[old.id] = hit[1]
            push!(FRESH_LOG, "old record $(old.id) kept for $(length(keepn) + length(keepl)) name(s) no fresh record covers: $(join(vcat(keepn, keepl), ", "))")
        end
        for id in hit
            id in placed && continue
            push!(result, fresh[findfirst(e -> e.id == id, fresh)]); push!(placed, id)
        end
    end
    for e in fresh
        e.id in placed || (push!(result, e); push!(placed, e.id); push!(FRESH_LOG, "fresh record $(e.id) matched no old record; added at the end"))
    end
    for (nms, txt) in NAME_NOTES      # round 11: notes of the two optimum checks (no count, no label)
        hit = false
        for (i, e) in enumerate(result)
            any(n -> n in e.names || n in e.loose, nms) || continue
            result[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, strip(e.note * txt)); hit = true
            push!(FRESH_LOG, "optimum-check note added to record $(e.id) (names $(join([n for n in nms if n in e.names || n in e.loose], ", ")))")
        end
        hit || warn!("optimum-check note: no record displays any of $(join(nms, ", "))")
    end
    empty!(EVIDENCE); append!(EVIDENCE, result)
    nothing
end
wire_fresh!()
is_fresh(ev::Ev) = ev.id in FRESH_IDS
# the record that stands behind an id used in a typed sentence: the current record, else the fresh one that replaced it, else the old one
function evrec(id::AbstractString)
    i = findfirst(e -> e.id == id, EVIDENCE)
    i !== nothing && return EVIDENCE[i]
    haskey(FRESH_ALIAS, id) && (j = findfirst(e -> e.id == FRESH_ALIAS[id], EVIDENCE); j !== nothing && return EVIDENCE[j])
    j = findfirst(e -> e.id == id, FRESH_ALL)      # a fresh record whose names are all kept elsewhere
    j !== nothing && return FRESH_ALL[j]
    EVIDENCE_OLD[findfirst(e -> e.id == id, EVIDENCE_OLD)]
end
