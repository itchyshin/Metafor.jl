# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for emmprep() and emmeans() of the Julia port (post-fix rerun, not blind), in the format of docs-port/evidence.jl (struct Ev).
# WRITTEN BY make_record.py; do not edit by hand, rerun the script. Every number is read from results.json of this lane and of jl-emmprep-r2.

struct Ev
    id::String
    title::String
    names::Vector{String}
    loose::Vector{String}
    rcases::String
    julia::String
    gaps::String
    source::String
    note::String
end
Ev(id, title, names, loose, rcases, julia, gaps, source; note="") = Ev(id, title, names, loose, rcases, julia, gaps, source, note)

const EVIDENCE_FRESH = Ev[
    Ev("emmprep_fresh", "emmprep and emmeans (reference grid and estimated marginal means): the core cases",
       ["emmprep", "emmeans", "EmmGrid", "EmmSummary"], String[],
       "27 (R calls, metafor 5.3-4 with emmeans 2.0.3: emmprep() with verbose, df, sigma, tran, data on rma.uni fits (REML, FE, knha, subset, NA, measures RR, OR, PLO) and rma.glmm fits, then emmeans() with ~1 and ~alloc, type = \"response\", level; the returned object; errors; 4 of them are R errors); numbers: kind A (the FE fit, covariate label columns, df, the grid) |port - R| <= 1e-12 + 1e-10 |R|; kind B (REML / ML fits: estimate, SE, bounds, bhat, V, sigma) |port - R| <= 1e-8 + 1e-6 |R|; text (column names, factor labels, transformation name, verbose text) equal after stripping trailing blanks; error cases: both stop",
       "26 of 27 matched (post-fix rerun, not blind; same inputs both sides). 22 of 23 successful R results matched (largest relative gap among the matching cases 4.7e-8). 4 of 4 R errors raised in Julia. The previous run matched 22 of 27.",
       "1 case does not match, from the rma.glmm fit itself (rma.glmm UM.FS; not emmprep() or emmeans()): coefficients, their covariance, sigma and the emmeans columns made from them, relative gap up to 0.00094. Case id: core/grid-glmm.",
       "post-fix rerun 7 Dec 2026: planning/w5/jl-emmprep-r3/results.json",
       note="Post-fix rerun, not blind (7 December 2026): the Julia code was changed with the differences of the previous run in view, and only the Julia side was run again, against the same stored R results, cases, field list, tolerances and scripts (R 4.6.0, metafor 5.3-4, emmeans 2.0.3). It has not been independently verified. This comparison reads the object that emmprep() returns as well as the emmeans() tables. All cases of both groups together: the previous run matched 28 of 36, this rerun 35 of 36; object items 651 of 654, emmeans items 232 of 236, verbose text 9 of 9. The one case that differs (grid-glmm) differs because of the rma.glmm fit itself, not because of emmprep() or emmeans(). Keywords of emmeans() that R ignores are ignored with a warning; R arguments that Julia does not implement (such as weights other than \"equal\", adjust, df) stop with a not-implemented error. Limits of these cases: several core summaries give the same output as the plain case, so they add no separate evidence; at and cov.reduce of emmprep() are tested only in the extra cases; the back-transformations probit, sqrt, ahw and abt have no counted case. Not translated and not compared: pairs(), contrast(), joint_tests(), test(), regrid(), emtrends(), bias adjustment, the annotations of a summary, formulas with poly(). The order of the variables in the grid can differ from R for unusual formulas (such as one that lists an interaction before its main effect); no case has one."),
    Ev("emmprep_extra_fresh", "emmprep and emmeans: grid options beyond the core cases",
       ["emmprep", "emmeans", "EmmGrid", "EmmSummary"], String[],
       "9 (R calls, metafor 5.3-4 with emmeans 2.0.3: specifications with `|`, at and cov.reduce given to emmprep(), an rma.mv fit, type = \"response\" with finite df and level 0.9, the levels and linfct of the grid; 0 of them are R errors); numbers: kind A (the FE fit, covariate label columns, df, the grid) |port - R| <= 1e-12 + 1e-10 |R|; kind B (REML / ML fits: estimate, SE, bounds, bhat, V, sigma) |port - R| <= 1e-8 + 1e-6 |R|; text (column names, factor labels, transformation name, verbose text) equal after stripping trailing blanks; error cases: both stop",
       "9 of 9 matched (post-fix rerun, not blind; same inputs both sides). 9 of 9 successful R results matched (largest relative gap among the matching cases 9.9e-13). 0 of 0 R errors raised in Julia. The previous run matched 6 of 9.",
       "none",
       "post-fix rerun 7 Dec 2026: planning/w5/jl-emmprep-r3/results.json",
       note="Post-fix rerun, not blind (7 December 2026): the Julia code was changed with the differences of the previous run in view, and only the Julia side was run again, against the same stored R results, cases, field list, tolerances and scripts (R 4.6.0, metafor 5.3-4, emmeans 2.0.3). It has not been independently verified. This comparison reads the object that emmprep() returns as well as the emmeans() tables. All cases of both groups together: the previous run matched 28 of 36, this rerun 35 of 36; object items 651 of 654, emmeans items 232 of 236, verbose text 9 of 9. The one case that differs (grid-glmm) differs because of the rma.glmm fit itself, not because of emmprep() or emmeans(). Keywords of emmeans() that R ignores are ignored with a warning; R arguments that Julia does not implement (such as weights other than \"equal\", adjust, df) stop with a not-implemented error. Limits of these cases: several core summaries give the same output as the plain case, so they add no separate evidence; at and cov.reduce of emmprep() are tested only in the extra cases; the back-transformations probit, sqrt, ahw and abt have no counted case. Not translated and not compared: pairs(), contrast(), joint_tests(), test(), regrid(), emtrends(), bias adjustment, the annotations of a summary, formulas with poly(). The order of the variables in the grid can differ from R for unusual formulas (such as one that lists an interaction before its main effect); no case has one."),
]
