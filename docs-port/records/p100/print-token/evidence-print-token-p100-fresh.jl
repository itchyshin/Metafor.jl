# SPDX-License-Identifier: GPL-2.0-only
# NEW record copy (20 Dec 2026, lane jl-p100-a): rtext_fresh with the tolerance of its comparison script written as a token. Written by a script; do not edit by hand.
# Counts asserted against results-jl-fit-prints-sel.json of the rerun (44 of 44). Nothing was run again for this copy.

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
    Ev("rtext_fresh", "rtext: printed rma.uni, rma.mh, rma.peto and rma.glmm fits",
       ["rtext"], String[],
       "44 (fresh R 5.3-4 calls: print() and print(summary()) of rma.uni fits (REML, DL, ML, PM, HE, SJ, EB, HS, HSk, PMM, EE, FE; knha; t; moderators; k = 1; k = 2; tau^2 = 0; identical estimates; a zero sampling variance; a missing yi), digits 2, 3 and 6, showfit, signif.stars and signif.legend off, rma.mh (OR, RR, RD), rma.peto, rma.glmm UM.FS with and without a moderator, and print.rma.uni on a number; 1 of them is an R error); text exact after collapsing white space; error texts exact after the same normalisation. Tolerance as the comparison script applies it: exact, rtol 0 and atol 0 after the text normalisation stated here.",
       "44 of 44 matched (rerun of 20 December 2026 at Julia commit 5fedd0e, not blind; same inputs both sides). 43 of 43 successful R results matched. 1 of 1 R errors raised in Julia with R's text.",
       "none",
       "rerun of 20 December 2026, not blind: Julia side only, on macOS arm64 with the default paths, on local commit 5fedd0e (jl-merge-g2-20dec); the stored R results, runner and comparison script of the comparison are unchanged (only the path of the Julia source differs): results-jl-fit-prints-sel.json",
       note="POST-FIX RERUN, NOT BLIND (6 Dec 2026): the port side only was rerun on the changed source against the R results frozen on 5 Dec 2026, with unchanged cases, tolerances and compare. First comparison (5 Dec 2026): 159 of 169 matched. One case is one R call (R 4.6.0, metafor 5.3.4, arm64). Inputs from the oracle at 17 significant digits: dat.bcg (escalc RR; subsets k = 1, 2, 6, a missing yi, a missing moderator), a homogeneous set (tau^2 = 0), identical estimates, a set with a zero sampling variance, dat.konstantopoulos2011 and dat.hackshaw1998. Julia must stop where R stops, with R's text. R warnings are not compared. Case ids (SPEC.md) and tolerances (TOLERANCE.md, with a time-stamped copy) were written before either side ran; the comparison was run once and frozen (first-compare/); failing numeric or text cases got the R-noise test (R against R with one input moved by 1e-12; rnoise.tsv, rnoise-glmm-R.log). BASIS OF THIS RECORD: every figure was measured on macOS arm64, where rma.ls fits, continuous selection models, rma.mv and the glmer() fits of rma_glmm follow R's order of arithmetic by default (METAFOR_LS_VECLIB, METAFOR_SEL_VECLIB, METAFOR_MV_VECLIB and METAFOR_GLMM_VECLIB not set). On other systems, or where vecLib or R's own libRlapack is not found, the earlier arithmetic is used and the comparison with R behind this record was not run there. Setting the variable to 0 opts out."),
]
