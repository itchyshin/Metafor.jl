# SPDX-License-Identifier: GPL-2.0-only
# NEW fresh evidence record of merge E (19 Dec 2026): print_fresh of the methods comparison (lane jl-mh-methods-j24). Written by make_print_record_e.py; do not edit by hand.
# The record is the lane's record with the tolerance sentence of the comparison script added and one added note sentence. Counts are asserted equal to the lane's results file.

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
    Ev("print_fresh", "print and summary texts of rma.uni, rma.mh, rma.peto and rma.mv objects (and of predict, confint, anova, ranef, blup and fitstats results)",
       ["SummaryRma", "SummaryRmaX"], ["rtext"],
       "198 (fresh R 5.3-4: print and summary of 53 fits with digits and showfit variants, plus the printed predict, confint, anova, ranef, blup and fitstats results; 195 are printed texts, line by line; 3 are R errors); printed text compared line by line (exact, trailing blanks ignored). Tolerance as the comparison script applies it: exact, rtol 0 and atol 0 after the text normalisation stated here (trailing blanks of each line removed, trailing empty lines dropped); the 3 error texts are compared as equal strings after collapsing white space.",
       "198 of 198 matched (fresh run): 195 of 195 printed texts identical to R's lines. 3 R errors: the port raised an error in 3 of 3 and gave R's exact message in 3.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-mh-methods/results-jl-mh-methods.json",
       note="Width 80 on both sides. Texts of rma.ls, selmodel, permutest, forest and the other print methods of other groups are not covered. print(x, digits) is compared through rtext in the port. Run on arm64 only. Record copy of 19 December 2026: the record of the methods comparison with the tolerance of its comparison script written out (the script compares the printed lines as equal strings; no number is compared in this record); the counts are checked against the results file of that comparison (198 of 198), nothing was run again for this copy."),
]
