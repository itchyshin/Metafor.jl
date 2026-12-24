# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence record: anova with more than two models given by position. In the format of docs-port/evidence.jl (struct Ev). WRITTEN BY gen-evidence.py; do not edit by hand.
# Numbers from results-anova-more-models.json against oracle-anova-more-models.json (docs-port/records/port-records-19dec/anova-more-models). Tolerances in SPEC.md there.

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
Ev(id, title, names, loose, rcases, julia, gaps, source) = Ev(id, title, names, loose, rcases, julia, gaps, source, "")

const EVIDENCE_FRESH = Ev[
    Ev("anova_more_models_fresh", "anova with more than two models (R matches them to btt, X, att, Z, rhs, adjust, digits)",
       ["anova"], String[],
       "30 (live R version 4.6.0, metafor 5.3-4 calls on the BCG log risk ratios; R matches further models given by position to the arguments btt, X, att, Z, rhs, adjust, digits of anova: three rma.uni models fitted by ML in all six orders (6); three models fitted by REML, by REML with refit = TRUE, as FE and DL models, with mixed methods, and with test = \"Wald\" (6); four models (2); five, six and eight rma.uni models, where R stops (3); rma.mv models (three, in two orders) and location-scale models (three, five, six, seven and eight) (7); a third model of another class (1); a third model given by name as btt (1); nine models (1); the same model twice among the first two (1); the printed output of two of the calls (2); 6 of them are R errors and 2 give an R warning); rtol 1e-8 (plus atol 1e-10) for every numeric value (the fit statistics of both models, parameter counts, LRT, p-value, QE, tau2, R2; QM, its degrees of freedom and p-value for the Wald test), NA and NaN told apart; type, method, warning text, error text and printed lines must be equal",
       "30 of 30 matched (fresh run of 2026-12-19, same inputs both sides: Julia gets R's own yi and vi as 17-digit numbers). With three or more models R returns the comparison of the first two, and so does Julia. 6 R errors: Julia stopped with R's exact message in 6 of 6. Largest relative difference of a matched number: 3.5e-11.",
       "none",
       "fresh run of 2026-12-19 (R 4.6.0, metafor 5.3-4, macOS arm64; Julia local commit 2f76b8d): docs-port/records/port-records-19dec/anova-more-models/results-anova-more-models.json",
       "Comparison of 19 December 2026 (anova with more than two models). The case list, the compared elements and the tolerance were written before the Julia side was run (SPEC.md of the comparison) and were not changed. It is a post-fix comparison, not blind: at the commit before the change Julia had no method for more than two models and 29 of the 30 cases stopped; the method was then written to follow R's source, and the Julia side was run four times (two repairs of the comparison script, both in the printed cases: line width and the empty last line; REPAIRS.md). The R results were made once. A negative control (one R number changed in the fourth digit, one R error text reworded) fails exactly those two cases. Not compared: the digits element of the result. Where a fit with one coefficient is given in the place of digits R goes on with a broken digits list; Julia uses the digits of the first model there (no case of this record). No independent check is recorded. Measured on macOS arm64 only. The location-scale and rma.mv models are fitted there with R's order of arithmetic (the default on that system); with those paths switched off the same 30 of 30 match with the same largest difference (run-paths-off.out.txt), so the result does not rest on that default."),
]
