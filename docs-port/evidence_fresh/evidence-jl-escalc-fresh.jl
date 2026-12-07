# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for escalc, the escalc-class methods, vcalc, conv.2x2 / conv.delta / conv.wald, rcalc and 10 conv.fivenum calls of the
# Julia port, in the format of Metafor.jl-m2/docs-port/evidence.jl (struct Ev). WRITTEN BY gen-evidence.py (4 Dec 2026); do not edit by hand.
# Every number is read from results-jl-escalc.json (run-jl-escalc.jl, rerun 4 Dec 2026 on the current source) against oracle-jl-escalc.json
# (make-jl-escalc.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64; unchanged since 3 Dec). Same inputs on both sides.
# Tolerance for every numeric quantity, never changed per case: relative 1e-10 plus absolute 1e-14. Exact: names, row names, attributes, text
# and logical columns, printed text, NA/NaN/Inf positions (jointly), error raised and error text (whitespace normalised).
# One harness fault was fixed before this run (no tolerance touched): R's explicit measure = NULL was sent to the port as an omitted argument.
# Gap texts are made from the failing-case list of the rerun only.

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
    Ev("escalc_fresh", "escalc: effect sizes and sampling variances",
       ["escalc"], String[],
       "343 (fresh R 5.3-4 calls: 72 measures on 6 data sets with edge rows, vtype, add, to, drop00, correct, slab, subset, include, flip, var.names, add.measure, append, digits; 21 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value",
       "343 of 343 matched (fresh run, same inputs both sides). 322 of 322 successful R results equal to R: numeric values within rtol 1e-10 (largest relative gap among the matching values of the whole run (438 cases): yi 1.7e-13, vi 7.4e-14, other numeric columns 4.7e-15, matrix elements 4.2e-15); names, row names, attributes, text and logical values exact. Over the run 3478 of 3478 yi, 3478 of 3478 vi, 17105 of 17105 other numeric values and 3292 of 3292 ni values agree. 21 R errors: Julia raised an error in 21 of 21 and gave R's exact message in 21.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-escalc/results-jl-escalc.json",
       note="Run on arm64 (macOS) only; R and Julia both arm64, so R's fused multiply-add behaviour is shared. x86-64 not run. Inf, -Inf, NaN and NA are not told apart (all null in the oracle); many yi values are non-finite or NA by design (edge rows). An explicit measure = NULL in R is passed as an explicit nothing (escalc(nothing; ...)), an omitted measure as an omitted argument. Warning texts are not compared (presence only)."),
    Ev("escalc_methods", "escalc-class methods (print, subsetting, cbind, rbind, aggregate)",
       ["cbind", "rbind", "aggregate", "print_escalc", "rsubset"], String[],
       "22 (fresh R 5.3-4 calls: print (escalc) 4, [ (subsetting) 6, cbind 1, rbind 2, aggregate 9; 3 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value",
       "22 of 22 matched (fresh run, same inputs both sides). 19 of 19 successful R results equal to R: numeric values within rtol 1e-10 (largest relative gap among the matching values of the whole run (438 cases): yi 1.7e-13, vi 7.4e-14, other numeric columns 4.7e-15, matrix elements 4.2e-15); names, row names, attributes, text and logical values exact. Printed text identical line by line in 4 of 4 printed calls (width 200). 3 R errors: Julia raised an error in 3 of 3 and gave R's exact message in 3.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-escalc/results-jl-escalc.json",
       note="Scope: methods on escalc objects made from normand1999, bcg and konstantopoulos2011 only. aggregate was run for struct CS (4 variants), ID and CAR (CAR: R and Julia both stop because the V matrix is not positive definite, same message). The record covers five functions; the count per function is in the R cases line."),
    Ev("vcalc", "vcalc",
       ["vcalc"], String[],
       "18 (fresh R 5.3-4 calls: cluster, obs, type, time1, time2, subgroup, grp1/grp2 with w1/w2, rvars, nearpd, sparse; 4 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value",
       "18 of 18 matched (fresh run, same inputs both sides). 14 of 14 successful R results equal to R: numeric values within rtol 1e-10 (largest relative gap among the matching values of the whole run (438 cases): yi 1.7e-13, vi 7.4e-14, other numeric columns 4.7e-15, matrix elements 4.2e-15); names, row names, attributes, text and logical values exact. 4 R errors: Julia raised an error in 4 of 4 and gave R's exact message in 4.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-escalc/results-jl-escalc.json",
       note="Only small inputs (6 clusters, up to 5 rows each, and dat.konstantopoulos2011). sparse=TRUE compared after conversion to a dense matrix."),
    Ev("conv_helpers", "conv.2x2, conv.delta, conv.wald",
       ["conv_2x2", "conv_delta", "conv_wald"], String[],
       "35 (fresh R 5.3-4 calls: conv.2x2 15, conv.delta 10, conv.wald 10; 4 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value",
       "35 of 35 matched (fresh run, same inputs both sides). 31 of 31 successful R results equal to R: numeric values within rtol 1e-10 (largest relative gap among the matching values of the whole run (438 cases): yi 1.7e-13, vi 7.4e-14, other numeric columns 4.7e-15, matrix elements 4.2e-15); names, row names, attributes, text and logical values exact. conv.2x2 methods simple, optim and search all compared. 4 R errors: Julia raised an error in 4 of 4 and gave R's exact message in 4.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-escalc/results-jl-escalc.json",
       note="The record covers three functions; the count per function is in the R cases line."),
    Ev("rcalc", "rcalc",
       ["rcalc"], String[],
       "10 (fresh R 5.3-4 calls: matrix interface 7, formula interface 3; options rtoz, upper, nfun, NA entries, 2x2 matrix; 2 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value",
       "10 of 10 matched (fresh run, same inputs both sides). 8 of 8 successful R results equal to R: numeric values within rtol 1e-10 (largest relative gap among the matching values of the whole run (438 cases): yi 1.7e-13, vi 7.4e-14, other numeric columns 4.7e-15, matrix elements 4.2e-15); names, row names, attributes, text and logical values exact. 2 R errors: Julia raised an error in 2 of 2 and gave R's exact message in 2.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-escalc/results-jl-escalc.json",
       note="Not covered: the list-of-matrices interface and simplify = FALSE."),
    Ev("conv_fivenum_basic_fresh", "conv.fivenum (methods default, luo/wan/shi, hozo, bland, blue; a second, small record)",
       ["conv_fivenum"], String[],
       "10 (fresh R 5.3-4 calls: methods default, blue, luo/wan/shi, hozo and bland on rows with all five numbers, default and blue on rows with quartiles only, the range-only case, dist = lnorm and the error case without any summary; 1 of them is an R error); rtol 1e-10 (plus atol 1e-14) for every numeric value",
       "10 of 10 matched (fresh run, same inputs both sides). 9 of 9 successful R results equal to R: numeric values within rtol 1e-10 (largest relative gap among the matching values of the whole run (438 cases): yi 1.7e-13, vi 7.4e-14, other numeric columns 4.7e-15, matrix elements 4.2e-15); names, row names, attributes, text and logical values exact. 1 R errors: Julia raised an error in 1 of 1 and gave R's exact message in 1.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-escalc/results-jl-escalc.json",
       note="A small record from the escalc run (10 calls). The methods qe, bc and mln and more blue calls are in the larger conv.fivenum record."),
]
