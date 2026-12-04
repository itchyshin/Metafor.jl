# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for the escalc family of the Julia port, in the SAME format as Metafor.jl-m2/docs-port/evidence.jl
# (struct Ev(id, title, names, loose, rcases, julia, gaps, source; note)). NOT wired into any generator: the old records in
# evidence.jl are untouched. To use them, a generator owner would replace the old groups "escalc", "escalc_methods", "vcalc"
# and split the groups "helpers" and "reshape" (conv_2x2, conv_delta, conv_wald and rcalc leave them).
#
# Every number below is read from results-jl-escalc.json (run-jl-escalc.jl, 3 December 2026) against oracle-jl-escalc.json
# (make-jl-escalc.R: real R 5.3-4 metafor 5.3.4, R 4.6.0, arm64). Same inputs on both sides: Metadat data sets bcg,
# normand1999, molloy2014, konstantopoulos2011 plus synthetic edge-case data (zero cells, double zero, NA, sd 0, n 4, r +-0.999).
# Tolerance used for EVERY numeric quantity: relative 1e-10 plus absolute 1e-14 (never changed per case). NA/NaN/Inf positions
# must agree (the JSON oracle writes all three as null, so they are not told apart). Names, row names, text, logical columns,
# the ni attribute and printed text are compared exactly. R errors must be raised by Julia, and the message compared.
# NOTE: the id is "escalc_fresh", not "escalc": gen.jl (count_conflict) has a hard-coded branch for id "escalc" that always returns the old
# "counts not reconciled" text, whatever the figures are. Same hard-coded ids: "reshape", "helpers", "glmm".
# Sources are tagged "fresh run" so the generator's wording for source tags can be added.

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
       "343 (fresh R 5.3-4 calls: 72 measures on 6 data sets with edge rows, vtype, add, to, drop00, correct, slab, subset, include, flip, var.names, add.measure, append, digits; 21 of them are R errors); rtol 1e-10 (plus atol 1e-14) for yi, vi, ni and every other numeric column",
       "342 of 343 matched (fresh run, same inputs both sides). 322 successful results: 3478 yi, 3478 vi, 17105 other numeric values and 3292 ni values all within rtol 1e-10 (largest relative gap among them: yi 1.7e-13, vi 7.4e-14, other columns 4.7e-15, ni exact); column names, row names, yi.names and vi.names exact. 21 R errors: Julia raised an error in 21 of 21 and gave R's exact message in 20.",
       "1 case: escalc(NULL, ai = ...) (measure passed explicitly as NULL). R stops with \"The 'measure' argument must be a character string.\"; Julia stops too but with \"Must specify an effect size or outcome measure via the 'measure' argument.\" (the text R gives when measure is omitted, which Julia reproduces). Julia's default nothing cannot tell NULL from omitted. Minimal reproduction: escalc(nothing; ai = [1.0, 2.0], data = (ai = [1.0, 2.0],)).",
       "fresh run 3 Dec 2026: planning/w5/jl-escalc/results-jl-escalc.json",
       note="Run on arm64 (macOS) only; R and Julia both arm64, so R's fused multiply-add behaviour is shared. x86-64 not run. Inf, -Inf, NaN and NA are not told apart (all null in the oracle); 625 of 3478 yi values are non-finite or NA by design (edge rows). Julia warned in the same 53 of 343 cases in which R warned (presence only; texts not compared)."),
    Ev("escalc_methods", "escalc-class methods (print, subsetting, cbind, rbind, aggregate)",
       ["cbind", "rbind", "aggregate", "print_escalc", "rsubset"], String[],
       "22 (fresh R 5.3-4 calls: print 4, subsetting 6, cbind 1, rbind 2, aggregate 9; 3 of them are R errors); rtol 1e-10 (plus atol 1e-14) for numeric columns",
       "22 of 22 matched (fresh run). Printed text identical line by line in 4 of 4 (width 200); numeric columns within rtol 1e-10 (largest relative gap over all other numeric columns of the run 4.7e-15); names, row names, ni and attributes exact; 3 R errors raised with R's exact message.",
       "none",
       "fresh run 3 Dec 2026: planning/w5/jl-escalc/results-jl-escalc.json",
       note="Scope: methods on escalc objects made from normand1999, bcg and konstantopoulos2011 only. aggregate was run for struct CS (4 variants), ID and CAR (CAR: R and Julia both stop because the V matrix is not positive definite, same message)."),
    Ev("vcalc", "vcalc",
       ["vcalc"], String[],
       "18 (fresh R 5.3-4 calls: cluster, obs, type, time1, time2, subgroup, grp1/grp2 with w1/w2, rvars, nearpd, sparse; 4 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every matrix element",
       "18 of 18 matched (fresh run): 14 matrices equal to R in dimension and in all elements, within rtol 1e-10 (largest relative gap 4.2e-15 over all matrix elements of vcalc and rcalc); 4 R errors raised with R's exact message.",
       "none",
       "fresh run 3 Dec 2026: planning/w5/jl-escalc/results-jl-escalc.json",
       note="Only small inputs (6 clusters, up to 5 rows each, and dat.konstantopoulos2011). sparse=TRUE compared after conversion to a dense matrix."),
    Ev("conv_helpers", "conv.2x2, conv.delta, conv.wald",
       ["conv_2x2", "conv_delta", "conv_wald"], String[],
       "35 (fresh R 5.3-4 calls: conv.2x2 15, conv.delta 10, conv.wald 10; 4 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric column",
       "35 of 35 matched (fresh run): numeric columns within rtol 1e-10 (largest relative gap over all other numeric columns of the run 4.7e-15), column names, row names and attributes exact, 4 R errors raised with R's exact message. conv.2x2 methods simple, optim and search all compared.",
       "none",
       "fresh run 3 Dec 2026: planning/w5/jl-escalc/results-jl-escalc.json",
       note="Not covered here: the 90-odd transf functions, fmt functions, replmiss and dfround (old group 'helpers'). conv_fivenum: 10 fresh calls for methods default and blue also matched (10 of 10, 1 R error), but qe, bc and mln (the add-on) were not run in this pilot, so no conv_fivenum record is written."),
    Ev("rcalc", "rcalc",
       ["rcalc"], String[],
       "10 (fresh R 5.3-4 calls: matrix interface 7, formula interface 3; options rtoz, upper, nfun, NA entries, 2x2 matrix; 2 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value",
       "10 of 10 matched (fresh run): the stacked data frame and the sampling covariance matrix equal to R, numeric values within rtol 1e-10 (largest relative gap 4.2e-15), 2 R errors raised with R's exact message.",
       "none",
       "fresh run 3 Dec 2026: planning/w5/jl-escalc/results-jl-escalc.json",
       note="Not covered: the list-of-matrices interface and simplify = FALSE. Other members of the old group 'reshape' (to_long, to_wide, to_table, bldiag, blsplit) were not rerun."),
]
