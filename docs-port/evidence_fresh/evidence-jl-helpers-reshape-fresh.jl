# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for the helpers (transf_*, fmtp, fmtp2, fmtx, fmtt, replmiss, dfround) and the reshape functions other than rcalc
# (to_long, to_table, to_wide, bldiag, blsplit) of the Julia port, in the format of Metafor.jl-m2/docs-port/evidence.jl (struct Ev).
# WRITTEN BY gen-evidence.py (4 Dec 2026); do not edit by hand, rerun the script.
# Every number is read from results-jl-helpers-reshape.json (run-jl-helpers-reshape.jl, rerun 4 Dec 2026 on the current source) against
# oracle-jl-helpers-reshape.json (make-jl-helpers-reshape.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64; unchanged since 3 Dec).
# Tolerance for EVERY numeric value: relative 1e-10 plus absolute 1e-14, never changed per case. NA, NaN, Inf and -Inf are told apart.
# Gap texts are made from the failing-case list of the rerun only; a cause is given where one is on record, with its source.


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
    Ev("helpers_transf_basic", "transf functions of one argument (back- and forward transformations)",
       ["transf_abt", "transf_ahw", "transf_arcsin", "transf_clestod", "transf_dtobesd", "transf_dtocles", "transf_dtocliffd", "transf_dtolnor_logis", "transf_dtolnor_norm", "transf_dtoovl", "transf_dtou1", "transf_dtou2", "transf_dtou3", "transf_iabt", "transf_iahw", "transf_iarcsin", "transf_ilogit", "transf_iprobit", "transf_isqrt", "transf_lnortod_logis", "transf_lnortod_norm", "transf_lnortortet_digby", "transf_lnortortet_pearson", "transf_logit", "transf_probit", "transf_r2toz", "transf_rtoz", "transf_ztor", "transf_ztor2"], String[],
       "203 (fresh R 5.3-4 calls: 7 input vectors per function on a range of inputs including NA, NaN, Inf, -Inf, 0, boundary and out-of-domain values and a scalar input; 0 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "203 of 203 matched (fresh run, same inputs both sides). 203 successful R results: 1102 of 1102 numeric values within rtol 1e-10 (largest relative gap among the matching values: 2.3e-14); 0 of 0 text or logical values equal. 0 R errors: the port raised an error in 0 of 0 and gave R's exact message in 0.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_args", "transf functions with sample-size, time, proportion or sd arguments",
       ["transf_dtomd", "transf_dtorbis", "transf_dtorpb", "transf_lnortord", "transf_lnortorr", "transf_rpbtod", "transf_rpbtorbis", "transf_rtod", "transf_rtorpb"], String[],
       "84 (fresh R 5.3-4 calls: 5 input vectors per function with ni, ti, n1i, n2i, pi or pc of the same length, scalar, recycled and NA arguments, and missing or mismatched arguments; targs = sd for dtomd; 15 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "84 of 84 matched (fresh run, same inputs both sides). 69 successful R results: 371 of 371 numeric values within rtol 1e-10 (largest relative gap among the matching values: 4e-16); 0 of 0 text or logical values equal. 15 R errors: the port raised an error in 15 of 15 and gave R's exact message in 15.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_args_gaps", "transf.pft, ipft, irft, iirft and ipft.hm (sample-size arguments)",
       ["transf_iirft", "transf_ipft", "transf_ipft_hm", "transf_irft", "transf_pft"], String[],
       "46 (fresh R 5.3-4 calls: same kinds of input as the group above; 7 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "46 of 46 matched (fresh run, same inputs both sides). 39 successful R results: 216 of 216 numeric values within rtol 1e-10 (largest relative gap among the matching values: 1.5e-15); 0 of 0 text or logical values equal. 7 R errors: the port raised an error in 7 of 7 and gave R's exact message in 7.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_int", "transf .int back-transformations (integral over the random-effects distribution)",
       ["transf_dtocles_int", "transf_exp_int", "transf_iabt_int", "transf_iahw_int", "transf_iarcsin_int", "transf_ilogit_int", "transf_iprobit_int", "transf_ztor_int"], String[],
       "136 (fresh R 5.3-4 calls: 4 xi vectors (including NA and a scalar) per function with targs = list(tau2), tau2 = 0, a scalar tau2, a named and an unnamed numeric targs, lower and upper limits, and the error cases (targs missing, negative tau2, tau2 of length 2, no tau2); 32 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "136 of 136 matched (fresh run, same inputs both sides). 104 successful R results: 408 of 408 numeric values within rtol 1e-10 (largest relative gap among the matching values: 6e-16); 0 of 0 text or logical values equal. 32 R errors: the port raised an error in 32 of 32 and gave R's exact message in 32.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_mode", "transf .mode back-transformations (mode on the original scale)",
       ["transf_exp_mode", "transf_iabt_mode", "transf_iahw_mode", "transf_iarcsin_mode", "transf_ilogit_mode", "transf_iprobit_mode", "transf_ztor_mode"], String[],
       "105 (fresh R 5.3-4 calls: 4 xi vectors (including NA and a scalar) per function with targs = list(tau2), tau2 = 0, a scalar tau2 and a named numeric targs, and the error cases (targs missing, negative tau2, tau2 of length 2, no tau2); 28 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "105 of 105 matched (fresh run, same inputs both sides). 77 successful R results: 407 of 407 numeric values within rtol 1e-10 (largest relative gap among the matching values: 2.8e-13); 0 of 0 text or logical values equal. 28 R errors: the port raised an error in 28 of 28 and gave R's exact message in 28.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_fmt", "fmtp, fmtp2, fmtx, fmtt (number and p-value formatting)",
       ["fmtp", "fmtp2", "fmtt", "fmtx"], String[],
       "76 (fresh R 5.3-4 calls: fmtp 18, fmtp2 12, fmtx 28, fmtt 18: p-values and numbers with NA, 0, 1, out-of-range, digits, pname, equal, sep, add0, quote, cutoff, flag, addwidth, thresh, postfix, matrix and named input; fmtt with df, df1/df2, format 1 and 2, digits as one or two values; 7 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "76 of 76 matched (fresh run, same inputs both sides). 69 successful R results: 0 of 0 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 400 of 400 text or logical values equal. 7 R errors: the port raised an error in 7 of 7 and gave R's exact message in 7.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json",
       note="fmtt(call = TRUE) (the language-object form) was not run."),
    Ev("helpers_replmiss", "replmiss (replace missing values)",
       ["replmiss"], String[],
       "26 (fresh R 5.3-4 calls: numeric, character, logical, factor, list, named, matrix and data-frame x and y, scalar y, missing x or y, column names with data; 1 of them is an R error); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "26 of 26 matched (fresh run, same inputs both sides). 25 successful R results: 67 of 67 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 19 of 19 text or logical values equal. 1 R errors: the port raised an error in 1 of 1 and gave R's exact message in 1.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_dfround", "dfround (round the columns of a data frame)",
       ["dfround"], String[],
       "21 (fresh R 5.3-4 calls: data frame with numeric, character, logical and integer-valued columns, digits as one value or one per column, drop0 TRUE/FALSE or per column, a matrix, and the error cases (wrong digits or drop0 length or type, not a data frame); 6 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "21 of 21 matched (fresh run, same inputs both sides). 15 successful R results: 133 of 133 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 188 of 188 text or logical values equal. 6 R errors: the port raised an error in 6 of 6 and gave R's exact message in 6.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_to_long", "to.long",
       ["to_long"], String[],
       "76 (fresh R 5.3-4 calls: OR, RR, RD, PETO, AS, PHI, YUQ, MPRD, ZPHI, RTET, PR, PLO, IR, IRR, MD, SMD, MN, SMN, COR, ZCOR on bcg, normand, molloy and edge-case data (zero cells, NA) with to, add, drop00, slab, subset, append, vlong, var.names, and vectors without data; 12 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "76 of 76 matched (fresh run, same inputs both sides). 64 successful R results: 7018 of 7018 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 1594 of 1594 text or logical values equal. 12 R errors: the port raised an error in 12 of 12 and gave R's exact message in 12.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_to_table", "to.table",
       ["to_table"], String[],
       "68 (fresh R 5.3-4 calls: the same measures and options as to.long (without append, vlong and var.names) plus rows and cols, on bcg, normand, molloy, prop, rate, irr, cor, mean1 and edge-case data; 12 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "68 of 68 matched (fresh run, same inputs both sides). 56 successful R results: 2036 of 2036 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 0 of 0 text or logical values equal. 12 R errors: the port raised an error in 12 of 12 and gave R's exact message in 12.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_to_wide", "to.wide",
       ["to_wide"], String[],
       "63 (fresh R 5.3-4 calls: long-format data sets (two-arm, multi-arm, character study ids, a single arm per study, an arm with NA group, a repeated arm, balanced 3- and 4-arm studies) with study and grp given by name or position, ref, grpvars, postfix, addid, addcomp, adddesign, minlen, var.names, and the error cases; 26 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "53 of 63 matched (fresh run, same inputs both sides). 37 successful R results: 878 of 878 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 774 of 774 text or logical values equal. 26 R errors: the port raised an error in 16 of 26 and gave R's exact message in 16.",
       "10 cases do not match. (1) 10 cases, an R fault that the port does not copy: for balanced 3- or 4-arm designs with the comp or design columns requested, R 5.3-4 itself stops with an internal error ('replacement has 2 rows, data has 6', or '3 rows'), not a designed message, and the port returns the wide table; with addcomp = FALSE and adddesign = FALSE both work. Minimal reproduction in R: to.wide(data.frame(id = c(1,1,1,2,2,2,3,3,3), g = rep(c('x','y','z'), 3), v1 = 1:9), study = 'id', grp = 'g', grpvars = 'v1') stops (FIXES-julia.md, 'Not fixed'; the R error text is in the oracle). Case id and first recorded difference: tw-875: error raised where R stops: R error 'replacement has 2 rows, data has 6' but the port returned a result; tw-876: error raised where R stops: R error 'replacement has 2 rows, data has 6' but the port returned a result; tw-878: error raised where R stops: R error 'replacement has 2 rows, data has 6' but the port returned a result; tw-879: error raised where R stops: R error 'replacement has 2 rows, data has 6' but the port returned a result; tw-895: error raised where R stops: R error 'replacement has 3 rows, data has 6' but the port returned a result; tw-896: error raised where R stops: R error 'replacement has 3 rows, data has 6' but the port returned a result; tw-898: error raised where R stops: R error 'replacement has 3 rows, data has 6' but the port returned a result; tw-899: error raised where R stops: R error 'replacement has 3 rows, data has 6' but the port returned a result; tw-903: error raised where R stops: R error 'replacement has 2 rows, data has 6' but the port returned a result; tw-904: error raised where R stops: R error 'replacement has 3 rows, data has 6' but the port returned a result.",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_bldiag", "bldiag",
       ["bldiag"], String[],
       "31 (fresh R 5.3-4 calls: matrices, scalars, vectors, a list of these, empty matrices, a matrix with dimnames, order (plain and as an order(...) call), and the error cases; 2 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "31 of 31 matched (fresh run, same inputs both sides). 29 successful R results: 526 of 526 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 0 of 0 text or logical values equal. 2 R errors: the port raised an error in 2 of 2 and gave R's exact message in 2.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_blsplit", "blsplit",
       ["blsplit"], String[],
       "29 (fresh R 5.3-4 calls: numeric, character and factor cluster, sort, NA in cluster, fun given by name with and without args, a matrix with dimnames, and the error cases; 6 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "29 of 29 matched (fresh run, same inputs both sides). 23 successful R results: 178 of 178 numeric values within rtol 1e-10 (largest relative gap among the matching values: 2e-16); 0 of 0 text or logical values equal. 6 R errors: the port raised an error in 6 of 6 and gave R's exact message in 6.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json",
       note="fun is given by its R name as text (t, solve, mean, sum, det, diag), as in R. One R name, round, has no entry in the port's table of R function names; the 2 cases that use it pass an equivalent Julia callable."),
]
