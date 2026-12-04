# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for the helpers (transf_*, fmtp, fmtp2, fmtx, fmtt, replmiss, dfround) and the reshape functions other than rcalc
# (to_long, to_table, to_wide, bldiag, blsplit) of the Julia port, in the SAME format as Metafor.jl-m2/docs-port/evidence.jl
# (struct Ev(id, title, names, loose, rcases, julia, gaps, source; note)). NOT wired into any generator; the old records are untouched.
# To use them, a generator owner would replace the old groups "helpers" (the 58 transf names, fmtp, fmtp2, fmtt, fmtx, replmiss, dfround;
# conv_2x2, conv_delta and conv_wald are in the escalc pilot record conv_helpers) and "reshape" (to_long, to_table, to_wide, bldiag, blsplit; rcalc is in the pilot).
# Every number is read from results-jl-helpers-reshape.json (run-jl-helpers-reshape.jl, 3 December 2026) against oracle-jl-helpers-reshape.json
# (make-jl-helpers-reshape.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64); build-record.py wrote this file from them.
# Tolerance for EVERY numeric value: relative 1e-10 plus absolute 1e-14, never changed per case. NA, NaN, Inf and -Inf are told apart.
# Ids are new (not "helpers" or "reshape"): gen.jl count_conflict has hard-coded branches for those ids.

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
       "",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_args", "transf functions with sample-size, time, proportion or sd arguments",
       ["transf_dtomd", "transf_dtorbis", "transf_dtorpb", "transf_lnortord", "transf_lnortorr", "transf_rpbtod", "transf_rpbtorbis", "transf_rtod", "transf_rtorpb"], String[],
       "84 (fresh R 5.3-4 calls: 5 input vectors per function with ni, ti, n1i, n2i, pi or pc of the same length, scalar, recycled and NA arguments, and missing or mismatched arguments; targs = sd for dtomd; 15 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "84 of 84 matched (fresh run, same inputs both sides). 69 successful R results: 371 of 371 numeric values within rtol 1e-10 (largest relative gap among the matching values: 4e-16); 0 of 0 text or logical values equal. 15 R errors: the port raised an error in 15 of 15 and gave R's exact message in 15.",
       "",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_args_gaps", "transf.pft, ipft, irft, iirft and ipft.hm (sample-size arguments)",
       ["transf_iirft", "transf_ipft", "transf_ipft_hm", "transf_irft", "transf_pft"], String[],
       "46 (fresh R 5.3-4 calls: same kinds of input as the group above; 7 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "41 of 46 matched (fresh run, same inputs both sides). 39 successful R results: 204 of 204 numeric values within rtol 1e-10 (largest relative gap among the matching values: 1.5e-15); 0 of 0 text or logical values equal. 7 R errors: the port raised an error in 7 of 7 and gave R's exact message in 6. The failures are the two cases described in the gap column; every other case matched.",
       "2 kinds of case, 5 cases. (1) xi of length 2 with ni (or ti) of length 3 (pft, ipft, irft, iirft: 1 case each): R recycles xi with the warning 'longer object length is not a multiple of shorter object length' and returns 3 values; the port raises a DimensionMismatch. Minimal reproduction: transf_pft([0.2, 0.5]; ni = [10, 20, 30]); R transf.pft(c(0.2, 0.5), ni = c(10, 20, 30)) gives 0.4949890 0.7853982 0.4753572. (2) ipft.hm without targs (1 case): both stop, R with 'argument \"targs\" is missing, with no default', the port with an UndefKeywordError ('keyword argument `targs` not assigned'). Minimal reproduction: transf_ipft_hm([0.2, 0.5]).",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_int", "transf .int back-transformations (integral over the random-effects distribution)",
       ["transf_dtocles_int", "transf_exp_int", "transf_iabt_int", "transf_iahw_int", "transf_iarcsin_int", "transf_ilogit_int", "transf_iprobit_int", "transf_ztor_int"], String[],
       "136 (fresh R 5.3-4 calls: 4 xi vectors (including NA and a scalar) per function with targs = list(tau2), tau2 = 0, a scalar tau2, a named and an unnamed numeric targs, lower and upper limits, and the error cases (targs missing, negative tau2, tau2 of length 2, no tau2); 32 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "136 of 136 matched (fresh run, same inputs both sides). 104 successful R results: 408 of 408 numeric values within rtol 1e-10 (largest relative gap among the matching values: 6e-16); 0 of 0 text or logical values equal. 32 R errors: the port raised an error in 32 of 32 and gave R's exact message in 32.",
       "",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_transf_mode", "transf .mode back-transformations (mode on the original scale)",
       ["transf_exp_mode", "transf_iabt_mode", "transf_iahw_mode", "transf_iarcsin_mode", "transf_ilogit_mode", "transf_iprobit_mode", "transf_ztor_mode"], String[],
       "105 (fresh R 5.3-4 calls: 4 xi vectors (including NA and a scalar) per function with targs = list(tau2), tau2 = 0, a scalar tau2 and a named numeric targs, and the error cases (targs missing, negative tau2, tau2 of length 2, no tau2); 28 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "105 of 105 matched (fresh run, same inputs both sides). 77 successful R results: 407 of 407 numeric values within rtol 1e-10 (largest relative gap among the matching values: 2.8e-13); 0 of 0 text or logical values equal. 28 R errors: the port raised an error in 28 of 28 and gave R's exact message in 28.",
       "",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_fmt", "fmtp, fmtp2, fmtx, fmtt (number and p-value formatting)",
       ["fmtp", "fmtp2", "fmtt", "fmtx"], String[],
       "76 (fresh R 5.3-4 calls: fmtp 18, fmtp2 12, fmtx 28, fmtt 18: p-values and numbers with NA, 0, 1, out-of-range, digits, pname, equal, sep, add0, quote, cutoff, flag, addwidth, thresh, postfix, matrix and named input; fmtt with df, df1/df2, format 1 and 2, digits as one or two values; 7 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "76 of 76 matched (fresh run, same inputs both sides). 69 successful R results: 0 of 0 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 400 of 400 text or logical values equal. 7 R errors: the port raised an error in 7 of 7 and gave R's exact message in 7.",
       "",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json",
       note="fmtt(call = TRUE) (the language-object form) was not run."),
    Ev("helpers_replmiss", "replmiss (replace missing values)",
       ["replmiss"], String[],
       "26 (fresh R 5.3-4 calls: numeric, character, logical, factor, list, named, matrix and data-frame x and y, scalar y, missing x or y, column names with data; 1 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "24 of 26 matched (fresh run, same inputs both sides). 25 successful R results: 64 of 64 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 16 of 16 text or logical values equal. 1 R errors: the port raised an error in 1 of 1 and gave R's exact message in 1. The failures are the two cases described in the gap column.",
       "2 cases. (1) Data frames: R turns the numeric column into character when x and y are data frames that contain a character column (replmiss on a 3-row frame gives \"1\" \"8\" \"3\" for column a); the port keeps the column numeric. Minimal reproduction: replmiss(data.frame(a = c(1, NA, 3), b = c(\"x\", NA, \"z\")), data.frame(a = c(7, 8, 9), b = c(\"p\", \"q\", \"r\"))). (2) Integer y with numeric x: R returns the numeric vector 1 2 3; the port returns a Vector{Any} (1.0, 2, 3.0), the element type is not promoted. Minimal reproduction: replmiss(Union{Missing,Float64}[1, missing, 3], [1, 2, 3]).",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("helpers_dfround", "dfround (round the columns of a data frame)",
       ["dfround"], String[],
       "21 (fresh R 5.3-4 calls: data frame with numeric, character, logical and integer-valued columns, digits as one value or one per column, drop0 TRUE/FALSE or per column, a matrix, and the error cases (wrong digits or drop0 length or type, not a data frame); 6 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "21 of 21 matched (fresh run, same inputs both sides). 15 successful R results: 133 of 133 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 188 of 188 text or logical values equal. 6 R errors: the port raised an error in 6 of 6 and gave R's exact message in 6.",
       "",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_to_long", "to.long",
       ["to_long"], String[],
       "76 (fresh R 5.3-4 calls: OR, RR, RD, PETO, AS, PHI, YUQ, MPRD, ZPHI, RTET, PR, PLO, IR, IRR, MD, SMD, MN, SMN, COR, ZCOR on bcg, normand, molloy and edge-case data (zero cells, NA) with to, add, drop00, slab, subset, append, vlong, var.names, and vectors without data; 12 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "75 of 76 matched (fresh run, same inputs both sides). 64 successful R results: 6862 of 6862 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 1542 of 1542 text or logical values equal. 12 R errors: the port raised an error in 12 of 12 and gave R's exact message in 12. The failure is the case described in the gap column.",
       "1 case. var.names given as a numeric vector (1, 2, 3, 4): R accepts it and names the columns \"1\" to \"4\"; the port stops with a MethodError (no method String(::Float64)). Minimal reproduction: to_long(\"OR\"; ai = [1.0, 2], bi = [3.0, 4], ci = [5.0, 6], di = [7.0, 8], var_names = [1.0, 2.0, 3.0, 4.0]).",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_to_table", "to.table",
       ["to_table"], String[],
       "68 (fresh R 5.3-4 calls: the same measures and options as to.long (without append, vlong and var.names) plus rows and cols, on bcg, normand, molloy, prop, rate, irr, cor, mean1 and edge-case data; 12 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "68 of 68 matched (fresh run, same inputs both sides). 56 successful R results: 2036 of 2036 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 0 of 0 text or logical values equal. 12 R errors: the port raised an error in 12 of 12 and gave R's exact message in 12.",
       "",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_to_wide", "to.wide",
       ["to_wide"], String[],
       "63 (fresh R 5.3-4 calls: long-format data sets (two-arm, multi-arm, character study ids, a single arm per study, an arm with NA group, a repeated arm, balanced 3- and 4-arm studies) with study and grp given by name or position, ref, grpvars, postfix, addid, addcomp, adddesign, minlen, var.names, and the error cases; 26 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "49 of 63 matched (fresh run, same inputs both sides). 37 successful R results: 878 of 878 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 774 of 774 text or logical values equal. 26 R errors: the port raised an error in 16 of 26 and gave R's exact message in 16. The failures are the two kinds described in the gap column.",
       "14 cases, 2 kinds. (1) 10 cases where R itself stops with an internal error, not a designed message ('replacement has 2 rows, data has 6', or '3 rows' for 4-arm studies), and the port returns a table. These are balanced designs (every study has the same 3 or 4 arms) with the comp or design columns requested; with addcomp = FALSE and adddesign = FALSE both work. Minimal reproduction: R to.wide(data.frame(id = c(1,1,1,2,2,2,3,3,3), g = rep(c(\"x\",\"y\",\"z\"), 3), v1 = 1:9), study = \"id\", grp = \"g\", grpvars = \"v1\") stops; the port returns a frame. (2) 4 cases where every study has one arm: R returns a list whose elements comp and design carry names \"1\" to \"4\"; the port's elements have no names (values equal).",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_bldiag", "bldiag",
       ["bldiag"], String[],
       "31 (fresh R 5.3-4 calls: matrices, scalars, vectors, a list of these, empty matrices, a matrix with dimnames, order (plain and as an order(...) call), and the error cases; 2 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "27 of 31 matched (fresh run, same inputs both sides). 29 successful R results: 507 of 510 numeric values within rtol 1e-10 (largest relative gap among the matching values: 0); 0 of 0 text or logical values equal. 2 R errors: the port raised an error in 2 of 2 and gave R's exact message in 2. The failures are the two kinds described in the gap column.",
       "4 cases, 2 kinds. (1) 3 cases with NA in an input matrix: R keeps NA in the result, the port returns a Float64 matrix with NaN in those places (the values are otherwise equal). Minimal reproduction: bldiag(matrix(c(NA, 1, 2, 3), 2, 2), 1). (2) 1 case with a list as a later argument: R bldiag(matrix(1:4, 2, 2), list(1, 2)) returns the 4x4 block-diagonal matrix with diag(1, 2); the port stops with \"'list' object cannot be coerced to type 'double'\".",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json"),
    Ev("reshape_blsplit", "blsplit",
       ["blsplit"], String[],
       "29 (fresh R 5.3-4 calls: numeric, character and factor cluster, sort, NA in cluster, fun given by name with and without args, a matrix with dimnames, and the error cases; 6 of them are R errors); rtol 1e-10 (plus atol 1e-14) for every numeric value; NA, NaN, Inf and -Inf told apart; names, row names, factor levels, text and logical values exact",
       "26 of 29 matched (fresh run, same inputs both sides). 23 successful R results: 134 of 174 numeric values within rtol 1e-10 (largest relative gap among the matching values: 2e-16); 0 of 0 text or logical values equal. 6 R errors: the port raised an error in 6 of 6 and gave R's exact message in 6. The failures are the two kinds described in the gap column.",
       "3 cases, 2 kinds. (1) 2 cases with NA in cluster: R returns NA entries for the rows selected by NA, the port returns NaN there. Minimal reproduction: blsplit(S, cluster = c(1, NA, 1, NA)) for a symmetric 4x4 S. (2) 1 case with NA in the matrix: blsplit(matrix(c(1, NA, NA, 1), 2, 2), cluster = c(1, 1)) returns the single block in R; the port stops with a TypeError (non-boolean Missing used in boolean context).",
       "fresh run 3 Dec 2026: planning/w5/jl-helpers-reshape/results-jl-helpers-reshape.json",
       note="fun was given as a Julia callable in 5 cases where the R name (t, solve, mean, round) is not a name the port resolves (its string lookup covers Base and LinearAlgebra only; R's t, solve and mean give 'object not found', and Base.round does not take a matrix); the names it does resolve (sum, det, diag) were passed as strings."),
]
