# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence record for conv.fivenum (methods qe, bc, mln, blue) of the Julia port, in the format of Metafor.jl-m2/docs-port/evidence.jl.
# WRITTEN BY gen-evidence.py (4 Dec 2026); do not edit by hand. Every number is read from results-jl-conv-fivenum.json (run-jl-conv-fivenum.jl)
# against oracle-jl-conv-fivenum.json (make-jl-conv-fivenum.R: real R, metafor 5.3.4, estmeansd, metaBLUE, arm64). Same inputs on both sides.
# Tolerance, stated before the run (R script header, runner header, planning/w5/DAY1-julia.md) and not changed per case:
#   blue: relative 1e-10 plus absolute 1e-14;  qe, bc, mln: relative 1e-6 plus absolute 1e-8;  flags, distribution, warnings, errors exact.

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
    Ev("conv_fivenum_fresh", "conv.fivenum (methods qe, bc, mln and blue)",
       ["conv_fivenum"], String[],
       "76 (fresh R 5.3-4 calls of conv.fivenum with estmeansd 1.0.1 and metaBLUE 1.0.0: by first method blue 19, qe 18, bc 20, mln 18, wan 1; 14 input rows (five-number, quartile-only and range-only summaries, n from 3 to 1200, values in (0, 1), negative values, a zero, tied quartiles, strong skew, n missing), seeds for bc and mln, several rows in one call, test = FALSE, dist = lnorm, mixed methods; 11 of them are R errors); rtol 1e-10 (plus atol 1e-14) for method blue and rtol 1e-6 (plus atol 1e-8) for the optimiser-based methods qe, bc and mln, stated before the run",
       "76 of 76 matched (fresh run, same inputs both sides): blue 19 of 19 (largest relative gap among its matching cases 3.8e-15), qe, bc and mln 57 of 57 (largest relative gap among their matching cases 6.8e-8). Compared: mean, sd, tval, crit; exact: NA positions, the sig flags, the selected distribution, warning texts. 11 R errors: the port raised an error in 11 of 11 and gave R's exact message in 11.",
       "none",
       "fresh run 4 Dec 2026: planning/w5/jl-conv-fivenum/results-jl-conv-fivenum.json",
       note="The calls are those of the independent check of 1 December 2026, run again with one pass or fail outcome per call. The methods qe, bc and mln (estmeansd, GPL-3.0-or-later) are in the separate optional add-on MetaforEstmeansd and are checked with it loaded; blue (metaBLUE, GPL-2 only) is in the package. bc and mln draw random numbers and are compared with seed = given on both sides. Run on arm64 only."),
]
