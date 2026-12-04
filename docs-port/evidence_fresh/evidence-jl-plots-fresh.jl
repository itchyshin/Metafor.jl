# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for the plot functions of the Julia port, in the SAME format as Metafor.jl-m2/docs-port/evidence.jl
# (struct Ev(id, title, names, loose, rcases, julia, gaps, source; note)). NOT wired into any generator: the old plot records
# (radial, labbe, baujat, qqnorm, regplot, plot_infl, cumul_plots, forest, funnel) are untouched; an integration owner would replace them by these 9 records.
#
# Every number is read from results-jl-plots.json (run-jl-plots.jl, full rerun of 4 December 2026) against oracle-jl-plots.json
# (make-jl-plots.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64). 236 R cases, same inputs both sides. "Matched" means: the recorded
# graphics-call trace (sequence of primitives and their coordinates, limits, labels, colours) equals R's AND every element of the returned
# list or data frame equals R's, within the tolerance below; for an R error it means the port raised the same message after
# whitespace normalisation. Pixels are never compared.
# Tolerance, written in the R script before the first run and never changed per case:
#   kind A (closed form: DL, FE, MH, Peto, default methods): rtol 1e-9 plus atol 1e-12.  kind B (REML fits): rtol 1e-6 plus atol 1e-9.
#   exact: primitive names, text, colours, logicals, NA / Inf positions, vector lengths, whether R errors, error text.
# The ids end in "_fresh" because gen.jl's count_conflict has hard-coded branches for some old ids.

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

const TOLTXT = "rtol 1e-9 (plus atol 1e-12) for closed-form fits; rtol 1e-6 (plus atol 1e-9) for REML fits"
const SRC = "fresh run 4 Dec 2026: planning/w5/jl-plots/results-jl-plots.json"
const NOTE_PLOTS = "Trace-level comparison with real R 5.3-4 (every graphics primitive R's own plot function calls is recorded with its arguments; the port's recorder is compared with it); not pixel identical. Compared: sequence of primitives; x, y, x0, y0, x1, y1, xleft, ybottom, xright, ytop, a, b, h, v, at, side, mat, xlim, ylim, usr, col, border, bg, lty, pch, lwd, adj, pos, font, labels, text, legend, cex, xlab, ylab, main; the returned list or data frame. Largest gap among passing value cases: kind A relative 5.5e-10 (absolute 5.5e-11, regplot on an uncentred year moderator), kind B within 6.3e-13 absolute. Models: bcg (k = 13; DL, REML, FE, one and two moderators, OR and RR, MH, Peto), NA rows, k = 1, 2, 3, ties, a zero sampling variance, zero cells in 2x2 tables. Not covered: drawing (render_trace), qqnorm envelope (R random numbers), rma.mv, rma.glmm, rma.ls and selmodel inputs, forest addpoly and the other forest.default options, warnings, arm64 only."

const EVIDENCE_FRESH = Ev[
    Ev("forest_fresh", "forest.rma and forest.default", ["forest", "forest_trace", "forest_default_trace"], String[],
       "62 (fresh R 5.3-4 calls; 12 of them are R errors); " * TOLTXT,
       "61 of 62 matched (fresh run): 49 of 50 value cases within tolerance; 12 of 12 R errors reproduced with R's exact message.",
       "1 case. forest.rma of rma(mods = ~ ablat + year) on bcg (year uncentred, ill-conditioned fit) with addfit = TRUE: confidence-band polygon x, element 17968: R -0.0469610308847431, port -0.04696103083678027 (absolute 4.8e-11, relative 1.02e-9, just above rtol 1e-9). Against an exact (100-digit) reference R's own value is further from the exact number than the port's on this model, so the case stays not matched and the tolerance is unchanged.",
       SRC, note = NOTE_PLOTS),
    Ev("funnel_fresh", "funnel.rma and funnel.default", ["funnel", "funnel_trace", "funnel_default_trace"], String[],
       "42 (fresh R 5.3-4 calls; 5 of them are R errors); " * TOLTXT,
       "42 of 42 matched (fresh run): 37 of 37 value cases within tolerance; 5 of 5 R errors reproduced with R's exact message.",
       "none",
       SRC, note = NOTE_PLOTS),
    Ev("radial_fresh", "radial", ["radial"], String[],
       "19 (fresh R 5.3-4 calls; 5 of them are R errors); " * TOLTXT,
       "19 of 19 matched (fresh run): 14 of 14 value cases within tolerance; 5 of 5 R errors reproduced with R's exact message.",
       "none", SRC, note = NOTE_PLOTS),
    Ev("labbe_fresh", "labbe", ["labbe"], String[],
       "16 (fresh R 5.3-4 calls; 4 of them are R errors); " * TOLTXT,
       "16 of 16 matched (fresh run): 12 of 12 value cases within tolerance; 4 of 4 R errors reproduced with R's exact message.",
       "none", SRC, note = NOTE_PLOTS),
    Ev("baujat_fresh", "baujat", ["baujat"], String[],
       "21 (fresh R 5.3-4 calls; 3 of them are R errors); " * TOLTXT,
       "21 of 21 matched (fresh run): 18 of 18 value cases within tolerance; 3 of 3 R errors reproduced with R's exact message.",
       "none",
       SRC, note = NOTE_PLOTS),
    Ev("qqnorm_fresh", "qqnorm", ["qqnorm"], String[],
       "21 (fresh R 5.3-4 calls, envelope = FALSE; 3 of them are R errors); " * TOLTXT,
       "18 of 21 matched (fresh run): 15 of 18 value cases within tolerance; 3 of 3 R errors reproduced with R's exact message.",
       "3 cases. (1) Ties, 2 cases: residuals that are equal up to rounding (10 studies with repeated yi and vi; rma(mods = ~ x), k = 3) are ordered by their last bits, so the theoretical quantiles x differ between R (-1.0005 at element 2) and the port (-0.3755); y matches. (2) label = \"out\": R switches the envelope on (simulated with random numbers, not ported); the polygon differs by 4.6 percent at its first point.",
       SRC, note = NOTE_PLOTS),
    Ev("plot_infl_fresh", "plot.infl.rma.uni", ["plot_infl"], String[],
       "16 (fresh R 5.3-4 calls; 2 of them are R errors); " * TOLTXT,
       "16 of 16 matched (fresh run): 14 of 14 value cases within tolerance; 2 of 2 R errors reproduced with R's exact message.",
       "none",
       SRC, note = NOTE_PLOTS),
    Ev("cumul_forest_fresh", "forest.cumul.rma (cumulative forest plot)", ["forest_cumul_trace"], String[],
       "15 (fresh R 5.3-4 calls: cumul() then forest(); 2 of them are R errors); " * TOLTXT,
       "15 of 15 matched (fresh run): 13 of 13 value cases within tolerance; 2 of 2 R errors reproduced with R's exact message.",
       "none",
       SRC, note = NOTE_PLOTS),
    Ev("regplot_fresh", "regplot", ["regplot"], String[],
       "24 (fresh R 5.3-4 calls; 4 of them are R errors); " * TOLTXT,
       "23 of 24 matched (fresh run): 19 of 20 value cases within tolerance; 4 of 4 R errors reproduced with R's exact message.",
       "1 case. rma(mods = ~ ablat + year) with mod = \"ablat\", pi = TRUE (year uncentred, ill-conditioned): prediction-band polygon y, element 1569: R -0.0564119291333809, port -0.05641192907557446 (absolute 5.8e-11, relative 1.02e-9, just above rtol 1e-9).",
       SRC, note = NOTE_PLOTS),
]
