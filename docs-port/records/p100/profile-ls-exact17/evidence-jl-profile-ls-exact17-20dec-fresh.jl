# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence record: the 5 profile.rma.ls cases of the argument sweep rerun with identical inputs on both sides (lane jl-p100-profile2, 20 Dec 2026).
# In the format of docs-port/evidence.jl (struct Ev). Figures from results-jl-argsweep.json and rows-jl-argsweep.tsv in this folder.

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
    Ev("profile_ls_identical_inputs_fresh", "profile() of a location-scale fit: the argument-sweep cases of profile.rma.ls with identical inputs on both sides",
       ["profile"], String[],
       "5 (the stored R results of the argument sweep, R 4.6.0 with metafor 5.3-4, unchanged: profile(uLS, alpha = 2, steps = 4, progbar = FALSE, plot = FALSE) on rma.uni(yi, vi, scale = ~ ablat) of the BCG risk ratios, and the same call with xlim, lltol = 1e-6, parallel = \"snow\" and parallel = \"snow\", ncpus = 2; 12 argument rows, 9 judged); the port reads R's own doubles of yi, vi and sei (17 significant digits, checked against R's hexadecimal); kind B rtol 1e-6 (plus atol 1e-8) for every number, printed text equal after trailing blanks, as in the sweep",
       "5 of 5 matched (rerun of 2026-12-20, identical inputs both sides). 9 of 9 judged argument rows match (fitted, alpha, xlim, steps, lltol, progbar, parallel, ncpus, plot); 3 rows not judged as in the sweep (ylim, cl, ...). Largest gap 3.8e-15; printed text equal in all 5 cases.",
       "none",
       "rerun of 2026-12-20 (Julia side on macOS arm64 with the default paths, local commit 4b54a14b; R results of the argument sweep unchanged): docs-port/records/p100/profile-ls-exact17/results-jl-argsweep.json",
       "New comparison of 20 December 2026. Why: the record argsweep_profile_fresh has 8 rows of profile.rma.ls that differ from R (alpha[1] -0.180920 against R -0.180995) and classifies them as R numerical noise. Their cause is the inputs: R ran on its own escalc() doubles and the port read them from the sweep's data file, which holds 15 significant digits (72 of the 78 values of yi, vi and sei differ in the last digits); R given the port's 15-digit values returns the port's values. Here only the port's input file changes (data-jl-argsweep-exact17.json, R's own doubles); the R results, the cases, the runner and the comparison script and its tolerances are those of the sweep (SPEC.md, written before the run). All 5 cases and the 8 rows match. This record supersedes those 8 rows of argsweep_profile_fresh (docs-port/evidence_fresh.jl, NC_SUPERSEDE_20DEC_ROWS); that record file is not edited."),
]
