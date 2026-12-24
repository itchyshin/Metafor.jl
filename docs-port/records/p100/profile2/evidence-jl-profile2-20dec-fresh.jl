# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence record: profile() plot output, the parallel / ncpus arguments and profiles of rma.mv fits component by component (lane jl-p100-profile2, 20 Dec 2026).
# In the format of docs-port/evidence.jl (struct Ev). Figures from results-profile2.json in this folder (oracle-profile2.json against the port at local commit 53a8b936).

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
    Ev("profile_plot_parallel_mv_fresh", "profile(): plot output, parallel and ncpus, and profiles of rma.mv fits one variance component at a time",
       ["profile"], String[],
       "59 (live R 4.6.0, metafor 5.3-4, fits of the fits comparison with identical inputs on both sides (data written with 17 significant digits): 15 cases of profile(..., plot = TRUE) on rma.uni, rma.mv, rma.ls and selmodel fits with the graphics calls of the drawing (coordinates, limits, labels) and the returned object, with cline, refline, xlab, ylab, main and xlim; 15 cases of the arguments parallel and ncpus (snow and multicore with 2 workers, R's switch from no to snow and from snow to no, ncpus = 0 and an unknown parallel value as R errors) on rma.uni, rma.mv, rma.ls and selmodel fits; 29 profiles of 15 rma.mv fits (nested, crossed, observation level, ML, moderators, struct CS, HCS, UN, AR, HAR, two inner terms, fixed sigma2 or rho, random slopes) by sigma2, tau2 or rho one at a time and all at once, with xlim and one printed profile; 8 of the 59 are R errors); rtol 1e-6 (plus atol 1e-8) for every numeric element and every number of the graphics calls",
       "59 of 59 matched (fresh run of 2026-12-20, identical inputs both sides). 3560 of 3560 numeric values within the tolerance (largest relative gap 1.9e-07); 74 of 74 text elements and the one printed profile exact; 14 drawings of 77 graphics calls (716 numbers, 60 strings) equal to R's within the tolerance (largest relative gap 1.6e-09). 8 of 8 R errors are also errors in the port, 8 with R's exact message.",
       "none",
       "fresh run of 2026-12-20 (R 4.6.0, metafor 5.3-4, macOS arm64 with the default paths; Julia local commit 53a8b936): docs-port/records/p100/profile2/results-profile2.json",
       "New comparison of 20 December 2026 for the three items the record profile_fits_fresh left not covered (plot output, parallel, the profile of rma.mv beyond one run each). The case list and tolerances (SPEC.md) were written before either side was run and were not changed. The first complete run matched 53 of 59 and found two faults of the port: a REML profile with several components was drawn with the y-axis label \"Log-Likelihood\" where R draws \"Restricted Log-Likelihood\" (4 plot cases), and ncpus = 0 with parallel = \"multicore\" ran where R stops with \"Argument 'ncpus' must be >= 1.\" (2 parallel cases). Both were fixed in the port (local commits 9f2a5236 and 53a8b936, with the test runtests_p100_profile_plot_ncpus.jl against live R) and the Julia side was rerun on all 59 cases; this record holds that rerun, so it is NOT blind. With the fix the port's profile(plot = true) draws as R's profile(..., plot = TRUE), so the Julia side of a plot case is the same call as R's (SPEC change 1; before the fix the Julia side was plot_profile(profile(x))). Two repairs of the harness are recorded in REPAIRS.md: R's per-component drawing escaped the trace (repaired before any Julia run) and the copied oracle writer wrote 15 significant digits (repaired after the first Julia run). The results before the fixes are kept (results-profile2-before-fixes.json). The port runs the fits serially: parallel and ncpus are checked as R checks them and give R's numbers, not R's speed. Not covered: the cl argument, gamma2 and phi of rma.mv, pixels and fonts, systems other than macOS arm64."),
]
