# Lane jl-p100-profile2-20dec: profile() items left "Not covered" by profile_fits_fresh

Written 20 Dec 2026 BEFORE either side was run. The case list and the tolerances below are not changed after the first run.

Goal: the record profile_fits_fresh (50 of 50) says "Not covered: plot output, parallel, the profile of rma.mv beyond one run each."
Measure those three items against live R metafor 5.3-4 with identical inputs on both sides.

## Harness

A copy of the fits comparison (planning/w5/jl-fits-j24: make-jl-fits.R, run-jl-fits.jl; sha256 in SOURCES.sha256). Data sets, model list,
fit construction, the flattening of R results, the element comparison and the tolerances are those of that comparison, unchanged:
- every profile() number: relative 1e-6 plus absolute 1e-8 ("opt"); strings, logicals, dimensions, NA positions, printed text, error text exact
  (white space normalised for error text).
Changes, all made before any run:
1. The case section is replaced by the cases listed below (the data sets and models are not changed; all models are fitted on both sides as before).
2. Output files: oracle-profile2.json, results-profile2.json; the Julia source is the scratch clone of jl-p100-merge2-20dec (5537ed1a).
3. A new case kind `profile_plot` (plot output). R: the metafor method profile.<class>(x, <args>, progbar = FALSE, plot = TRUE, <plot args>) is run
   inside the traced environment of the plot comparisons (trace-lib.R, an unchanged copy from planning/w5/jl-w2-plot-data-thin-r2-fix1-j24) on a
   null pdf device. R's profile() draws with `if (plot) plot(sav, ...)`, so the trace holds every graphics call of plot.profile.rma on the returned
   object (coordinates, limits, labels, par("usr") after plot()). The returned object is flattened and compared as in the profile cases.
   Julia: the port's profile() does not draw (its `plot` argument is accepted and ignored; the drawing is plot_profile()), so the Julia side is
   `p = profile(x; <args>)` and `plot_profile(p; <plot args>)` with a Recorder; the trace is compared with compare.jl of the plot comparisons
   (unchanged copy, compare-trace.jl), kind B tolerance (relative 1e-6 plus absolute 1e-8, the same numbers as "opt"), and the returned object
   is compared with the fits harness's element comparison.
   What this measures: that the port's drawing of a profile equals R's drawing from profile(..., plot = TRUE). It does NOT show that the port's
   profile(plot = true) draws: it does not.
4. Parallel: R runs the arguments parallel / ncpus as given (snow starts a PSOCK cluster of 2 R workers, multicore forks 2); the port receives the
   same arguments (it accepts them and computes serially). `cl` (a cluster object) is not run: it cannot be passed identically.

## Cases (fixed)

Plot output (profile_plot; R plot args in brackets):
U_REML/pplot (steps 8); U_REML/pplot-cline (steps 8; cline = TRUE); U_REML/pplot-norefline (steps 8; refline = FALSE);
U_REML/pplot-labels (steps 8; xlab "tau2", ylab "LL", main "Profile"); U_REML/pplot-xlim (steps 10, xlim 0 to 0.8); U_ML/pplot (steps 8);
U_m_REML/pplot (steps 8); V_nest/pplot (steps 4, both components); V_nest/pplot-cline (steps 4; cline = TRUE); V_nest/pplot-s2 (sigma2 = 2, steps 6);
V_bk_CS/pplot (steps 4, tau2 and rho); V_bk_UN/pplot-rho (rho = 1, steps 6); L_re/pplot (steps 6); S_step05/pplot (steps 4, tau2 and delta);
S_step05/pplot-delta (delta = 1, steps 6).

Parallel (profile, steps 8 unless stated):
U_REML/profile-par-snow2 (snow, 2); U_REML/profile-par-mc2 (multicore, 2); U_REML/profile-par-no-ncpus2 (no, 2: R switches to snow);
U_REML/profile-par-snow1 (snow, 1: R switches to no); U_REML/profile-par-mc0 (multicore, 0: R error); U_REML/profile-par-bad (parallel "foo": R error);
U_m_REML/profile-par-snow2; V_nest/profile-par-snow2-s1 (sigma2 = 1); V_nest/profile-par-mc2 (both components); V_nest/profile-par-mc0 (multicore, 0);
V_bk_CS/profile-par-snow2 (steps 6, tau2 and rho); L_re/profile-par-snow2; L_re/profile-par-mc2; S_step05/profile-par-snow2 (steps 6);
S_step05/profile-par-mc2-delta (delta = 1, steps 6).

rma.mv profiles (profile, steps 6 unless stated):
V_nest_ml/profile-s1; V_nest_ml/profile-s2; V_nest_ml/profile-s3 (R error); V_nest_mods/profile-s1; V_nest_mods/profile-s2; V_cross/profile-s1;
V_cross/profile-s2; V_cross_ml/profile (all); V_obs/profile (all); V_bk_UN/profile-tau2-2; V_bk_UN/profile (all); V_bk_UN/profile-rho-xlim
(rho = 1, xlim -0.5 to 0.9); V_bk_CS/profile-tau2; V_bk_CS/profile-rho; V_bk_HCS/profile-tau2-1; V_bk_HCS/profile-tau2-2; V_bk_HCS/profile-rho;
V_bk_ml_UN/profile (all); V_bk_ml_CS/profile-rho; V_bk_ml_HCS/profile-tau2-2; V_bk_AR/profile (all); V_bk_HAR/profile (all); V_bk_two/profile (all);
V_bk_cs_rho/profile (all: rho fixed in the fit); V_bk_cs_rho/profile-rho (rho = 1); V_fixsig/profile (all); V_nest/profile-s1-xlim
(sigma2 = 1, xlim 0 to 0.5); V_slope/profile (all); V_nest/profile-print-s2 (print of profile(sigma2 = 2, steps 6)).

Not covered by this lane: gamma2 and phi (no fit with two inner | outer terms is in the model list), the `cl` argument, pixels and fonts,
other systems than macOS arm64.

## SPEC change 1 (20 Dec 2026, after the first complete runs, NOT blind)

The coordinator asked for the two port faults found by this lane to be fixed (clone commits 9f2a5236 ncpus check, 53a8b936
profile(plot = true) draws as R). With the port's profile() now drawing, the Julia side of a profile_plot case is the same call as R's:
`profile(x; <args>, plot = true, <plot args>, rec = Recorder())`, and its recorded calls are compared (before: plot_profile(profile(x))).
Cases, R oracle, tolerances and comparison code are unchanged. The runs before the fixes are kept in prefix/.
