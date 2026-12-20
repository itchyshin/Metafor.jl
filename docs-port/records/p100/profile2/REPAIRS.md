# Repairs (lane jl-p100-profile2-20dec)

1. 20 Dec 2026, after the first R run, BEFORE any Julia run (no Julia result existed). The first R run recorded no graphics call for the
   profile_plot cases with several components (V_nest/pplot, V_nest/pplot-cline, V_bk_CS/pplot, L_re/pplot, S_step05/pplot: trace 0 calls;
   the single-component cases recorded 2 to 5 calls). Cause: with several components profile.rma.mv, profile.rma.ls and profile.rma.uni.selmodel
   draw by calling str2lang("metafor::profile.<class>") once per component with plot = TRUE, and that call leaves the traced environment of
   trace-lib.R. Repair (make-profile2.R, after mk_env()): in the traced copies of those three functions only, that one call is replaced by the
   traced copy itself (the count of replaced calls per function is written to make-profile2.err.log: one per kind of component). Nothing else changed: no case, no tolerance, no comparison code. The first oracle is
   kept as oracle-profile2.run1-before-repair.json (log make-profile2.run1.log).

2. 20 Dec 2026, AFTER the first Julia run (not blind). The copied oracle writer used toJSON(digits = NA), which writes 15 significant digits,
   so the port read rounded data while R fitted its own doubles: the inputs were not identical. Found when the stored fits case L_re/profile,
   rerun on this tree with the stored 15-digit oracle of jl-fits-j24 (diag-stored/), failed the same way (alpha[5] relative 6.0e-6), while the
   rerun of 20 Dec 2026 (records/p100/rerun/fits) matched it: that rerun used the 17-digit variant of the oracle
   (julia-rmals-s1-16dec/records/fits-s2/oracle-jl-fits-exactin.json). Repair: digits = I(17) in the writer of make-profile2.R. No case,
   tolerance or comparison code changed. The first complete run is kept with the prefix run2-15digit. (oracle, results, logs).
