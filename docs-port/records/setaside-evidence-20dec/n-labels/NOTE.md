# Lane jl-n-labels (20 Dec 2026): update, update_rma, as_data_frame_list_confint

Published docs: bc7f90fe. `tools/label_report.py` on the merge F `labels-summary.json` with the merged wires
(`planning/w5/julia-merge-e-19dec/scripts/merge_wires_e.py`, 190 removed/retired) exits 0: all three names are exempt,
every unmatched case wired. With the pinned wires alone (no merge) all three are flagged, among 21 names (23 record lines).
No label, wire, record, oracle, tolerance or test was changed.

## Checked against live R (metafor 5.3-4, Rlib-5.3-4)

- **update / update_rma, 9 cases MH_bcgna-* and PE_bcgna-* (R2)**. Record `update_allclasses_fresh`
  (`compare-details.json`): the only failing items are `X` and `X.dim` (port 12 or 3 rows, R 13 or 4). Live R:
  an `rma.mh` fit of dat.bcg with one NA has no field `X` (`"X" %in% names(x)` FALSE, k = 12, k.f = 13);
  `x$X` partially matches `X.f`, 13 rows. `model.matrix.rma` reads `object$X` under na.omit, so R's own
  user-visible result has 13 rows for a 12-study fit. The R2 reading holds. Precise wording: the R fault is in
  `$` partial matching as used by `model.matrix.rma`; `update.rma` itself does not touch `X`.
- **update / update_rma, U_bcg_m1_DL-formula_plus_year (noise)**: one item, r.beta[0], gap 1.49e-10, R moves
  9.0 times the gap (verdicts.tsv). Holds.
- **update / update_rma, G_bcg_CMEL-level90 (R2, owner ruling of 17 Dec 2026)**: not rechecked here.
- **update, update.rma::evaluate (R5)**: not rechecked here.
- **as_data_frame_list_confint, adf/CI_Sbeta (R1)**: live R gives NA for the upper bound of delta.2 at seed 0
  (confirmed). R1's text counts "R's own result turns NA" and says the evidence file gives R's value for each
  seed; the cited file (`records/evidence-14dec/jl-list-coercions-13dec/evidence-list-coercions.tsv`) gives only
  a summary and its own verdict column reads "NOT FOUND (NA vs number)". This gap in the evidence is filled by
  `ci-sbeta-seeds.R` / `ci-sbeta-seeds.tsv` here (seeds 0..20, R's value per seed): seed 0 NA; NA in 5 of 20 jittered seeds; finite values 3.713784 to 3.775500. This reproduces the 13 Dec summary; the port value 3.718245304914122 lies inside. R1 holds.

## Not covered

- The record `update_allclasses_fresh` counts 11 cases where R and the port both stop as matched
  (outcome PASS, r_error and port_error both true); error texts are not compared there.
- No Julia rerun; the update records are from the j24 lane, not rerun on bc7f90fe.
- The pinned wire's evidence path for CI_Sbeta is unchanged (pinned file); this note is not wired.
