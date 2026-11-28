# PROVENANCE W4 bias (Python and Julia)

Ground truth: R metafor 5.3-4 at commit 0031b3e, oracle planning/w4/oracle-w4-bias.json (603 cases, 51 recorded R errors, inputs stored in the JSON).
Default tolerance rtol 1e-10, atol 1e-13. Overrides (all measured, none widened silently):

| Case prefix | Override | Measured gap | Cause |
|---|---|---|---|
| vif-ls | rtol 1e-4 | 1e-7 to 3e-5 | pilot rma.ls fit differs from R |
| vif-mv | rtol 1e-6 | up to about 1e-6 | pilot rma.mv fit differs from R |
| vif-bcg2DL-table (table_est only) | rtol 1e-9 | 2.9e-10 | pilot rma_uni DL with moderators beta gap |
| ht-k2 | rtol 0.1 | about 4 percent | hettest with k=2: REML score/Wald information matrix is ill-conditioned |

Skipped on purpose: bootstrap p-values for hettest on rma.mh / rma.peto (R run unseeded). vif(sim) and vif(reestimate) on rma.mv are not ported.
fsn General filler values are a deterministic scaled vector (likelihood invariant) instead of rnorm.
