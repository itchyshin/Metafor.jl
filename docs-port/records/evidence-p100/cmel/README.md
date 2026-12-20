# B2 evidence (lane J3, 20 Dec 2026): the two CM.EL fits GL_tzero_cmel and GL_niel_cmel

Measurement only. Nothing is wired: no generator, check list, record, oracle, noise entry, tolerance or test was changed.
Port: Metafor.jl `jl-merge-g2-20dec` 5fedd0e0 (`port-cmel.jl`, `port-cmel.tsv`). R 4.6.0, metafor 5.3-4 (Rlib-5.3-4), macOS arm64,
one BLAS thread. kind B = |port - R| <= 1e-8 + 1e-6 |R| (the record's rule, unchanged).
Fit: `rma.glmm(measure = "OR", model = "CM.EL", ai, bi, ci, di)`, default control (drop00 = TRUE removes one all-zero study in each).

## (a) GL_tzero_cmel: exact QE.Wld (`exact-tzero-qe.jl`, `exact-tzero-qe.tsv`)

The saturated fit is a sum of independent Fisher noncentral hypergeometric likelihoods, so its Hessian is diagonal in the
per-study log odds ratios with exact entries I_i = Var(X_i). R's Schur-complement Wald statistic then equals
sum I_i (theta_i - thetabar)^2 (checked against R's own (beta, gamma) form to 5e-74). Computed in 256-bit arithmetic.
Two of the five studies (0/25 vs 2/23 and 2/20 vs 0/20) have an infinite conditional MLE; their terms go to 0.

| quantity | value | port 0.11863611039 (rel gap) |
|---|---|---|
| **exact QE.Wld at the exact MLE (limit)** | **0.11863610410520509** | **5.3e-8 (kind B ok)** |
| exact QE.Wld at R's own end point (R stops at theta = -24.09 / +23.72) | 0.11863628288516784 | 1.5e-6 |
| R default (r = 16) | 0.11758833 | 8.9e-3 |
| R r = 4 / r = 6 / r = 8 | 0.16315517 / 0.11863600 / 0.11863628 | 0.27 / 9.0e-7 / 1.4e-6 |
| R pracma / calculus | 0.11858238 / 0.11903757 | 4.5e-4 / 3.4e-3 |
| exact QEp.Wld (limit, df 4) | 0.99830873372004 | 1.8e-10 |

The two boundary studies add 1.0e-7 to the statistic at R's end point; the rest of the 1.5e-6 is R's 5e-8 offset in the
finite log odds ratios. R's r = 8 equals the exact value at R's own point to 4e-8; R's default does not (0.9 %).
Every other tzero element of the port is within kind B of R's r = 6 (`cmel-tables.md`).

## (b) GL_niel_cmel: why the port's se is 1.03e-6 from R's accurate settings

1. **Not the end point.** The port's (beta, tau2) is R's default end point to 1.3e-11 / 1.0e-10. R's own code
   (`.dnchg`, `numDeriv::hessian`, r = 6) at the port's point gives se 0.351040858866, at R's point 0.351040858834 (`r-niel-recipe.log`).
2. **It is the integration tolerance inside R's Hessian.** R's ML objective integrates each study with `integrate(rel.tol = 1.2e-4)`.
   R's accurate Hessians (r = 6, 8, pracma, calculus) all differentiate that objective and agree with one another (0.35104086),
   but not with the same Hessian of a tightly integrated objective. R's own code at R's own end point with `rel.tol = 1e-12`:
   se 0.351040495841 (r = 6), 0.351040494596 (r = 8); the port 0.351040495870. **Every Hessian-derived element of the port is within
   kind B of R's own code with tight integration at R's own end point (worst 3.2e-9 at r = 6, 6.7e-8 at r = 8;
   `r-niel-tight-at-R-endpoint.csv`).** R's front door with `control = list(intCtrl = list(rel.tol = 1e-10 or 1e-12))` also gives
   se 0.3510403 (end point moves 1.2e-7; `r-niel-intctrl.log`).

### R4 spread table (`r-spread.R`, `r-niel-intctrl.R`, `table.py` -> `cmel-tables.md`)

R's front door from R's own start: optimiser {default nlminb, bobyqa tight (rhoend 1e-10), Nelder-Mead tight (reltol 1e-15)}
x Hessian {r = 16, r = 6, r = 8}; plus r = 4, pracma, calculus (lane jl-n-glmm) and tight integrate() runs.
Nelder-Mead tight is not a usable niel fit: beta moves 7.5e-4, tau2 1.4e-3, se 8.8e-5 / 0.063 / 0.015 (R warns
"unusually small" at r = 16). R4 test (spread > gap and port inside [min, max]) for the failing elements:

| element | gap to R default/r6 | set A: literal trio x {r6, r8} (includes the broken NM fit) | set B: default + bobyqa + tight integrate(), accurate Hessians |
|---|---|---|---|
| se, zval, ci.ub, vb, QM | 1.0e-6 to 2.1e-6 | met (trivially: NM widens the range) | met |
| ci.lb.tau2 | 1.24e-6 | not met (outside) | met |
| ci.ub.tau2 | 1.24e-6 | not met (outside) | **not met** (port 4.2319058 above max 4.2319049) |

So R4 as written does not clear niel in either reading. The evidence in (b) points to a cause R4 was not written for: the port
follows the 16 Dec ruling (accurate Hessian) one step further than R's accurate settings do, by also integrating accurately.
A port "end-point fix" (lane J5) would not help: the end point already agrees.

Rerun (from this folder): `Rscript r-endpoints.R; Rscript r-xqe.R; julia exact-tzero-qe.jl; Rscript r-spread.R;
Rscript r-niel-intctrl.R; Rscript r-niel-recipe.R; julia --project=<clone> port-cmel.jl <clone>; python3 table.py`
(R with `R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4`). Total R time about 7 min, port about 1 min.
