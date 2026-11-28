# PROVENANCE, W5: vcalc (extended) and matreg (new), Julia

Ground truth: real R metafor 5.3.4, oracles `planning/w5/oracle-w5-vcalc.json` (32 cases) and `oracle-w5-matreg.json` (23 cases).

## vcalc (src/port/vcalc.jl)
Added to the S3 pilot: matrix and list forms of `rho` (a NamedTuple `(mat=, names=)` stands for an R matrix with dimnames; a Vector of
two such elements is R's list), `nearpd=true` (`_vc_nearpd_corr`, a port of the algorithm of Matrix::nearPD(corr=TRUE), written from the
algorithm), `sparse=true` (accepted; values equal R's, return type is a dense Matrix{Float64}).
Result: 32 of 32 oracle cases match R at rtol 1e-10 (error cases: R and the port both raise).

## matreg (src/port/w5_matreg.jl, new; included into module MetaforPort by the lead)
n branch (t, F, ML/REML fit statistics), V branch (z, QM), cov, means, ztor, nearpd, level, y/x by index, name or formula;
accessors `matreg_coef`, `matreg_vcov`, `matreg_sigma`, `logLik`, `matreg_AIC`, `matreg_BIC`.
Result: 23 of 23 oracle cases match R at rtol 1e-10. NOT ported, NOT VERIFIED: print/summary text, confint, predict.
