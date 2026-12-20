# anova of more than two models: case design (written BEFORE the Julia side was run; 19 December 2026)

Aim: the fits record `rma_uni_methods_fresh` says "Not covered: ... anova of more than two models ...". An earlier comparison
left the item out as not designable. It is designable: R's `anova.rma(object, object2, btt, X, att, Z, rhs, adjust, digits,
refit = FALSE, ...)` binds every further model given by position to the next formal argument, and what R then does is
defined by its source (metafor 5.3-4, R/anova.rma.r) and can be measured:
- third (btt), fourth (X), seventh (rhs): not used when `object2` is given; the result is the comparison of the first two models;
- fifth (att), sixth (Z): R stops unless the first model is a location-scale model;
- eighth (adjust): R stops (not a p.adjust method);
- ninth (digits): whatever R does (measured);
- a further model given BY NAME (`btt = m`) with two models: as the third by position.

Oracle: live R 4.6.0, metafor 5.3-4, macOS arm64. Julia side: the committed tree of this comparison. Same data on both sides
(dat.bcg log risk ratios; yi and vi are handed to Julia as R's own doubles, 17 significant digits, read from the oracle file).

Cases (fixed now):
A. Three models, rma.uni, ML fits m0 (~ 1), m1 (~ ablat), m2 (~ ablat + year): all six orders of (m0, m1, m2). 6 cases.
B. Three models, rma.uni: REML fits (R warns, the warning text is compared), REML fits with refit = TRUE, FE fits
   (method = "FE"), DL fits (R warns "LRTs should be based on ML/REML estimation."), mixed methods ML, ML, REML third
   (third not used), test = "Wald" with three ML models. 6 cases.
C. Four models (the fourth binds to X): ML m0, m1, m2, m2 and REML with refit = TRUE. 2 cases.
D. Five, six and eight models, rma.uni ML: R stops; the error text is compared. 3 cases.
E. Three and four models of other classes: rma.mv (ML, ~ 1 | trial; three models, and three models in reverse order),
   location-scale (ML; scale ~ 1 against scale ~ ablat against scale ~ ablat + year; three, five, six, seven models: att and Z
   are allowed for a location-scale first model; eight models: R stops). 7 cases.
F. Third object that is not of the same class (rma.uni, rma.uni, rma.mv): not used, result as two models. 1 case.
G. `anova(m0, m1, btt = m2)` by name: as three models. 1 case.
H. Nine models (digits): what R does, error text or result. 1 case.
I. Same models twice among the first two (m1, m1, m2): R stops ("Models have the same number of parameters."). 1 case.
J. Printed output of case A (m0, m1, m2) and of the REML refit case: the lines of print(anova(...)). 2 cases.

Compared for a result: type, test, fit.stats.f and fit.stats.r (five numbers each), parms.f, parms.r, LRT, pval, QE.f, QE.r,
tau2.f, tau2.r, R2, method; for test = "Wald" the elements QM, QMdf, QMp, btt, m; the warning texts (set, white space collapsed).
For an R error: the error text, exact after collapsing white space. Printed cases: every line exact after stripping trailing blanks.
Tolerance (fixed now): numbers rtol 1e-8 (plus atol 1e-10), NA/NaN told apart; integers, names and texts exact (rtol 0 and atol 0).
A case passes only if every element passes. Negative control: the oracle with one number changed in the fourth significant
digit and with one error text changed must fail.
