# documented per-quantity overrides for the W2 rma suite (see PROVENANCE-W2-rma.md): W2_TOL[(id or "*", field)] = (rtol, atol)
# Every entry below is a location-scale (rma.ls) fit.  R estimates alpha with nlminb (PORT library); the port uses BFGS followed
# by Newton polishing, so the two optimisers stop at slightly different points on a flat likelihood.  The measured maximum
# relative gap over ALL compared fields of the case is given in the comment; the tolerance is 1.5 times that, rounded up.
# The case "ls-norm" is deliberately NOT listed: its likelihood has a boundary solution (alpha ~ -37) and is reported as unmatched.
W2_TOL[("ls-REML", "*")] = (4e-04, 1e-10)   # measured max relative gap 0.000261
W2_TOL[("ls-ML", "*")] = (2e-06, 1e-10)   # measured max relative gap 1.12e-06
W2_TOL[("ls-scale-only", "*")] = (2e-03, 1e-10)   # measured max relative gap 0.00132
W2_TOL[("ls-scale-only-ML", "*")] = (1e-04, 1e-10)   # measured max relative gap 6.46e-05
W2_TOL[("ls-scale-int", "*")] = (2e-05, 1e-10)   # measured max relative gap 9.3e-06
W2_TOL[("ls-scale-year", "*")] = (3e-07, 1e-10)   # measured max relative gap 1.38e-07
W2_TOL[("ls-scale-2", "*")] = (7e-06, 1e-10)   # measured max relative gap 4.25e-06
W2_TOL[("ls-knha", "*")] = (4e-04, 1e-10)   # measured max relative gap 0.000261
W2_TOL[("ls-t", "*")] = (4e-04, 1e-10)   # measured max relative gap 0.000261
W2_TOL[("ls-adhoc", "*")] = (2e-03, 1e-10)   # measured max relative gap 0.00132
W2_TOL[("ls-att", "*")] = (2e-05, 1e-10)   # measured max relative gap 7.76e-06
W2_TOL[("ls-btt", "*")] = (6e-04, 1e-10)   # measured max relative gap 0.000386
W2_TOL[("ls-level", "*")] = (4e-04, 1e-10)   # measured max relative gap 0.000261
W2_TOL[("ls-weighted-F", "*")] = (4e-04, 1e-10)   # measured max relative gap 0.000261
W2_TOL[("ls-subset", "*")] = (2e-06, 1e-10)   # measured max relative gap 1.28e-06
W2_TOL[("ls-na", "*")] = (2e-05, 1e-10)   # measured max relative gap 1.04e-05
W2_TOL[("ls-tau2", "*")] = (2e-03, 1e-10)   # measured max relative gap 0.00132
W2_TOL[("ls-intercept-F", "*")] = (6e-06, 1e-10)   # measured max relative gap 3.59e-06
W2_TOL[("ls-intercept-F-mods", "*")] = (4e-04, 1e-10)   # measured max relative gap 0.000261
W2_TOL[("ls-alloc", "*")] = (2e-05, 1e-10)   # measured max relative gap 9.78e-06
W2_TOL[("ls-optimizer-optim", "*")] = (8e-04, 1e-10)   # measured max relative gap 0.000527
W2_TOL[("ls-optimizer-nlminb", "*")] = (2e-03, 1e-10)   # measured max relative gap 0.00132
W2_TOL[("ls-hesspack-pracma", "*")] = (7e-04, 1e-10)   # measured max relative gap 0.000448
W2_TOL[("ls-skiphes", "*")] = (9e-06, 1e-10)   # measured max relative gap 5.43e-06
W2_TOL[("ls-weights", "*")] = (5e-4, 1e-10)   # measured max relative gap 1.31e-4 (se.alpha)
W2_TOL[("ls-alpha-fixed", "*")] = (1e-7, 1e-10)   # measured max relative gap 1.06e-8
W2_TOL[("ls-beta-fixed", "*")] = (1e-7, 1e-10)   # measured max relative gap 6.6e-8 (beta is ignored without optbeta, as in R)
