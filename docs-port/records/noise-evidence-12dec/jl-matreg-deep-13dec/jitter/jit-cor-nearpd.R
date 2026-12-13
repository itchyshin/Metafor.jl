# Jitter of R for case matreg/cor-nearpd (record matreg_fresh), after the port fix of this lane. Agreed protocol: relative 1e-12 U(-1,1) on every
# non-integer input (the off-diagonal entries of Rbad, kept symmetric; diagonal 1 and n = 100 are integers); seeds 1..20; seed 0 with rel 0 reproduces the oracle.
# jlib.R is a copy of ju-noise-names-12dec-c1/jlib.R (unchanged). Usage: Rscript jit-cor-nearpd.R <seed> <rel> <out.json>
source("jlib.R")
o <- fromJSON("../oracle-jl-matreg.json", simplifyVector = FALSE)$mats$Rbad
nm <- c("y","x1","x2","x3"); Rbad <- matrix(unlist(o$data), 4, dimnames = list(nm, nm))
Rj <- jitsym(Rbad)
r <- suppressMessages(suppressWarnings(matreg("y", c("x1","x2","x3"), R = Rj, n = 100, nearpd = TRUE)))
ci <- suppressWarnings(confint(r)); ci90 <- suppressWarnings(confint(r, level = 90))
save_out(list(tab = as.list(r$tab), vb = as.vector(r$vb), R2 = r$R2, R2adj = r$R2adj, F = r$F, Fp = r$Fp, sigma2.ml = r$sigma2.ml, sigma2.reml = r$sigma2.reml,
              deviance = r$deviance, fit.stats = as.list(as.data.frame(r$fit.stats)), coef = coef(r), confint = as.vector(ci$tab), confint90 = as.vector(ci90$tab),
              printtext = capture.output(print(r)), summarytext = suppressWarnings(capture.output(print(summary(r)))), confinttext = capture.output(print(ci))))
