# Live R (4.6.0, metafor 5.3-4): ranef() of an rma.mv fit with method = "FE" (no random effects), dat.konstantopoulos2011.
suppressMessages(library(metafor))
cat("metafor", as.character(packageVersion("metafor")), "\n")
dat <- dat.konstantopoulos2011
fit <- rma.mv(yi, vi, data = dat, method = "FE")
r <- ranef(fit)
cat("is.null(ranef(fit)):", is.null(r), "\n")
cat("sigma2:", fit$sigma2, " withS:", fit$withS, "\n")
cat("rma.mv fit has no random-effects term, so ranef.rma.mv builds nothing and returns its initial NULL\n")
