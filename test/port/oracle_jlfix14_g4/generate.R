# Run from the repository root with pinned R metafor 5.3-4.
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4")
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
raw <- jsonlite::fromJSON("test/port/oracle_jlfix14/oracle-jlfix14.json")
d <- as.data.frame(raw$data2$bc)
fit <- rma.mv(yi, vi, random = ~ablat + year | grp, struct = "SPEXP", data = d)
reference <- list(tau2 = fit$tau2, rho = fit$rho, beta = as.numeric(fit$beta),
                  se = fit$se, logLik = as.numeric(logLik(fit)))
writeLines(jsonlite::toJSON(reference, auto_unbox = TRUE, digits = NA), args[[1]])
