# SPDX-License-Identifier: GPL-2.0-only
# Usage: Rscript --vanilla generate.R path/to/oracle-s4s7.json > reference.json
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3-4")
oracle <- jsonlite::fromJSON(commandArgs(TRUE)[[1L]])
model <- rma(yi = oracle$yi, vi = oracle$vi, method = "ML",
             control = list(threshold = 1e-12, maxiter = 1000))
fit <- selmodel(model, type = "logistic")
cat(sprintf('{"se": %.17g, "se.delta": %.17g}\n', fit$se, fit$se.delta))
