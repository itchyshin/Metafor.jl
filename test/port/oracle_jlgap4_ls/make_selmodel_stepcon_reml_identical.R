# SPDX-License-Identifier: GPL-2.0-only
# Run from this directory with R metafor 5.3-4 and Rsolnp 2.0.1 on arm64 macOS.
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4", packageVersion("Rsolnp") == "2.0.1")
archive <- jsonlite::fromJSON("selmodel_stepcon_reml.json", simplifyVector = FALSE)
id <- "miss-perturbed1"
input <- Filter(function(case) case$id == id, archive$cases)[[1]]
base <- rma(unlist(input$yi), unlist(input$vi), method = "REML")
fit <- selmodel(base, type = "stepcon", steps = 0.1)
reference <- list(id = id, yi = input$yi, vi = input$vi, ll = as.numeric(logLik(fit)),
                  LRT.tau2 = fit$LRT.tau2, LRTp.tau2 = fit$LRTp.tau2)
jsonlite::write_json(reference, "selmodel_stepcon_reml_identical.json", auto_unbox = TRUE,
                     digits = I(17), pretty = TRUE)
