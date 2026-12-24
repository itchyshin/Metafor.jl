# SPDX-License-Identifier: GPL-2.0-only
# Run on arm64 macOS with pinned R metafor 5.3-4:
# Rscript generate.R /path/to/oracle-w4-selmodel.json
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4", packageVersion("Rsolnp") == "2.0.1")
archive <- jsonlite::fromJSON(commandArgs(trailingOnly = TRUE)[[1]], simplifyVector = FALSE)
inputs <- archive$inputs$hack[c("yi", "vi")]
spec <- archive$models$hack_ML
stopifnot(spec$data == "hack", spec$method == "ML", spec$weighted, !length(spec$mods),
          !length(spec$tau2), !length(spec$weights), spec$level == 95)
fit <- rma(unlist(inputs$yi), unlist(inputs$vi), method = spec$method,
           level = spec$level, weighted = spec$weighted,
           control = list(threshold = 1e-12, maxiter = 1000))
ids <- c("hack/negexp/less", "hack/negexp1/less", "hack/halfnorm2/two.sided", "hack/stepcon/default")
cases <- Filter(function(case) case$id %in% ids, archive$cases)
result <- lapply(cases, function(case) {
    stopifnot(case$model == "hack_ML")
    args <- lapply(case$args, unlist)
    model <- do.call(selmodel, c(list(fit), args))
    fields <- if (case$id == "hack/stepcon/default") setdiff(names(model), "time") else
        intersect(names(case$result), names(model))
    numeric <- lapply(fields, function(field) {
        value <- model[[field]]
        if (field == "fit.stats") return(as.numeric(value[, "ML"]))
        if (field == "precis") return(as.numeric(value))
        if (is.numeric(value) || is.logical(value)) return(as.numeric(value))
        NULL
    })
    names(numeric) <- fields
    numeric <- Filter(Negate(is.null), numeric)
    list(id = case$id, args = case$args, model = case$model, numeric = numeric)
})
jsonlite::write_json(list(inputs = inputs, spec = spec, cases = result),
                     "selmodel-identical.json", auto_unbox = TRUE, digits = I(17),
                     na = "string", pretty = TRUE)
