# SPDX-License-Identifier: GPL-2.0-only
# On arm64 macOS with pinned R metafor 5.3-4:
# Rscript generate.R /path/to/oracle-w5-mv.json
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4")
oracle <- jsonlite::fromJSON(commandArgs(trailingOnly = TRUE)[[1]], simplifyVector = FALSE)

matrix_rows <- function(value) {
    if (!is.null(value)) lapply(seq_len(nrow(value)), function(i) unname(value[i, ]))
}

summarize_fit <- function(fit) {
    fields <- c("beta", "se", "QM", "zval", "pval", "ci.lb", "ci.ub", "QE", "QEp",
                "QMp", "sigma2", "tau2", "rho", "gamma2", "phi", "s.nlevels",
                "g.nlevels", "h.nlevels")
    c(lapply(fit[fields], as.numeric),
      list(ll = as.numeric(logLik(fit)), fit = lapply(fit$fit.stats, as.numeric),
           vb = matrix_rows(fit$vb), G = matrix_rows(fit$G), H = matrix_rows(fit$H)))
}

targets <- Filter(function(case) case$id %in% c("two-UN-HCS", "sp-SPEXP-2groups"), oracle$cases)
stopifnot(length(targets) == 2L)
references <- lapply(targets, function(case) {
    spec <- case$spec
    inputs <- oracle$datasets[[spec$data]]$cols
    data <- as.data.frame(lapply(inputs, unlist))
    args <- list(yi = data[[spec$yi]], V = data[[spec$V]], data = data,
                 random = lapply(spec$random, as.formula), struct = unlist(spec$struct),
                 method = case$method)
    fixed <- list(tau2 = unlist(case$tau2), rho = unlist(case$rho))
    if (case$withH) fixed <- c(fixed, list(gamma2 = unlist(case$gamma2), phi = unlist(case$phi)))
    list(id = case$id, spec = spec, inputs = inputs, parameters = fixed,
         fixed = summarize_fit(do.call(rma.mv, c(args, fixed))),
         free = summarize_fit(do.call(rma.mv, args)))
})
jsonlite::write_json(references, "reference.json", digits = NA, auto_unbox = TRUE, pretty = TRUE)
