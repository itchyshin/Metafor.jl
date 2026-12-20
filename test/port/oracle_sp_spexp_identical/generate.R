# SPDX-License-Identifier: GPL-2.0-only
# Run from this fixture directory on arm64 macOS using pinned R metafor 5.3-4.
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4")
data <- read.csv("input.csv")
parameters <- lapply(strsplit(readLines("fixed.csv"), ",", fixed = TRUE), function(row) {
    setNames(list(as.numeric(row[-1])), row[1])
})
base <- list(yi = data$yi, V = data$vi, data = data, random = ~px + py | g2,
             struct = "SPEXP")
fields <- c("beta", "se", "QM", "tau2", "rho", "vb")
for (mode in c("fixed", "free")) {
    fit <- do.call(rma.mv, c(base, if (mode == "fixed") unlist(parameters, recursive = FALSE)))
    values <- c(fit[fields], list(ll = as.numeric(logLik(fit))))
    lines <- vapply(names(values), function(name) {
        paste(c(name, sprintf("%.17g", as.numeric(values[[name]]))), collapse = ",")
    }, character(1))
    writeLines(lines, paste0("expected-", mode, ".csv"))
}
