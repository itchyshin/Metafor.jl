# SPDX-License-Identifier: GPL-2.0-only
# Run from this directory with the W2 generator helper and archived oracle paths.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
source(args[1])
stopifnot(packageVersion("metafor") == "5.3.4")
archive <- jsonlite::fromJSON(args[2], simplifyVector = FALSE)
ids <- c("ls-beta-fixed", "ls-optbeta", "ls-norm", "ls-optimizer-optim", "ls-randhet")
selected <- Filter(function(case) case$id %in% ids, archive$cases)
stopifnot(length(selected) == length(ids))
columns <- list(bcg = c("yi", "vi", "ablat"), norm = c("yi", "vi", "grp"))
inputs <- setNames(lapply(names(columns), function(key) archive$meta$data[[key]][columns[[key]]]), names(columns))
randhet <- Filter(function(case) case$id == "ls-randhet", selected)[[1]]
full_randhet <- list(inputs = as.list(DATASETS$bcg[columns$bcg]), case = runcase(randhet$spec)$out)
stopifnot(is.null(full_randhet$case$error))
for (dataset in names(inputs)) {
    DATASETS[[dataset]] <- as.data.frame(lapply(inputs[[dataset]], unlist), stringsAsFactors = FALSE)
}
fits <- lapply(selected, function(case) {
    spec <- case$spec
    if (case$id == "ls-beta-fixed") spec$args$beta <- c(NA_real_, as.numeric(unlist(spec$args$beta)[2]))
    fit <- runcase(spec)$out
    if (case$id == "ls-randhet") {
        stopifnot(identical(fit$error, "Optimizer (nlminb) did not achieve convergence (convergence = 1)."))
        return(fit)
    }
    if (!is.null(fit$error)) stop(case$id, ": ", fit$error)
    fit$spec <- case$spec
    stopifnot(setequal(names(fit), names(case)))
    fit
})
meta <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")))
jsonlite::write_json(list(meta = meta, inputs = inputs, cases = fits, full_randhet = full_randhet), "reference.json", auto_unbox = TRUE,
                     digits = I(17), na = "string", pretty = TRUE, null = "null")
