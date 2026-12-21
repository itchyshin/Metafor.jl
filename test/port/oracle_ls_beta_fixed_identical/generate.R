# SPDX-License-Identifier: GPL-2.0-only
# Run from this directory with the W2 generator helper and archived oracle paths.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
source(args[1])
stopifnot(packageVersion("metafor") == "5.3.4")
archive <- jsonlite::fromJSON(args[2], simplifyVector = FALSE)
selected <- Filter(function(case) identical(case$id, "ls-beta-fixed"), archive$cases)
stopifnot(length(selected) == 1L)
DATASETS$bcg <- as.data.frame(lapply(archive$meta$data$bcg, unlist), stringsAsFactors = FALSE)
spec <- selected[[1]]$spec
spec$args$beta <- c(NA_real_, as.numeric(unlist(spec$args$beta)[2]))
fit <- runcase(spec)$out
if (!is.null(fit$error)) stop(fit$error)
fit$spec <- selected[[1]]$spec
stopifnot(is.null(fit$error), setequal(names(fit), names(selected[[1]])))
meta <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")))
jsonlite::write_json(list(meta = meta, inputs = archive$meta$data$bcg[c("yi", "vi", "ablat")], case = fit), "reference.json", auto_unbox = TRUE,
                     digits = NA, na = "string", pretty = TRUE, null = "null")
