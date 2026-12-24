.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))  # R 5.3-4 private library first
suppressMessages(library(metafor)); stopifnot(packageVersion("metafor") == "5.3.4", startsWith(find.package("metafor"), "/Users/z3437171/metafor-work/Rlib-5.3-4"))
# R 5.3-4 cross-check oracle: model.matrix.rma, reporter.rma.uni (simulated data only)
suppressMessages(library(metafor)); library(jsonlite)
set.seed(50)
k <- 12
dat <- data.frame(yi = round(rnorm(k, 0.2, 0.3), 4), vi = round(runif(k, 0.02, 0.08), 4),
  x1 = round(rnorm(k), 4), x2 = factor(rep(c("a","b","c"), length.out = k)),
  study = 1:k, grp = rep(1:4, each = 3))
mm <- function(f, mv = FALSE) {
  res <- if (mv) rma.mv(yi, vi, mods = f, random = ~ 1 | study, data = dat)
         else rma(yi, vi, mods = f, data = dat, method = "REML")
  X <- model.matrix(res)
  list(formula = deparse(f), fn = if (mv) "rma.mv" else "rma.uni",
       colnames = colnames(X), nrow = nrow(X), matrix = unname(split(unname(X), row(X))))
}
fs <- list(~ x1, ~ x1 + x2, ~ x2 - 1, ~ x1 * x2)
out_mm <- c(lapply(fs, mm), lapply(fs[1:2], mm, mv = TRUE))
res <- rma(yi, vi, mods = ~ x1, data = dat, method = "REML")
td <- tempfile(); dir.create(td)
txt <- tryCatch({
  reporter(res, dir = td, filename = "rep", format = "html_document", open = FALSE,
           forest = FALSE, funnel = FALSE, verbose = FALSE)
  rmd <- list.files(td, pattern = "\\.Rmd$", full.names = TRUE)
  if (length(rmd)) readLines(rmd[1]) else list.files(td)
}, error = function(e) paste("ERROR:", conditionMessage(e)))
res0 <- rma(yi, vi, data = dat, method = "REML")
td0 <- tempfile(); dir.create(td0)
txt0 <- tryCatch({
  reporter(res0, dir = td0, filename = "rep", open = FALSE, forest = FALSE, funnel = FALSE, verbose = FALSE)
  h <- readLines(file.path(td0, "rep.html"), warn = FALSE)
  h <- h[seq(grep("<body", h)[1], length(h))]
  h <- gsub("<[^>]+>", "", h); h <- trimws(h); h[nzchar(h)]
}, error = function(e) paste("ERROR:", conditionMessage(e)))
out <- list(r_version = R.version.string, metafor_version = as.character(packageVersion("metafor")),
  label = "R 5.3-4 cross-check",
  inputs = list(seed = 50, data = as.list(dat[, c("yi","vi","x1")]), x2 = as.character(dat$x2),
                study = dat$study, mods = sapply(fs, deparse)),
  outputs = list(model_matrix = out_mm,
                 reporter_rmd = list(mods_x1 = txt, intercept_only = txt0)))
write(toJSON(out, auto_unbox = TRUE, digits = NA, pretty = TRUE), "design_matrix_and_reporter_text_r534.json")
