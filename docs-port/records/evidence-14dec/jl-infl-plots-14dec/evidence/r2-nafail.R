# R2 evidence (R fault, not copied), 14 Dec 2026, lane jl-infl-plots-14dec. Live R 4.6.0, metafor 5.3-4.
# The seven influence-bias cases where R stops with "object 'out' not found" under options(na.action = "na.fail"): the models and the calls are rebuilt from the
# oracle file's own data (ib/oracle-jl-influence-bias.json), so the input is the case's input.
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
O <- fromJSON("../ib/oracle-jl-influence-bias.json", simplifyVector = FALSE)
dat <- function(nm) { d <- O$datasets[[nm]]; data.frame(yi = as.numeric(sapply(d$yi, function(z) if (is.null(z) || identical(z, "NA")) NA else z)), vi = as.numeric(sapply(d$vi, function(z) if (is.null(z) || identical(z, "NA")) NA else z))) }
models <- list(u_bcgna = suppressWarnings(rma(yi, vi, data = dat("bcgna"), method = "REML")), u_bcg_reml = suppressWarnings(rma(yi, vi, data = dat("bcg"), method = "REML")))
cases <- Filter(function(c) c$na == "na.fail" && !is.null(c$error) && c$error == "object 'out' not found", O$cases)
cat("cases whose oracle error is 'object out not found':", length(cases), "\n")
for (c in cases) {
  options(na.action = "na.fail")
  f <- switch(c$fn, "cooks.distance" = cooks.distance, get(c$fn))
  msg <- tryCatch({ suppressWarnings(f(models[[c$model]])); "RETURNED A RESULT" }, error = function(e) conditionMessage(e))
  options(na.action = "na.omit")
  ok <- tryCatch({ suppressWarnings(f(models[[c$model]])); "returns a result" }, error = function(e) conditionMessage(e))
  cat(sprintf("%-42s model %-11s NAs in data: %-3s  na.fail -> %-34s | default na.omit -> %s\n", c$id, c$model, if (anyNA(models[[c$model]]$yi) || models[[c$model]]$k.f > models[[c$model]]$k) "yes" else "no", paste0("'", msg, "'"), ok))
}
cat("\n--- where `out` is assigned in R's own code (lines containing 'out <-' or 'na.fail' of each method) ---\n")
for (fn in c("rstandard.rma.uni", "influence.rma.uni", "cooks.distance.rma.uni", "dfbetas.rma.uni", "rstudent.rma.uni")) {
  g <- tryCatch(getFromNamespace(fn, "metafor"), error = function(e) NULL); if (is.null(g)) { cat(fn, ": not found\n"); next }
  src <- deparse(g); i <- grep("na\\.act|out <-|out\\)|na\\.fail", src); cat("##", fn, "\n"); cat(paste0("  ", i, ": ", trimws(src[i])), sep = "\n")
}
