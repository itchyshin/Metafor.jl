# JC (16 Dec 2026): live re-check of the two R2 cases that hold cooks_distance and dfbetas besides 058.
# Inputs are the case's own data from the lane oracle (live/oracle-jl-influence-bias.json, copy of the 16 Dec lane oracle). Live R 4.6.0 / metafor 5.3-4.
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
O <- fromJSON("oracle-jl-influence-bias.json", simplifyVector = FALSE)
d <- O$datasets[["bcgna"]]; num <- function(v) as.numeric(sapply(v, function(z) if (is.null(z) || identical(z, "NA")) NA else z))
dat <- data.frame(yi = num(d$yi), vi = num(d$vi)); cat("rows", nrow(dat), "NA in yi:", sum(is.na(dat$yi)), "\n")
fit <- suppressWarnings(rma(yi, vi, data = dat, method = "REML"))
for (id in c("influence-cooks.distance-u_bcgna-193", "influence-dfbetas-u_bcgna-194")) {
  c <- Filter(function(c) c$id == id, O$cases)[[1]]; f <- if (c$fn == "cooks.distance") cooks.distance else dfbetas
  options(na.action = "na.fail"); m1 <- tryCatch({ suppressWarnings(f(fit)); "RETURNED A RESULT" }, error = function(e) conditionMessage(e))
  options(na.action = "na.omit"); m2 <- tryCatch({ suppressWarnings(f(fit)); "returns a result" }, error = function(e) conditionMessage(e))
  cat(sprintf("%-40s oracle error: '%s' | live na.fail -> '%s' | live na.omit -> %s\n", id, c$error, m1, m2))
}
