# JP lane (17 Dec 2026): live R labbe.rma with lty of length 3 or 4 and legend = TRUE; traced with the plot-data lane's harness (trace-lib.R, read-only).
# R 4.6.0, metafor 5.3-4. The fit is the lane's cRR (rma, measure RR, DL, dat.bcg tables).
Sys.setenv(ORACLE_LIB = Sys.getenv("R_LIBS"))
LANE <- "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/julia-merge-c-16dec/rerun/lanes/plotdata"
source(file.path(LANE, "trace-lib.R")); E <- mk_env()
b <- dat.bcg
d <- data.frame(ai = as.numeric(b$tpos), bi = as.numeric(b$tneg), ci = as.numeric(b$cpos), di = as.numeric(b$cneg), slab = paste0("T", b$trial))
f <- rma(measure = "RR", ai = ai, bi = bi, ci = ci, di = di, data = d, method = "DL", slab = slab)
cases <- list()
run <- function(id, ...) {
  r <- tryCatch(run_traced(E, "labbe.rma", f, ...), error = function(e) list(error = conditionMessage(e)))
  if (!is.null(r$error)) { cases[[length(cases) + 1]] <<- list(id = id, record = "labbe", rfn = "labbe.rma", kind = "A", error = r$error); cat(id, "R ERROR", r$error, "\n"); return(invisible()) }
  lg <- Filter(function(t) t$fn == "legend", r$trace)
  cases[[length(cases) + 1]] <<- list(id = id, record = "labbe", rfn = "labbe.rma", kind = "A", trace = r$trace, ret = if (is.null(r$ret)) NULL else conv(r$ret))
  cat(id, ": legend calls", length(lg), "\n")
  for (t in lg) cat("   legend =", paste(unlist(t$args$legend), collapse = " | "), " lty =", paste(unlist(t$args$lty), collapse = " | "), "\n")
}
for (ci in c(FALSE, TRUE)) for (pi in c(FALSE, TRUE)) {
  tag <- paste0("ci", as.integer(ci), "pi", as.integer(pi))
  run(paste0("labbe/lty2-legend-", tag), ci = ci, pi = pi, legend = TRUE, lty = c("solid", "dashed"))
  run(paste0("labbe/lty3-legend-", tag), ci = ci, pi = pi, legend = TRUE, lty = c("dashed", "dotted", "solid"))
  run(paste0("labbe/lty4-legend-", tag), ci = ci, pi = pi, legend = TRUE, lty = c("solid", "dashed", "dotted", "dotdash"))
}
run("labbe/lty3-nolegend-ci1pi1", ci = TRUE, pi = TRUE, lty = c("dashed", "dotted", "solid"))
writeLines(jsonlite::toJSON(list(meta = list(R = R.version.string, metafor = as.character(packageVersion("metafor"))), cases = cases), digits = I(17), auto_unbox = TRUE, na = "string", null = "null"), "labbe-lty-R.json")
