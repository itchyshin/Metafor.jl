.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))  # R 5.3-4 private library first
suppressMessages(library(metafor)); stopifnot(packageVersion("metafor") == "5.3.4", startsWith(find.package("metafor"), "/Users/z3437171/metafor-work/Rlib-5.3-4"))
# Oracle: conv.fivenum on a grid of made-up five-number summaries. R 5.3-4 cross-check.
suppressMessages({library(metafor); library(jsonlite)})
set.seed(1)
grid <- data.frame(
  n      = c(30, 50, 100, 25, 80, 200, 40),
  min    = c(2, 1.5, 0, 3, 5, -4, 10),
  q1     = c(8, 6, 4, 9, 12, 2, 15),
  median = c(11, 9, 7, 13, 17, 6, 20),
  q3     = c(15, 13, 11, 18, 23, 10, 26),
  max    = c(30, 28, 25, 35, 41, 22, 48))
methods <- c("default", "luo/wan/shi", "hozo", "bc", "qe", "mln", "blue")
dists <- c("norm", "lnorm")
out <- list()
for (m in methods) for (d in dists) {
  g <- if (d == "lnorm") grid[grid$min > 0, ] else grid  # lnorm needs positive values
  r <- tryCatch({
    res <- suppressWarnings(conv.fivenum(min=g$min, q1=g$q1, median=g$median,
      q3=g$q3, max=g$max, n=g$n, method=m, dist=d, test=FALSE))
    list(ok=TRUE, mean=as.numeric(res$mean), sd=as.numeric(res$sd))
  }, error=function(e) list(ok=FALSE, error=conditionMessage(e)))
  out[[paste(m, d, sep="|")]] <- r
}
res <- list(r_version=as.character(packageVersion("metafor")),
            label="R 5.3-4 cross-check",
            inputs=list(grid=grid, methods=methods, dists=dists),
            outputs=out)
write(toJSON(res, auto_unbox=TRUE, digits=NA, na="string", null="null"),
      "conv_fivenum_helper_r534.json")
