# j28 oracle: reporter() methods/results sentences for measures PLO, OR, RR (metafor 5.3-4). Simulated data, seed 2812.
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor)); library(jsonlite)
set.seed(2812); k <- 8; out <- list()
for (m in c("PLO","OR","RR")) {
  yi <- round(if (m=="PLO") rnorm(k, 0.4, 0.5) else rnorm(k, 0.2, 0.4), 4); vi <- round(runif(k, 0.02, 0.1), 4)
  res <- rma(yi, vi, measure=m, method="REML")
  td <- tempfile(); dir.create(td)
  suppressWarnings(suppressMessages(reporter(res, dir=td, open=FALSE, verbose=FALSE)))
  l <- readLines(list.files(td, pattern="[.]rmd$", full.names=TRUE)[1], warn=FALSE)
  out[[m]] <- list(yi=yi, vi=vi, lines=grep("outcome measure|ranged|estimated average", l, value=TRUE))
}
write(toJSON(out, auto_unbox=TRUE, digits=NA), "reporter_plo.json")
