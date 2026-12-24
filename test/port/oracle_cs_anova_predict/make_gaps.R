# R's own sensitivity: for every numeric field of oracle.tsv, the largest |oracle - oracle of a run with yi * (1 + 1e-12 * sin(j * i + j - 1))|
# over the jittered runs j = 1, 2, 3 (make_oracle.R <dir> 1e-12 <j>); written to jitter_gaps.tsv (absolute gaps, one per element).
#   Rscript make_oracle.R <dir0>; Rscript make_oracle.R <dirj> 1e-12 j  (j = 1, 2, 3)
#   Rscript make_gaps.R jitter_gaps.tsv <dir0> <dir1> <dir2> <dir3>
args <- commandArgs(trailingOnly = TRUE)
rd <- function(f) { l <- strsplit(readLines(f), "\t", fixed = TRUE); setNames(lapply(l, function(z) z[-(1:2)]), sapply(l, function(z) paste(z[1], z[2], sep = "\t"))) }
a <- rd(file.path(args[2], "oracle.tsv"))
bs <- lapply(args[-(1:2)], function(d) rd(file.path(d, "oracle.tsv")))
out <- file(args[1], "w")
for (k in names(a)) {
  va <- a[[k]]
  if (length(va) == 0 || any(startsWith(va, "s:"))) next
  na <- suppressWarnings(as.numeric(va))
  g <- rep(0, length(na))
  for (b in bs) {
    vb <- b[[k]]
    if (is.null(vb) || length(vb) != length(va)) next
    gj <- abs(na - suppressWarnings(as.numeric(vb))); gj[is.na(gj)] <- 0
    g <- pmax(g, gj)
  }
  if (any(g > 0)) cat(k, paste(sprintf("%.4g", g), collapse = "\t"), "\n", sep = "\t", file = out)
}
close(out)
