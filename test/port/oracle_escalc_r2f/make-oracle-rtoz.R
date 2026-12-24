# SPDX-License-Identifier: GPL-2.0-only
# Oracle for the Fisher z outcomes of escalc(): R's transf.rtoz() is atanh(). ZCOR on 400 correlations (integer / 1000)
# and ZR2 on 200 R^2 values (integer / 1000); results in hexadecimal.
# Run on macOS arm64 (R 4.6.0, metafor 5.3-4) from this folder: Rscript make-oracle-rtoz.R > oracle-rtoz.tsv
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
hx <- function(v) paste(sprintf("%a", as.numeric(v)), collapse = " ")
set.seed(20261223)
cat("# ", R.version.string, " ", R.version$platform, ", metafor ", as.character(packageVersion("metafor")), "\n", sep = "")
ri <- sample(-999:999, 400, TRUE); ni <- sample(5:500, 400, TRUE)
cat("in\tri\t", paste(ri, collapse = " "), "\n", sep = ""); cat("in\tni\t", paste(ni, collapse = " "), "\n", sep = "")
e <- escalc("ZCOR", ri = ri / 1000, ni = ni); cat("escalc\tZCOR.yi\t", hx(e$yi), "\n", sep = ""); cat("escalc\tZCOR.vi\t", hx(e$vi), "\n", sep = "")
r2 <- sample(1:999, 200, TRUE); mi <- sample(1:6, 200, TRUE); n2 <- mi + sample(5:300, 200, TRUE)
cat("in\tr2\t", paste(r2, collapse = " "), "\n", sep = ""); cat("in\tmi\t", paste(mi, collapse = " "), "\n", sep = ""); cat("in\tn2\t", paste(n2, collapse = " "), "\n", sep = "")
e <- escalc("ZR2", r2i = r2 / 1000, mi = mi, ni = n2); cat("escalc\tZR2.yi\t", hx(e$yi), "\n", sep = ""); cat("escalc\tZR2.vi\t", hx(e$vi), "\n", sep = "")
