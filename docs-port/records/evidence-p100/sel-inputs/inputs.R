# J4 step 1: what numbers each side was given. R's oracle fits used escalc() doubles in memory; the port reads the oracle JSON
# (jsonlite toJSON digits = NA -> 15 significant digits). Writes three input files (hex-exact R doubles, 17-digit decimal, the JSON 15-digit text).
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
args <- commandArgs(TRUE); oracle <- args[1]
eb <- escalc("OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
yi <- as.numeric(eb$yi); vi <- as.numeric(eb$vi)
# the text the port is given: read the JSON as text, not through a parser that might round
txt <- paste(readLines(oracle, warn = FALSE), collapse = "")
grab <- function(key) { m <- regmatches(txt, regexpr(paste0('"bcg":\\s*\\{.*?"', key, '":\\s*\\[[^]]*\\]'), txt, perl = TRUE)); sub(".*\\[", "", sub("\\]$", "", m)) }
yj <- trimws(strsplit(grab("yi"), ",")[[1]]); vj <- trimws(strsplit(grab("vi"), ",")[[1]])
stopifnot(length(yj) == 13, length(vj) == 13)
writeLines(paste(sprintf("%a", yi), sprintf("%a", vi), sep = "\t"), "bcg-R-exact-hex.tsv")
writeLines(paste(sprintf("%.17g", yi), sprintf("%.17g", vi), sep = "\t"), "bcg-R-17digit.tsv")
writeLines(paste(yj, vj, sep = "\t"), "bcg-oracle-json-15digit.tsv")
y15 <- as.numeric(yj); v15 <- as.numeric(vj)
y17 <- as.numeric(sprintf("%.17g", yi)); v17 <- as.numeric(sprintf("%.17g", vi))
tab <- data.frame(i = 1:13, yi_R = sprintf("%.17g", yi), yi_json = yj, yi_equal = y15 == yi, yi_relgap = abs(y15 - yi) / abs(yi),
                  vi_R = sprintf("%.17g", vi), vi_json = vj, vi_equal = v15 == vi, vi_relgap = abs(v15 - vi) / abs(vi))
write.csv(tab, "inputs-table.csv", row.names = FALSE)
cat("17-digit round trip exact: yi", all(y17 == yi), " vi", all(v17 == vi), "\n")
cat("JSON 15-digit equal to R double: yi", sum(tab$yi_equal), "of 13; vi", sum(tab$vi_equal), "of 13\n")
cat("max rel gap yi", format(max(tab$yi_relgap), digits = 3), " vi", format(max(tab$vi_relgap), digits = 3), "\n")
