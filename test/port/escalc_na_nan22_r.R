# R 4.6.0, metafor 5.3-4: yi and vi of escalc() with NA or NaN in one argument at a time (input: the first columns of escalc_na_nan22_r.tsv; output: its last column).
suppressPackageStartupMessages(library(metafor)); options(na.action="na.omit")
a <- commandArgs(TRUE); lines <- readLines(a[1])
tok <- function(v) if (is.nan(v)) "NaN" else if (is.na(v)) "NA" else if (is.infinite(v)) (if (v > 0) "Inf" else "-Inf") else sprintf("%a", v)
for (l in lines) { f <- strsplit(l, "\t", fixed=TRUE)[[1]]; args <- list()
  for (x in f[-(1:2)]) { i <- regexpr("=", x, fixed=TRUE); v <- strsplit(substr(x, i+1, nchar(x)), ",", fixed=TRUE)[[1]]
    args[[substr(x,1,i-1)]] <- as.numeric(ifelse(v=="NA", NA, v)) }
  options(na.action="na.omit")
  r <- tryCatch(suppressWarnings(do.call(escalc, c(list(measure=f[1]), args))), error=function(e) conditionMessage(e))
  cat(f[1], f[2], if (is.character(r)) paste("ERR", gsub("[\t\n]"," ",r)) else paste(paste(sapply(as.numeric(r$yi), tok), collapse=","), paste(sapply(as.numeric(r$vi), tok), collapse=",")), sep="\t"); cat("\n") }
