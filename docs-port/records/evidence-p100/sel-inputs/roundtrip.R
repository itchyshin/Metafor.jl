# Does R's own reader give back the same double from each input file? (hex via %a; decimal via as.numeric / read.table)
suppressMessages(library(metafor))
eb <- escalc("OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg); yi <- as.numeric(eb$yi); vi <- as.numeric(eb$vi)
for (f in c("bcg-R-exact-hex.tsv", "bcg-R-17digit.tsv", "bcg-oracle-json-15digit.tsv")) {
  d <- read.table(f, colClasses = "character"); y <- as.numeric(d$V1); v <- as.numeric(d$V2)
  cat(f, ": yi equal to R double", sum(y == yi), "of 13; vi", sum(v == vi), "of 13\n")
  writeLines(paste(sprintf("%a", y), sprintf("%a", v), sep = "\t"), paste0("Rread-", sub(".tsv", ".hex", f)))
}
