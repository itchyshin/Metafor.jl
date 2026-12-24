# Oracle for runtests_j28_labbe_errors.jl: R metafor 5.3-4 error texts of labbe() (R 4.6.0, 12 Dec 2026).
library(metafor)
yi <- c(0.2,-0.1,0.5,0,0.3,-0.2,0.7,0.1); vi <- c(0.05,0.02,0.07,0.01,0.03,0.04,0.08,0.02)
msg <- function(expr) { r <- try(expr, silent=TRUE); conditionMessage(attr(r, "condition")) }
out <- c(
  yivi_OR = msg(labbe(rma(yi, vi, measure="OR"))),
  yivi_RR_pi = msg(labbe(rma(yi, vi, measure="RR"), pi=TRUE)),
  mv = msg(labbe(rma.mv(yi, vi, random=~1|c(1,1,2,2,3,3,4,4)))))
writeLines(paste(names(out), out, sep="\t"), file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value=TRUE))), "labbe_errors.tsv"))
