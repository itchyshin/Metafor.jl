# J4: R side of the two B1 cases on one input file. Fit chain = oracle's: rma(yi, vi) REML -> selmodel(type) -> confint() / profile(steps = 6).
# Output: one line per number, "case<TAB>element<TAB>index<TAB>%a hex<TAB>%.17g" (NA kept as NA). Files are read as text and converted with
# as.numeric(), exactly as read.table would (for the hex file this is exact; see roundtrip.R).
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
a <- commandArgs(TRUE); f <- a[1]; out <- a[2]
d <- read.table(f, colClasses = "character"); yi <- as.numeric(d$V1); vi <- as.numeric(d$V2)
L <- character(0)
put <- function(case, el, x) { x <- as.numeric(x); for (i in seq_along(x)) L <<- c(L, paste(case, el, i, if (is.na(x[i])) "NA" else sprintf("%a", x[i]), if (is.na(x[i])) "NA" else sprintf("%.17g", x[i]), sep = "\t")) }
m <- rma(yi, vi)                                     # method = "REML" (the oracle's U_REML)
s1 <- selmodel(m, type = "negexppow")
put("S_negexppow/fit", "beta", s1$beta); put("S_negexppow/fit", "tau2", s1$tau2); put("S_negexppow/fit", "delta", s1$delta)
put("S_negexppow/fit", "ll", s1$ll); put("S_negexppow/fit", "se.delta", s1$se.delta)
w <- NULL; ci <- withCallingHandlers(confint(s1), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
for (j in 1:3) put("S_negexppow/confint", sprintf("[[%d]]$random", j), ci[[j]]$random)
s2 <- selmodel(m, type = "halfnorm")
put("S_halfnorm/fit", "beta", s2$beta); put("S_halfnorm/fit", "tau2", s2$tau2); put("S_halfnorm/fit", "delta", s2$delta); put("S_halfnorm/fit", "ll", s2$ll)
p <- profile(s2, steps = 6, progbar = FALSE, plot = FALSE)
for (j in 1:2) for (el in c("ll", "beta", "ci.lb", "ci.ub")) put("S_halfnorm/profile", sprintf("[[%d]]$%s", j, el), unlist(p[[j]][[el]]))
put("S_halfnorm/profile", "[[1]]$tau2", p[[1]]$tau2); put("S_halfnorm/profile", "[[2]]$delta", p[[2]]$delta)
writeLines(c(paste0("# input ", f, "; R ", R.version$major, ".", R.version$minor, "; metafor ", packageVersion("metafor"), "; confint warnings: ", paste(w, collapse = " | ")), L), out)
