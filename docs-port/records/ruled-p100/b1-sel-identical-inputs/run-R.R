# B1 new comparison (lane jl-p100-ruled, 20 Dec 2026; owner ruling B1 of 20 Dec 2026), R side. Same fit chain as the old oracle (make-jl-fits.R of the fits
# comparison): dat.bcg, escalc("OR"), rma(yi, vi) (REML), selmodel(type), then confint() for negexppow and profile(steps = 6) for halfnorm.
# Both sides read the same input file: R's own escalc() doubles written with sprintf("%a") (exact; bcg-R-exact-hex.tsv, made by
# records/evidence-p100/sel-inputs/inputs.R). Extends lane J4's run-R.R (records/evidence-p100/sel-inputs/run-R.R) to every element the old cases
# compared: the numbers J4 compared, plus comps, ylim, vc, maxll and method of each profile component, the top-level comps, and ci.null, lb.sign,
# ub.sign of each confint component. Output: one line per value, "case<TAB>element<TAB>index<TAB>%a hex (or s:<text>)<TAB>%.17g (or the text)"; NA kept as NA.
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
a <- commandArgs(TRUE); f <- a[1]; out <- a[2]
d <- read.table(f, colClasses = "character"); yi <- as.numeric(d$V1); vi <- as.numeric(d$V2)
L <- character(0)
put <- function(case, el, x) { x <- as.numeric(x); for (i in seq_along(x)) L <<- c(L, paste(case, el, i, if (is.na(x[i])) "NA" else sprintf("%a", x[i]), if (is.na(x[i])) "NA" else sprintf("%.17g", x[i]), sep = "\t")) }
puts <- function(case, el, x) { x <- as.character(x); for (i in seq_along(x)) L <<- c(L, paste(case, el, i, paste0("s:", x[i]), x[i], sep = "\t")) }
m <- rma(yi, vi)                                     # method = "REML" (the oracle's U_REML)
s1 <- selmodel(m, type = "negexppow")
put("S_negexppow/fit", "beta", s1$beta); put("S_negexppow/fit", "tau2", s1$tau2); put("S_negexppow/fit", "delta", s1$delta)
put("S_negexppow/fit", "ll", s1$ll); put("S_negexppow/fit", "se.delta", s1$se.delta)
w <- NULL; ci <- withCallingHandlers(confint(s1), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
for (j in 1:3) { put("S_negexppow/confint", sprintf("[[%d]]$random", j), ci[[j]]$random)
                 puts("S_negexppow/confint", sprintf("[[%d]]$ci.null", j), ci[[j]]$ci.null)
                 puts("S_negexppow/confint", sprintf("[[%d]]$lb.sign", j), ci[[j]]$lb.sign); puts("S_negexppow/confint", sprintf("[[%d]]$ub.sign", j), ci[[j]]$ub.sign) }
s2 <- selmodel(m, type = "halfnorm")
put("S_halfnorm/fit", "beta", s2$beta); put("S_halfnorm/fit", "tau2", s2$tau2); put("S_halfnorm/fit", "delta", s2$delta); put("S_halfnorm/fit", "ll", s2$ll)
p <- profile(s2, steps = 6, progbar = FALSE, plot = FALSE)
for (j in 1:2) { for (el in c("ll", "beta", "ci.lb", "ci.ub", "comps", "ylim", "vc", "maxll")) put("S_halfnorm/profile", sprintf("[[%d]]$%s", j, el), unlist(p[[j]][[el]]))
                 puts("S_halfnorm/profile", sprintf("[[%d]]$method", j), p[[j]]$method) }
put("S_halfnorm/profile", "[[1]]$tau2", p[[1]]$tau2); put("S_halfnorm/profile", "[[2]]$delta", p[[2]]$delta); put("S_halfnorm/profile", "comps", p$comps)
writeLines(c(paste0("# input ", basename(f), "; R ", R.version$major, ".", R.version$minor, "; metafor ", packageVersion("metafor"), "; confint warnings: ", paste(w, collapse = " | ")), L), out)
