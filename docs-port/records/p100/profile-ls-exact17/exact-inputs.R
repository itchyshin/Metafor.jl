# R's own doubles of yi, vi, sei of the argsweep data (dat.bcg, escalc("RR")), written exactly: 17 significant digits and hexadecimal.
suppressMessages(library(metafor))
bcg <- dat.bcg; es <- escalc("RR", ai=bcg$tpos, bi=bcg$tneg, ci=bcg$cpos, di=bcg$cneg)
yi <- as.numeric(es$yi); vi <- as.numeric(es$vi); sei <- sqrt(vi)
d <- data.frame(name=rep(c("yi", "vi", "sei"), each=13), i=rep(1:13, 3), dec17=sprintf("%.17g", c(yi, vi, sei)), hex=sprintf("%a", c(yi, vi, sei)))
stopifnot(all(as.numeric(d$hex) == c(yi, vi, sei)))   # (R's own decimal reader is not exactly rounded at 17 digits; the hex form is exact)
write.table(d, "exact-inputs.tsv", sep="\t", quote=FALSE, row.names=FALSE)
cat(R.version.string, "metafor", as.character(packageVersion("metafor")), "\n")
