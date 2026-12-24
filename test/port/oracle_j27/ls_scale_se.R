# J27 ls-scale-se: R 5.3-4 oracle. Base se.alpha and the envelope of se.alpha under 1e-12 jitter of yi (20 seeds), bcg RR.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript ls_scale_se.R > ls_scale_se.tsv
suppressMessages(library(metafor))
d <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
set.seed(12)
cat("model\tbase1\tlo1\thi1\n")
for (fm in c("~ablat", "~ablat+year")) {
  f <- as.formula(fm)
  base <- rma(yi, vi, scale=f, data=d)$se.alpha[1]
  rs <- sapply(1:20, function(i){d1<-d; d1$yi<-d$yi+rnorm(nrow(d),0,1e-12); rma(yi,vi,scale=f,data=d1)$se.alpha[1]})
  cat(fm, sprintf("%.15g", base), sprintf("%.15g", min(rs)), sprintf("%.15g", max(rs)), sep="\t"); cat("\n")
}
