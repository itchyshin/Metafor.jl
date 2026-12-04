# Oracle: confint(rma.uni, type = "ht" / "wald" / "wald.log" / "wald.sqrt") on several small data sets and p.adjust() with all methods.
# Run: Rscript make_cov_conf_oracle.R   (writes oracle-cov-conf.json)
suppressMessages({library(metafor); library(jsonlite)})
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
D <- list(bcg=list(yi=dat$yi, vi=dat$vi),
          small=list(yi=c(0.1,0.5,0.9,0.3), vi=c(0.04,0.05,0.03,0.06)),
          homog=list(yi=c(0.30,0.32,0.28,0.31,0.29), vi=c(0.05,0.04,0.06,0.05,0.05)),
          het=list(yi=c(-1,0.2,1.5,0.4,-0.6,2.0), vi=c(0.05,0.1,0.08,0.06,0.07,0.09)))
out <- list(version=as.character(packageVersion("metafor")), conf=list(), padj=list())
for (nm in names(D)) for (m in c("REML","DL","HE","FE")) {
  if (m == "FE") next
  r <- tryCatch(suppressWarnings(rma(D[[nm]]$yi, D[[nm]]$vi, method=m)), error=function(e) NULL)
  if (is.null(r)) next
  for (t in c("ht","wald","wald.log","wald.sqrt")) {
    ci <- tryCatch(suppressWarnings(confint(r, type=t, level=0.9)), error=function(e) NULL)
    rec <- list(data=nm, method=m, type=t)
    if (is.null(ci)) rec$err <- TRUE else rec$random <- unname(ci$random)
    out$conf[[length(out$conf)+1]] <- rec
  }
}
ps <- list(c(0.001,0.02,0.04,0.3,0.8), c(0.5,0.01,0.2,0.2,0.9,0.03,0.0004), c(0.2,0.3), c(0.04,0.04,0.5,0.001,0.3,0.7,0.02,0.9))
for (p in ps) for (m in c("bonferroni","holm","hochberg","hommel","BH","BY","fdr","none"))
  out$padj[[length(out$padj)+1]] <- list(p=p, method=m, adj=p.adjust(p, m))
write_json(out, "oracle-cov-conf.json", digits=NA, auto_unbox=TRUE, na="string")
cat(length(out$conf), length(out$padj), out$version, "\n")
