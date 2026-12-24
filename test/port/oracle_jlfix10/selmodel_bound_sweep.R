# The 105 selmodel() fits behind the COMPATIBILITY.md entry on delta at its bound (R side; writes the JSON the .jl reads).
# Run from this folder: Rscript selmodel_bound_sweep.R; then julia --project=../../.. selmodel_bound_sweep.jl
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); library(jsonlite)
D <- list()
D$hackshaw1998 <- dat.hackshaw1998[, c("yi","vi")]
D$baskerville2012 <- data.frame(yi=dat.baskerville2012$smd, vi=dat.baskerville2012$se^2)
D$molloy2014 <- escalc("ZCOR", ri=ri, ni=ni, data=dat.molloy2014)[, c("yi","vi")]
D$bcg <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)[, c("yi","vi")]
D$raudenbush1985 <- dat.raudenbush1985[, c("yi","vi")]
D$bangertdrowns2004 <- dat.bangertdrowns2004[, c("yi","vi")]
D$lehmann2018 <- dat.lehmann2018[, c("yi","vi")]
D$mcdaniel1994 <- escalc("ZCOR", ri=ri, ni=ni, data=dat.mcdaniel1994)[, c("yi","vi")]
D$curtis1998 <- escalc("ROM", m1i=m1i, sd1i=sd1i, n1i=n1i, m2i=m2i, sd2i=sd2i, n2i=n2i, data=dat.curtis1998)[, c("yi","vi")]
D$normand1999 <- escalc("MD", m1i=m1i, sd1i=sd1i, n1i=n1i, m2i=m2i, sd2i=sd2i, n2i=n2i, data=dat.normand1999)[, c("yi","vi")]
D$linde2005 <- escalc("RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=dat.linde2005)[, c("yi","vi")]
D$dorn2007 <- escalc("RR", ai=x.a, n1i=n.a, ci=x.p, n2i=n.p, data=dat.dorn2007)[, c("yi","vi")]
D$ishak2007 <- dat.ishak2007[, c("y1i","v1i")]; names(D$ishak2007) <- c("yi","vi")
D$hart1999 <- escalc("OR", ai=x1i, n1i=n1i, ci=x2i, n2i=n2i, data=dat.hart1999)[, c("yi","vi")]
for (n in names(D)) { d <- D[[n]]; d <- d[!is.na(d$yi) & !is.na(d$vi), ]; D[[n]] <- data.frame(yi=as.numeric(d$yi), vi=as.numeric(d$vi)) }
res <- list()
for (n in names(D)) for (sg in c(1, -1)) for (ty in c("halfnorm", "negexp", "logistic", "power")) {
  d <- D[[n]]; y <- sg * d$yi
  key <- paste(n, sg, ty)
  r <- tryCatch({ s <- suppressWarnings(selmodel(rma(y, d$vi, method="ML"), type=ty))
     list(ok=TRUE, beta=s$beta[1], se=s$se[1], tau2=s$tau2, se.tau2=s$se.tau2, delta=s$delta, se.delta=s$se.delta, ll=c(logLik(s))) },
     error=function(e) list(ok=FALSE, msg=conditionMessage(e)))
  res[[key]] <- c(list(data=n, sign=sg, type=ty), r)
}
writeLines(toJSON(list(data=lapply(D, function(d) list(yi=d$yi, vi=d$vi)), res=unname(res)), auto_unbox=TRUE, digits=NA, na="null"), "selmodel_bound_sweep.json")
