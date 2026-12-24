# JLGAP4 oracle: R 5.3-4 (metafor pinned), R 4.6.0 arm64. Run: Rscript make_jlgap4.R
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor)); library(jsonlite)
hx <- function(x) if (is.null(x)) NULL else if (is.character(x) || is.factor(x)) as.character(x) else sprintf("%a", as.numeric(x))
dump <- function(d, cols) { d <- d[, cols, drop=FALSE]; lapply(d, function(z) if (is.numeric(z)) { v <- sprintf("%a", z); v[is.na(z)] <- "NaN"; v } else as.character(z)) }
capt <- function(expr) {
  w <- character()
  r <- withCallingHandlers(tryCatch(expr, error=function(e) e), warning=function(w_) { w <<- c(w, conditionMessage(w_)); invokeRestart("muffleWarning") })
  list(r=r, w=w)
}
fitres <- function(x) { r <- x$r
  if (inherits(r, "error")) return(list(ok=FALSE, msg=conditionMessage(r), warnings=x$w))
  list(ok=TRUE, beta=hx(r$beta), se=hx(r$se), tau2=hx(r$tau2), alpha=hx(r$alpha), se.alpha=hx(r$se.alpha), ll=hx(c(logLik(r))), warnings=x$w) }
O <- list()
# ---- 1. sd() and mean() on fresh random columns
set.seed(777)
sdc <- lapply(1:250, function(i) { n <- sample(3:70, 1); typ <- sample(1:4, 1)
  v <- switch(typ, rnorm(n), round(rnorm(n, 50, 20), sample(0:3, 1)), runif(n) * 10^sample(-3:4, 1), rexp(n) + 1990)
  list(v=hx(v), sd=hx(sd(v)), var=hx(var(v)), mean=hx(mean(v))) })
O$sdmean <- sdc
# ---- 2. location-scale fits with optim methods (log link)
bcg <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
rb <- dat.raudenbush1985
bd <- dat.bangertdrowns2004; bd <- bd[!is.na(bd$yi) & !is.na(bd$length), ]
nm <- escalc(measure="SMD", n1i=n1i, n2i=n2i, m1i=m1i, m2i=m2i, sd1i=sd1i, sd2i=sd2i, data=dat.normand1999)
hk <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.molloy2014)
cl <- escalc(measure="OR", ai=b.xti, bi=nti-b.xti, ci=b.xci, di=nci-b.xci, data=dat.collins1985a); cl$ai <- cl$b.xti; cl$di <- cl$nci - cl$b.xci; cl <- cl[complete.cases(cl[, c("yi","vi")]), ]
gd <- dat.gibson2002; 
dsets <- list(bcg=list(d=bcg, cols=c("yi","vi","ablat","year")), rb=list(d=rb, cols=c("yi","vi","year","weeks","setting","tester")),
  bd=list(d=bd, cols=c("yi","vi","length","wic","pers")), nm=list(d=nm, cols=c("yi","vi","n1i","n2i")),
  mo=list(d=hk, cols=c("yi","vi","ni","year","controls")), cl=list(d=cl, cols=c("yi","vi","ai","di")))
O$ls_data <- lapply(dsets, function(z) { d <- z$d[, z$cols]; d <- d[complete.cases(d), ]; dump(d, z$cols) })
lsd <- function(n) { z <- dsets[[n]]; d <- z$d[, z$cols]; d[complete.cases(d), ] }
lscases <- list(
 a1=list(ds="bcg", mods=~ablat, scale=~ablat, ctl=list(optimizer="optim", optmethod="L-BFGS-B"), method="REML"),
 a2=list(ds="rb", mods=~I(year-1976), scale=~I(weeks), ctl=list(optimizer="L-BFGS-B"), method="ML"),
 a3=list(ds="bd", mods=~1, scale=~I(length/100), ctl=list(optimizer="optim", optmethod="Nelder-Mead"), method="REML"),
 a4=list(ds="nm", mods=~I(n1i/10), scale=~I(n1i/10), ctl=list(optimizer="BFGS"), method="REML"),
 a5=list(ds="mo", mods=~I(year-2000), scale=~I(ni/100), ctl=list(optimizer="optim", optmethod="CG"), method="ML"),
 a6=list(ds="cl", mods=~1, scale=~I(ai/10), ctl=list(optimizer="optim", optmethod="BFGS", reltol=1e-12), method="REML"),
 a7=list(ds="bcg", mods=~1, scale=~I(year-1966), ctl=list(optimizer="optim", optmethod="L-BFGS-B", factr=1e5), method="REML"),
 a8=list(ds="rb", mods=~1, scale=~I(year-1976), ctl=list(optimizer="Nelder-Mead", maxit=800), method="ML"),
 a9=list(ds="bcg", mods=~ablat, scale=~ablat, ctl=list(optimizer="optim", optmethod="BFGS", maxit=3), method="REML"),
 a10=list(ds="bcg", mods=~ablat, scale=~ablat, ctl=list(optimizer="optim", optmethod="L-BFGS-B", maxit=2), method="REML"),
 a11=list(ds="bcg", mods=~ablat, scale=~ablat, ctl=list(optimizer="optim", optmethod="Nelder-Mead", maxit=10), method="REML"),
 # optbeta
 b1=list(ds="bcg", mods=~ablat, scale=~ablat, ctl=list(optimizer="optim", optmethod="BFGS"), method="REML", optbeta=TRUE),
 b2=list(ds="rb", mods=~I(year-1976), scale=~I(year-1976), ctl=list(optimizer="Nelder-Mead", maxit=2000), method="ML", optbeta=TRUE),
 b3=list(ds="bd", mods=~I(length/100), scale=~I(length/100), ctl=list(optimizer="L-BFGS-B"), method="REML", optbeta=TRUE),
 b4=list(ds="nm", mods=~1, scale=~I(n1i/10), ctl=list(optimizer="optim", optmethod="CG", maxit=500), method="REML", optbeta=TRUE),
 b5=list(ds="mo", mods=~I(year-2000), scale=~I(ni/100), ctl=list(optimizer="BFGS"), method="ML", optbeta=TRUE),
 # identity link with solnp
 c1=list(ds="bcg", mods=~1, scale=~ablat, ctl=list(optimizer="solnp"), method="REML", link="identity"),
 c2=list(ds="rb", mods=~1, scale=~I(year-1976), ctl=list(optimizer="solnp"), method="ML", link="identity"),
 c3=list(ds="bd", mods=~I(length/100), scale=~I(length/100), ctl=list(optimizer="solnp"), method="REML", link="identity"),
 c4=list(ds="nm", mods=~1, scale=~I(n1i/10), ctl=list(optimizer="solnp", tol=1e-9), method="REML", link="identity"),
 c5=list(ds="mo", mods=~1, scale=~I(ni/100), ctl=list(optimizer="solnp"), method="ML", link="identity"),
 c6=list(ds="bcg", mods=~ablat, scale=~ablat, ctl=list(optimizer="solnp"), method="REML", link="identity", optbeta=TRUE),
 # packages missing on the oracle machine
 d1=list(ds="bcg", mods=~1, scale=~ablat, ctl=list(optimizer="hjk"), method="REML"),
 d2=list(ds="bcg", mods=~1, scale=~ablat, ctl=list(optimizer="nmk"), method="REML"),
 d3=list(ds="bcg", mods=~1, scale=~ablat, ctl=list(optimizer="lbfgsb3c"), method="REML"),
 d4=list(ds="bcg", mods=~1, scale=~ablat, ctl=list(optimizer="BBoptim"), method="REML"),
 d5=list(ds="bcg", mods=~1, scale=~ablat, ctl=list(optimizer="Rvmmin"), method="REML"),
 d6=list(ds="bcg", mods=~1, scale=~ablat, ctl=list(optimizer="Rcgmin"), method="REML"))
O$ls <- list()
for (id in names(lscases)) { cs <- lscases[[id]]; d <- lsd(cs$ds)
  args <- list(yi=d$yi, vi=d$vi, mods=cs$mods, scale=cs$scale, data=d, method=cs$method, control=cs$ctl)
  if (!is.null(cs$link)) args$link <- cs$link
  if (isTRUE(cs$optbeta)) args$optbeta <- TRUE
  x <- capt(do.call(rma, args)); O$ls[[id]] <- fitres(x) }
# ---- 3. rma.mv with optim methods
ko <- dat.konstantopoulos2011; ko$yrc <- (ko$year - 1980) / 10
as2 <- dat.assink2016; as2$yrc <- (as2$year - 1990) / 10
ka <- dat.kalaian1996
O$mv_data <- list(ko=dump(ko, c("district","school","yi","vi","year","yrc")), as2=dump(as2, c("study","esid","yi","vi","year","yrc","deltype")),
                  ka=dump(ka, c("study","outcome","yi","vi","year")))
mvcases <- list(
 m1=quote(rma.mv(yi, vi, random=~1|district/school, data=ko, control=list(optimizer="optim", optmethod="L-BFGS-B"))),
 m2=quote(rma.mv(yi, vi, mods=~yrc, random=~1|study/esid, data=as2, control=list(optimizer="L-BFGS-B"))),
 m3=quote(rma.mv(yi, vi, random=~1|study/esid, data=as2, method="ML", control=list(optimizer="optim", optmethod="Nelder-Mead", maxit=1000))),
 m4=quote(rma.mv(yi, vi, random=~1|district/school, data=ko, control=list(optimizer="BFGS"))),
 m5=quote(rma.mv(yi, vi, mods=~yrc, random=~1|district/school, data=ko, method="ML", control=list(optimizer="optim", optmethod="CG", maxit=500))),
 m6=quote(rma.mv(yi, vi, random=~1|study/esid, data=as2, control=list(optimizer="optim", optmethod="L-BFGS-B", factr=1e5, pgtol=1e-8))),
 m7=quote(rma.mv(yi, vi, random=~1|district/school, data=ko, control=list(optimizer="optim", optmethod="L-BFGS-B", maxit=2))),
 m8=quote(rma.mv(yi, vi, random=~1|district/school, data=ko, control=list(optimizer="hjk"))),
 m9=quote(rma.mv(yi, vi, random=~1|district/school, data=ko, control=list(optimizer="lbfgsb3c"))),
 m10=quote(rma.mv(yi, vi, random=~1|district/school, data=ko, control=list(optimizer="BBoptim"))),
 m11=quote(rma.mv(yi, vi, random=~1|district/school, data=ko, control=list(optimizer="Rcgmin"))))
O$mv <- list()
for (id in names(mvcases)) { x <- capt(eval(mvcases[[id]])); r <- x$r
  O$mv[[id]] <- if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=x$w) else
    list(ok=TRUE, beta=hx(r$beta), se=hx(r$se), sigma2=hx(r$sigma2), ll=hx(c(logLik(r))), warnings=x$w) }
# ---- 4. predict() of GEN / GDIAG fits, ranef (matrix), predict(newmods=) on beta= fits
gencases <- list(
 p1=quote(rma.mv(yi, vi, random=~yrc|district, struct="GEN", data=ko)),
 p2=quote(rma.mv(yi, vi, mods=~yrc, random=~yrc|district, struct="GEN", data=ko)),
 p3=quote(rma.mv(yi, vi, mods=~outcome-1, random=~outcome|study, struct="GEN", data=ka, method="ML")),
 p4=quote(rma.mv(yi, vi, random=~yrc||district, struct="GDIAG", data=ko)),
 p5=quote(rma.mv(yi, vi, mods=~yrc, random=~yrc|district, struct="GEN", data=ko, method="ML", test="t")),
 p6=quote(rma.mv(yi, vi, random=~outcome||study, struct="GDIAG", data=ka, method="ML", test="t")))
O$gen <- list()
for (id in names(gencases)) { x <- capt(eval(gencases[[id]])); r <- x$r
  if (inherits(r, "error")) { O$gen[[id]] <- list(ok=FALSE, msg=conditionMessage(r)); next }
  pr <- predict(r); rf <- ranef(r)
  O$gen[[id]] <- list(ok=TRUE, pnames=names(pr), pred=hx(pr$pred), se=hx(pr$se), ci.lb=hx(pr$ci.lb), ci.ub=hx(pr$ci.ub),
     has_pi=!is.null(pr$pi.lb), has_cr=!is.null(pr$cr.lb), has_pise=!is.null(pr$pi.se), pi.dist=pr$pi.dist, ddf=hx(pr$ddf),
     rclass=class(rf), rdim=dim(rf), rrn=rownames(rf), rcn=colnames(rf), rval=hx(c(rf))) }
betacases <- list(
 q1=quote(rma.mv(yi, vi, mods=~yrc, random=~1|district/school, data=ko, beta=c(0.1, NA))),
 q2=quote(rma.mv(yi, vi, mods=~yrc, random=~1|district/school, data=ko, beta=c(NA, 0.2), test="t")),
 q3=quote(rma.mv(yi, vi, mods=~yrc, random=~1|study/esid, data=as2, beta=c(0.2, NA))),
 q4=quote(rma.mv(yi, vi, mods=~yrc, random=~yrc|district, struct="GEN", data=ko, beta=c(0.1, NA))),
 q5=quote(rma.mv(yi, vi, mods=~yrc+deltype, random=~1|study/esid, data=as2, beta=c(0.2, NA, NA, NA), test="t")))
O$beta <- list()
nmods <- list(1, c(0, 1), matrix(c(1, 2), ncol=1), c(1, 2), matrix(c(1, 1, 0, 1), 2), c(0.5, 1, 2))
for (id in names(betacases)) { r <- eval(betacases[[id]]); O$beta[[id]] <- list()
  for (j in seq_along(nmods)) { z <- capt(predict(r, newmods=nmods[[j]])); rr <- z$r
    O$beta[[id]][[j]] <- if (inherits(rr, "error")) list(ok=FALSE, msg=conditionMessage(rr)) else list(ok=TRUE, pred=hx(rr$pred), se=hx(rr$se)) } }
# ---- 5. llplot("GEN", subset=)
rbd <- dat.raudenbush1985
llc <- list(
 l1=quote(llplot(measure="GEN", yi=yi, vi=vi, data=rbd, subset=1:10, xvals=50, xlim=c(-1, 1))),
 l2=quote(llplot(measure="GEN", yi=rbd$yi, vi=rbd$vi, subset=c(2, 4, 6), xvals=40)),
 l3=quote(llplot(measure="GEN", yi=yi, vi=vi, data=rbd, subset=yi > 0, xvals=30)),
 l4=quote(llplot(measure="GEN", yi=yi, vi=vi, data=rbd, subset=1:5, lty=c(1, 2), xvals=30)),
 l5=quote(llplot(measure="GEN", yi=yi, vi=vi, data=rbd, subset=1:5, col=c("red", "blue", "green"), xvals=30)),
 l6=quote(llplot(measure="GEN", yi=yi, vi=vi, data=rbd, subset=c(1, 99), xvals=30)),
 l7=quote(llplot(measure="GEN", yi=yi, vi=vi, data=rbd, xvals=30, lty=2)))
O$ll <- list()
for (id in names(llc)) { x <- capt(eval(llc[[id]])); r <- x$r
  O$ll[[id]] <- if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r)) else list(ok=TRUE) }
write_json(O, "oracle-jlgap4.json", auto_unbox=TRUE, digits=NA, null="null", na="string")
cat("written\n")
