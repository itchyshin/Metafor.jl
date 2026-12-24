# Expected values for runtests_chained_calls_23dec.jl: R 4.6.0, metafor 5.3-4. Run: Rscript make_oracle.R > oracle.tsv
suppressMessages(library(metafor)); pdf(NULL)
o <- function(key, x) { cat(key, paste(if (is.character(x)) x else sprintf("%.15g", as.numeric(x)), collapse="|"), sep="\t"); cat("\n") }
e <- function(key, expr) o(key, tryCatch({ expr; "no error" }, error=function(e) gsub("[\n\t]", " ", conditionMessage(e))))
w <- function(key, expr) { ws <- character(0); withCallingHandlers(expr, warning=function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") }); o(key, gsub("\n", " ", if (length(ws)) ws else "none")) }
quiet <- suppressWarnings
fit <- function(key, r) { o(paste0(key, ".beta"), r$beta); o(paste0(key, ".se"), r$se); o(paste0(key, ".slab"), as.character(r$slab)); o(paste0(key, ".measure"), r$measure) }
bcg <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, slab=author)

# conv.*(), to.long(), to.wide() results as data
pr <- escalc("PR", xi=xi, ni=ni, data=dat.pritz1997, slab=authors)
cd <- conv.delta(yi=yi, vi=vi, data=pr, transf=transf.logit)
fit("cd", rma(yi, vi, data=cd)); o("cd.regni", regtest(rma(yi, vi, data=cd), predictor="ni")$zval); o("cd.sum.zi", summary(cd)$zi); o("cd.names", names(cd))
fit("cdvec", rma(cd$yi, cd$vi)); o("cdvec.regni", regtest(rma(cd$yi, cd$vi), predictor="ni")$zval)
cv <- conv.delta(yi=pr$yi, vi=pr$vi, transf=transf.logit); o("cv.regni", regtest(rma(yi, vi, data=cv), predictor="ni")$zval)
or1 <- escalc("OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg); s1 <- summary(or1, transf=exp); or1$yi[c(2,5)] <- NA; or1$vi[c(2,5)] <- NA
or1$or <- s1$yi; or1$lb <- s1$ci.lb; or1$ub <- s1$ci.ub; co <- conv.wald(out=or, ci.lb=lb, ci.ub=ub, data=or1, transf=log)
fit("co", rma(yi, vi, data=co)); o("co.regni", regtest(rma(co$yi, co$vi), predictor="ni")$zval)
b2 <- bcg; b2$yi[c(2,5)] <- NA; o("setna.slab", quiet(rma(yi, vi, data=b2))$slab); o("setna.regni", quiet(regtest(rma(yi, vi, data=b2), predictor="ni"))$zval)
d <- data.frame(or=c(0.5, 0.8, 1.2), lb=c(0.3, 0.5, 0.7), ub=c(0.83, 1.28, 2.06), n=c(100, 200, 300))
cw <- conv.wald(out=or, ci.lb=lb, ci.ub=ub, n=n, data=d, transf=log)
fit("cw", rma(yi, vi, data=cw)); o("cw.regni", regtest(rma(yi, vi, data=cw), predictor="ni")$zval); o("cw.sum.pval", summary(cw)$pval)
d2 <- data.frame(ori=c(NA, 1.5), ri=c(0.2, NA), ni=c(100, 200), n1i=c(50, 100), n2i=c(40, 90))
o("c2.yi", escalc("OR", ai=ai, bi=bi, ci=ci, di=di, data=conv.2x2(ori=ori, ri=ri, ni=ni, n1i=n1i, n2i=n2i, data=d2))$yi)
d5 <- data.frame(min=c(2, 1), med=c(6, 5), max=c(14, 12), n=c(20, 35))
o("c5.vi", escalc("MN", mi=mean, sdi=sd, ni=n, data=conv.fivenum(min=min, median=med, max=max, n=n, data=d5))$vi)
L <- to.long("MD", m1i=m1i, sd1i=sd1i, n1i=n1i, m2i=m2i, sd2i=sd2i, n2i=n2i, data=dat.normand1999)
o("long.names", names(L)); el <- escalc("MN", mi=mean, sdi=sd, ni=n, data=L); o("long.enames", names(el)); o("long.yi", el$yi)
r <- rma.mv(yi, vi, mods=~factor(group), random=~1|study, data=el); o("long.beta", r$beta)
s <- dat.senn2013[c(1,4,3,2,5,6)]
W <- to.wide(s, study="study", grp="treatment", ref="placebo", grpvars=4:6)
W <- escalc("MD", m1i=mi.1, sd1i=sdi.1, n1i=ni.1, m2i=mi.2, sd2i=sdi.2, n2i=ni.2, data=W)
cm <- contrmat(W, grp1="treatment.1", grp2="treatment.2")
V <- vcalc(vi, cluster=study, grp1=treatment.1, grp2=treatment.2, w1=ni.1, w2=ni.2, data=W)
o("wide.cnames", names(cm)); o("wide.V", V[1:6,1:6])
X <- as.matrix(cm[, c("acarbose", "benfluorex", "metformin")])
X <- as.matrix(cm[, c("acarbose", "benfluorex", "metformin")]); o("wide.fit", rma.mv(yi, V, mods=X, random=~comp|study, rho=1/2, data=cm)$beta)
b <- cbind(bcg[,1:2], bcg[,c("yi","vi")]); o("cbind.beta", rma(yi, vi, data=b)$beta); e("novi", rma(yi, vi, data=bcg[,1:3]))

# SMD values above 2: the warning also comes from rma() (once for each vector of outcomes)
w("smd", { rma(c(2.5, 0.3, 0.8), c(0.1, 0.1, 0.1), measure="SMD"); rma(c(2.5, 0.3, 0.8), c(0.1, 0.1, 0.1), measure="SMD") })

# list.rma: digits and cr.lb / cr.ub after `[`; labels from a numeric column
p <- predict(rma(yi, vi, mods=~ablat, data=bcg), transf=exp)
o("sub.pred", capture.output(print(p[c(1,3)]))); cu <- cumul(rma(yi, vi, data=bcg, digits=2)); o("sub.cumul", capture.output(print(cu[c(1,3,5)])))
o("sub.l1o.mh", capture.output(print(leave1out(rma.mh(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, digits=2))[1:2])))
o("slab.num", as.character(rma.mv(yi, vi, data=dat.konstantopoulos2011[1:5,], slab=study)$slab))
o("slab.dbl", as.character(rma(yi, vi, data=bcg, slab=trial+0.5)$slab))
S <- blsplit(diag(c(1.23456, 2.34567, 3.5)), c(1,1,2), round, 3); o("round", c(S[[1]], S[[2]]))
R <- vec2mat(c(.5,.3,.2)); dimnames(R) <- list(c("a","b","y"), c("a","b","y")); m <- matreg("y", c("a","b"), R=R, n=100); o("matreg.beta", m$tab$beta); o("matreg.names", rownames(m$tab))

# na.action in rma.mh(), rma.peto(), forest(), addpoly(), cumul
tp <- dat.bcg$tpos; tp[2] <- NA; ex <- dat.bcg; ex$tpos <- tp; y3 <- replace(bcg$yi, 3, NA)
f <- quiet(rma(y3, bcg$vi)); mh <- quiet(rma.mh(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=ex))
for (na in c("na.omit", "na.exclude", "na.pass", "na.fail")) {
  options(na.action=na)
  e(paste0(na, ".mh"), quiet(rma.mh(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=ex))); e(paste0(na, ".peto"), quiet(rma.peto(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=ex)))
  z <- tryCatch(forest(f), error=function(e) conditionMessage(e)); if (is.list(z)) { o(paste0(na, ".forest.rows"), z$rows); o(paste0(na, ".forest.ylim"), z$ylim) } else o(paste0(na, ".forest.err"), z)
  z <- tryCatch(forest(mh), error=function(e) conditionMessage(e)); if (is.list(z)) o(paste0(na, ".forest.mh.rows"), z$rows) else o(paste0(na, ".forest.mh.err"), z)
  z <- tryCatch(forest(as.numeric(y3), bcg$vi), error=function(e) conditionMessage(e)); if (is.list(z)) o(paste0(na, ".forest.def.rows"), z$rows) else o(paste0(na, ".forest.def.err"), z)
}
options(na.action="na.omit")

# profile() warnings, baujat() of person-time data, qqnorm()
w("profile", profile(rma(yi, vi, data=bcg, tau2=0.2), steps=5, progbar=FALSE, plot=FALSE))
for (m in c("IRR", "IRD")) { z <- baujat(rma.mh(measure=m, x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=dat.nielweise2008)); o(paste0("baujat.", m, ".x"), z$x); o(paste0("baujat.", m, ".y"), z$y) }
e("qq.all.na", quiet(qqnorm(rma(yi, vi, mods=~ablat, data=bcg, subset=1:3), type="rstudent")))
rs <- rma(yi, vi, scale=~ablat, data=bcg); o("qq.ls", qqnorm(rs, envelope=FALSE)$x)
set.seed(1); z <- { qqnorm(rs, reps=100) }; o("qq.ls.y", z$y)

# robust(), selmodel(), predict()
k <- dat.konstantopoulos2011; r <- rma.mv(yi, vi, random=~1|district/school, data=k)
r1 <- robust(r, cluster=district); r2 <- robust(r1, cluster=district, clubSandwich=TRUE); o("C01.se", r2$se); o("C01.ddf", r2$ddf)
ry <- rma.mv(yi, vi, mods=~year, random=~1|district/school, data=k, test="t"); r2 <- robust(robust(ry, cluster=district), cluster=district, clubSandwich=TRUE); o("C01b.se", r2$se); o("C01b.QM", r2$QM); o("C01b.QMp", r2$QMp)
f0 <- rma(yi, vi, data=bcg); s1 <- selmodel(f0, type="beta"); s2 <- quiet(selmodel(s1, type="logistic")); o("C12.beta", s2$beta); o("C12.delta", s2$delta); o("C12.tau2", s2$tau2)
o("C17", selmodel(rma(yi, vi, mods=~ablat, data=bcg, test="knha"), type="beta")$QMdf)
o("vif.sel", unlist(sapply(vif(selmodel(rma(yi, vi, mods=~ablat+year, data=bcg), type="beta"))$vif, function(z) z$vif)))
o("simple.pi", { z <- predict(r, predtype="simple"); c(z$pi.lb, z$pi.ub) }); o("simple.pi.se", predict(r, predtype="simple")$pi.se); o("simple.mod.pi.se", predict(ry, predtype="simple")$pi.se)
o("simple.mod.new", predict(ry, newmods=c(1980, 1990, 2000), predtype="simple")$pi.se)

q <- predict(rma(yi, vi, data=bcg), transf=transf.exp.int); o("int.names", names(q)); o("int.print", capture.output(print(q)))
q <- predict(r, transf=transf.exp.mode, targs=list(tau2=0.1)); o("int.mv.names", names(q)); o("int.mv", c(q$pred, q$ci.lb, q$ci.ub))

# calls that R refuses
mh <- rma.mh(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg); pe <- rma.peto(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg); sm <- selmodel(rma(yi, vi, mods=~ablat, data=bcg), type="beta")
for (fn in c("leave1out", "cumul", "influence", "dfbetas", "rstandard", "rstudent", "cooks.distance", "hatvalues", "weights", "blup", "ranef", "permutest", "baujat", "radial", "qqnorm", "trimfill", "hc", "gosh", "labbe")) e(paste0("no.sel.", fn), get(fn)(s1))
for (fn in c("baujat", "radial", "labbe", "plot")) e(paste0("no.ls.", fn), get(fn)(rs))
e("no.ls.selmodel", selmodel(rs, type="beta")); e("no.mh.regplot", regplot(mh)); e("no.peto.regplot", regplot(pe)); e("no.selm.funnel", funnel(sm))
e("no.sel.res", residuals(s1, type="rstandard")); e("no.sel.vcov", vcov(s1, type="resid")); e("no.mh.vcov", vcov(mh, type="resid")); e("no.robmv.res", residuals(r1, type="rstudent"))
e("no.anova.classes", anova(r1, ry)); e("C04", predict(robust(r, cluster=district, clubSandwich=TRUE, coef_test="saddlepoint")))
e("acc.permutest", permutest(rma(yi, vi, mods=~ablat-1, data=bcg), iter=20, progbar=FALSE))
