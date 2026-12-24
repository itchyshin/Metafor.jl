# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for the points left open by the independent check of runtests_jlfix5.jl / jlfix6.jl:
#   1. funnel(yi, vi, subset=) (funnel.default) with every kind of subset .chksubset() knows
#   2. an infinite outcome together with a moderator, each estimator of rma.uni() (GENQM needs CompQuadForm: left out)
#   3. corners of .chksubset(): a numeric vector that holds only NA, and Inf / -Inf in a numeric subset
#   4. the same subsets in rma.mh() and rma.peto() (messages when nothing is left)
#   5. escalc("UCOR") for abs(ri) from 1e-7 to 1e-6: where gsl returns the value of 2F1 at x = 1
#   6. points of the docs audit of 1 Dec (cumul() of a fit with subset, digits of a fit, methods for robust() results,
#      named newmods, the options of a new session, poly() with a named degree, matreg() with one predictor,
#      rma.mv(cvvc="varcov"))
# For every case the JSON holds R's error message or the values compared.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix7.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
rec <- function(expr, f) {
   r <- tryCatch(suppressWarnings(expr), error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r)) else c(list(ok=TRUE), f(r))
}
k <- 11
d <- data.frame(
   yi  = c(0.41, -0.12, 0.77, 0.05, NA, 0.93, 0.28, -0.36, 0.60, 0.19, 0.48),
   vi  = c(0.090, 0.031, 0.210, 0.054, 0.120, 0.330, 0.047, 0.160, 0.075, 0.028, 0.140),
   ni  = c(44, 130, 19, 74, 33, 12, 85, 25, 53, 143, 29),
   ai  = c(6, 0, 11, 4, 9, 2, 14, 0, 7, 5, 3),   n1i = c(40, 22, 61, 35, 48, 18, 90, 27, 44, 52, 31),
   ci  = c(9, 0, 7, 8, 12, 5, 10, 3, 4, 11, 6),  n2i = c(42, 25, 58, 33, 50, 20, 88, 26, 47, 49, 30),
   x1i = c(5, 9, 2, 14, 7, 3, 11, 6, 1, 8, 4),   t1i = c(210, 480, 95, 520, 300, 160, 610, 250, 88, 400, 175),
   x2i = c(8, 6, 5, 9, 10, 1, 15, 9, 3, 12, 2),  t2i = c(190, 510, 100, 495, 310, 150, 590, 260, 92, 380, 180))
d$lab <- paste0("S", 1:k)
SUB <- list(
   L_na      = c(TRUE, TRUE, NA, FALSE, TRUE, TRUE, NA, TRUE, TRUE, FALSE, TRUE),
   L_long    = rep(TRUE, 12),
   L_short   = c(TRUE, FALSE, TRUE, TRUE),
   L_one     = TRUE,
   L_oneNA   = NA,
   L_allNA   = rep(NA, 11),
   L_allF    = rep(FALSE, 11),
   N_order   = c(10, 2, 7, 7, 4, 11, 1, 9),
   N_dup     = c(3, 3, 3, 8, 6, 6, 1),
   N_half    = c(0.5, 1.5, 2.5, 6.5, 8.49, 9.51, 4),
   N_neg     = c(-4, -9, -9, -1),
   N_neghalf = c(-1.5, -2.5, -10.6, -0.3),
   N_zero    = c(0, 3, 0, 6, 8, 11, 2),
   N_zeroNA  = c(NA, 0, 5, 6, 7, 9, NA, 1),
   N_allzero = c(0, 0, 0),
   N_above   = c(2, 12),
   N_negabove= c(-12, -3),
   N_mixed   = c(4, -2, 6),
   N_none    = -(1:11),
   N_small   = c(0.2, -0.4, 0.49),
   N_boolnum = c(TRUE, 3, 6, 8, 10, 11),
   N_NAreal  = c(NA_real_, NA_real_, NA_real_),
   N_NAint   = c(NA_integer_, NA_integer_),
   N_NaN     = c(NaN, NaN),
   N_inf     = c(2, 5, Inf),
   N_ninf    = c(-Inf, -3),
   N_infonly = Inf,
   N_infneg  = c(-2, Inf),
   N_infmix  = c(3, -4, Inf),
   N_infNA   = c(NA, Inf, 0),
   N_big     = c(2, 1e10))
fitf <- function(r) list(k=r$k, rows=as.integer(r$ids[r$not.na]), beta=num(r$beta), se=num(r$se), vc=num(if (is.null(r$tau2)) NA else r$tau2))
funf <- function(r) list(x=num(r$x), y=num(r$y), slab=as.character(r$slab))
out <- list(version=as.character(packageVersion("metafor")), data=lapply(d, function(v) if (is.character(v)) v else num(v)), sub=list())
pdf(NULL)
for (n in names(SUB)) { S <- SUB[[n]]
   o <- list()
   o$fun_sei  <- rec(funnel(d$yi, d$vi, subset=S), funf)
   o$fun_ni   <- rec(funnel(d$yi, d$vi, ni=d$ni, subset=S, yaxis="ni", slab=d$lab), funf)
   o$fun_wi   <- rec(funnel(d$yi, sei=sqrt(d$vi), subset=S, yaxis="wi"), funf)
   o$uni      <- rec(rma(yi, vi, data=d, subset=S, method="DL"), fitf)
   o$mh_or    <- rec(rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=d, subset=S), fitf)
   o$mh_irr   <- rec(rma.mh(measure="IRR", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=d, subset=S), fitf)
   o$peto     <- rec(rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=d, subset=S), fitf)
   out$sub[[n]] <- o
}
dev.off()

# 2. an infinite outcome with a moderator
INF <- list(
   p3   = list(yi=c(0.2, 0.7, Inf, -0.1, 0.4, 0.9), vi=c(0.08, 0.15, 0.3, 0.06, 0.2, 0.11), x=c(2, 5, 1, 4, 3, 6)),
   n1   = list(yi=c(-Inf, 0.3, 0.5, 0.8, 0.1, 0.6, 0.2, 0.9), vi=c(0.2, 0.05, 0.09, 0.3, 0.12, 0.07, 0.16, 0.1), x=c(0.5, 1.5, 1.0, 3.5, 2.0, 2.5, 4.0, 3.0)),
   pp   = list(yi=c(Inf, 0.3, 0.5, 0.8, Inf), vi=c(0.2, 0.05, 0.09, 0.3, 0.12), x=c(1, 2, 3, 4, 5)),
   pn   = list(yi=c(0.3, Inf, 0.5, -Inf, 0.8, 0.4, 0.2), vi=c(0.2, 0.05, 0.09, 0.3, 0.12, 0.1, 0.07), x=c(3, 1, 4, 1.5, 5, 9, 2)),
   fin  = list(yi=c(0.2, 0.7, 0.35, -0.1, 0.4, 0.9), vi=c(0.08, 0.15, 0.3, 0.06, 0.2, 0.11), x=c(2, 5, 1, 4, 3, 6)))
METH <- c("EE", "FE", "DL", "HE", "HS", "HSk", "SJ", "SJIT", "DLIT", "PM", "MP", "PMM", "ML", "REML", "EB", "GENQ")
fit2 <- function(r) list(k=r$k, beta=num(r$beta), se=num(r$se), tau2=num(r$tau2), zval=num(r$zval), pval=num(r$pval), ci.lb=num(r$ci.lb),
                         ci.ub=num(r$ci.ub), QE=num(r$QE), QEp=num(r$QEp), QM=num(r$QM), QMp=num(r$QMp), I2=num(r$I2), R2=num(if (is.null(r$R2)) NA else r$R2))
out$inf <- list(cases=lapply(INF, function(c) lapply(c, num)), res=list())
for (cn in names(INF)) { c <- INF[[cn]]
   for (m in METH) {
      a <- list(yi=c$yi, vi=c$vi, mods=cbind(x=c$x), method=m); if (m == "GENQ") a$weights <- 1 / (c$vi + 0.05)
      out$inf$res[[paste(cn, m, sep="|")]] <- rec(do.call(rma, a), fit2)
   }
   # variants of the equal- and fixed-effects fits: no intercept (no R^2, so no lm()), user weights, unweighted, Knapp-Hartung
   for (m in c("EE", "FE")) {
      out$inf$res[[paste(cn, m, "noint", sep="|")]]  <- rec(rma(c$yi, c$vi, mods=cbind(x=c$x), intercept=FALSE, method=m), fit2)
      out$inf$res[[paste(cn, m, "wts", sep="|")]]    <- rec(rma(c$yi, c$vi, mods=cbind(x=c$x), weights=1 / (c$vi + 0.05), method=m), fit2)
      out$inf$res[[paste(cn, m, "unw", sep="|")]]    <- rec(rma(c$yi, c$vi, mods=cbind(x=c$x), weighted=FALSE, method=m), fit2)
      out$inf$res[[paste(cn, m, "knha", sep="|")]]   <- rec(rma(c$yi, c$vi, mods=cbind(x=c$x), test="knha", method=m), fit2)
      out$inf$res[[paste(cn, m, "noint_wts", sep="|")]] <- rec(rma(c$yi, c$vi, mods=cbind(x=c$x, x2=c$x^2), intercept=FALSE, weights=1 / (c$vi + 0.05), method=m), fit2)
   }
   out$inf$res[[paste(cn, "GENQ", "noint", sep="|")]] <- rec(rma(c$yi, c$vi, mods=cbind(x=c$x), intercept=FALSE, weights=1 / (c$vi + 0.05), method="GENQ"), fit2)
}
# 5. escalc("UCOR") around the point where gsl::hyperg_2F1() starts to return its value at x = 1 (1 - x < 1000 * eps)
ri <- c(1e-7, 2e-7, 2.9e-7, 3e-7, 3.5e-7, 4e-7, 4.5e-7, 4.7e-7, 4.71e-7, 4.72e-7, 4.8e-7, 4.9e-7, 6e-7, 8e-7, 1e-6)
g <- expand.grid(ri=c(ri, -ri), ni=c(5, 6, 7, 9))
e <- escalc(measure="UCOR", ri=g$ri, ni=g$ni); eu <- escalc(measure="UCOR", ri=g$ri, ni=g$ni, vtype="UB")
h <- function(x) sprintf("%.17g", as.numeric(x))
out$gsl <- list(ri=h(g$ri), ni=g$ni, yi=h(e$yi), vi=h(e$vi), vi_ub=h(eu$vi), F1=h(gsl::hyperg_2F1(1/2, 1/2, (g$ni - 2) / 2, 1 - g$ri^2)),
                F1at1=h(gsl::hyperg_2F1(1/2, 1/2, (g$ni - 2) / 2, 1)), gsl=as.character(packageVersion("gsl")))
# 6. points of the docs audit (DOCSAUDIT-julia.md, section 6.1), dat.bcg
bcg <- dat.bcg
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg)
txt <- function(expr) capture.output(print(expr))
nn <- function(v) num(v)
A <- list()
A$yi <- nn(dat$yi); A$vi <- nn(dat$vi)
mask <- (1:13) != 4
cumf <- function(r) list(k=length(r$estimate), estimate=nn(r$estimate), se=nn(r$se), zval=nn(r$zval), pval=nn(r$pval), ci.lb=nn(r$ci.lb), ci.ub=nn(r$ci.ub),
                         Q=nn(r$Q), Qp=nn(r$Qp), tau2=nn(if (is.null(r$tau2)) NA else r$tau2), I2=nn(r$I2), H2=nn(r$H2), slab=as.character(r$slab), text=txt(r))
A$cumul <- list(
   logical   = rec(cumul(rma(yi, vi, data=dat, subset=mask)), cumf),
   integer   = rec(cumul(rma(yi, vi, data=dat, subset=c(1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 13))), cumf),
   order     = rec(cumul(rma(yi, vi, data=dat, subset=mask), order=year), cumf),
   orderdec  = rec(cumul(rma(yi, vi, data=dat, subset=c(2, 5, 6, 9, 11, 13), method="DL"), order=ablat, decreasing=TRUE), cumf),
   mh        = rec(cumul(rma.mh(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, subset=mask)), cumf),
   mh_order  = rec(cumul(rma.mh(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, subset=mask), order=year), cumf),
   peto      = rec(cumul(rma.peto(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, subset=-c(1, 13)), order=ablat), cumf),
   badlen    = rec(cumul(rma(yi, vi, data=dat, subset=mask), order=bcg$year[mask]), cumf))
# digits of the fit
r3 <- rma(yi, vi, data=dat, digits=3)
sel3 <- selmodel(r3, type="logistic")
A$digits <- list(
   cumul     = txt(cumul(r3)),
   leave1out = txt(leave1out(r3)),
   confint   = txt(confint(r3)),
   regtest   = txt(regtest(r3)),
   ranktest  = txt(ranktest(r3)),
   blup      = txt(blup(r3)),
   selmodel  = txt(sel3),
   predsel   = txt(predict(sel3)),
   mh2       = txt(rma.mh(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, digits=2)),
   peto1     = txt(rma.peto(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, digits=1)),
   cumul_mh2 = txt(cumul(rma.mh(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, digits=2))),
   l1o_arg5  = txt(leave1out(r3, digits=5)),
   cumul_arg2= txt(cumul(r3, digits=2)),
   l1o_transf= txt(leave1out(rma(yi, vi, data=dat), transf=exp)),
   l1o_transf_names = names(leave1out(rma(yi, vi, data=dat), transf=exp)),
   l1o_names = names(leave1out(rma(yi, vi, data=dat))))
# robust(): extractors and follow-up methods
rm2 <- rma(yi, vi, mods = ~ ablat + year, data=dat)
clus <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7)
rb <- robust(rm2, cluster=clus)
rb0 <- robust(rma(yi, vi, data=dat), cluster=clus, adjust=FALSE)
pf <- function(p) list(pred=nn(p$pred), se=nn(p$se), ci.lb=nn(p$ci.lb), ci.ub=nn(p$ci.ub), pi.lb=nn(p$pi.lb), pi.ub=nn(p$pi.ub), text=txt(p))
af <- function(a) list(QM=nn(a$QM), QMdf=nn(a$QMdf), QMp=nn(a$QMp), text=txt(a))
A$robust <- list(coef=nn(coef(rb)), coefnames=names(coef(rb)), vcov=nn(vcov(rb)), se=nn(se(rb)),
   predict=pf(predict(rb)), predict_new=pf(predict(rb, newmods=c(30, 1970))), predict_mat=pf(predict(rb, newmods=cbind(c(20, 40), c(1950, 1980)))),
   anova=af(anova(rb)), anova_btt=af(anova(rb, btt=2)), anova_X=af(anova(rb, X=c(1, 30, 1970))),
   coef0=nn(coef(rb0)), vcov0=nn(vcov(rb0)), predict0=pf(predict(rb0)), predict0_exp=pf(predict(rb0, transf=exp)))
# predict() with named newmods
pn <- function(...) rec(predict(rm2, ...), pf)
A$named <- list(
   both      = pn(newmods=c(ablat=30, year=1970)),
   swapped   = pn(newmods=c(year=1970, ablat=30)),
   partial   = pn(newmods=c(y=1970, ab=30)),
   matrix    = pn(newmods=cbind(year=c(1950, 1980), ablat=c(20, 40))),
   unknown   = pn(newmods=c(year=1970, latitude=30)),
   missing1  = pn(newmods=c(year=1970)),
   twice     = pn(newmods=c(year=1970, yea=30)),
   unnamed   = pn(newmods=c(30, 1970)))
rm3 <- rma(yi, vi, mods = ~ ablat + tpos + tneg, data=dat)
A$named$ambig <- rec(predict(rm3, newmods=c(ablat=30, t=10, tn=500)), pf)
A$named$sub4  <- rec(predict(rm3, newmods=c(tn=500, abl=30, tp=10)), pf)
A$named$sub3  <- rec(predict(rma(yi, vi, mods = ~ ablat + year + tpos, data=dat), newmods=c(tp=10, yr=1970, at=30)), pf)
# getmfopt(): the options of a new session
A$mfopt <- list(names=names(getmfopt()), check=getmfopt(check), silent=getmfopt(silent), space=getmfopt(space), theme=getmfopt(theme), digits=is.null(getmfopt(digits)))
# poly() with a named degree
pfit <- function(r) list(beta=nn(r$beta), se=nn(r$se), tau2=nn(r$tau2), names=rownames(r$beta))
A$poly <- list(named=rec(rma(yi ~ poly(ablat, degree=2, raw=TRUE), vi, data=dat), pfit), positional=rec(rma(yi ~ poly(ablat, 2, raw=TRUE), vi, data=dat), pfit),
               named3=rec(rma(yi ~ poly(ablat, degree=3, raw=TRUE) + year, vi, data=dat), pfit), named_orth=rec(rma(yi ~ poly(ablat, degree=2), vi, data=dat), pfit))
# matreg() with one predictor given as a number; rma.mv(cvvc="varcov")
dl <- to.long(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.colditz1994, append=FALSE)
dl <- escalc(measure="PLO", xi=out1, mi=out2, data=dl)
dl$group <- factor(dl$group, levels=c(2, 1), labels=c("con", "exp"))
mv <- rma.mv(yi, vi, mods = ~ 0 + group, random = ~ group | study, struct="UN", data=dl, method="ML")
wv <- character(0)
keepw <- function(expr) withCallingHandlers(expr, warning=function(c) { wv <<- c(wv, conditionMessage(c)); invokeRestart("muffleWarning") })
# without control=list(nearpd=TRUE) the Hessian of this fit cannot be inverted: R warns and res$vvc is NA
mvv <- keepw(rma.mv(yi, vi, mods = ~ 0 + group, random = ~ group | study, struct="UN", data=dl, method="ML", cvvc="varcov"))
mvr <- keepw(rma.mv(yi, vi, mods = ~ 0 + group, random = ~ group | study, struct="UN", data=dl, method="REML", cvvc="varcov"))
mvc <- rma.mv(yi, vi, mods = ~ 0 + group, random = ~ group | study, struct="UN", data=dl, method="ML", cvvc=TRUE)
mf <- function(m) list(beta=nn(m$tab$beta), se=nn(m$tab$se), tval=nn(if (is.null(m$tab$tval)) m$tab$zval else m$tab$tval), pval=nn(m$tab$pval), ci.lb=nn(m$tab$ci.lb), ci.ub=nn(m$tab$ci.ub), text=txt(m))
Rs <- matrix(c(1, 0.3, 0.5, 0.3, 1, 0.2, 0.5, 0.2, 1), 3, 3)
A$matreg <- list(long=list(study=as.character(dl$study), group=as.character(dl$group), yi=nn(dl$yi), vi=nn(dl$vi)),
   G=nn(mv$G), beta=nn(coef(mv)), nlev=mv$g.levels.comb.k,
   scalar=rec(matreg(y=2, x=1, R=mv$G, cov=TRUE, means=coef(mv), n=mv$g.levels.comb.k), mf),
   scalar_cor=rec(matreg(3, 2, R=Rs, n=40), mf), scalar_cor2=rec(matreg(1, 3, R=Rs, n=25), mf),
   vvc=nn(mvv$vvc), vvc_dim=dim(mvv$vvc), vvc_names=rownames(mvv$vvc), Gv=nn(mvv$G), betav=nn(coef(mvv)),
   vvc_reml=nn(mvr$vvc), vvc_cor=nn(mvc$vvc), vvc_cor_names=rownames(mvc$vvc),
   vvc_warn=wv, vvc_na=all(is.na(mvv$vvc)), vvc_reml_na=all(is.na(mvr$vvc)))
# forest() with a header of one string: the strings R draws (read from an uncompressed PDF)
pdfstrings <- function(expr) {
   f <- tempfile(fileext=".pdf"); pdf(f, compress=FALSE, useKerning=FALSE); force(expr); dev.off()
   l <- readLines(f, warn=FALSE); unlink(f)
   m <- regmatches(l, regexpr("\\((.*)\\) Tj", l))
   gsub("\\\\([()])", "\\1", sub("^\\((.*)\\) Tj$", "\\1", m))
}
r0 <- rma(yi, vi, data=dat)
h1 <- pdfstrings(forest(r0, header="Author(s) and Year"))
h2 <- pdfstrings(forest(r0, header=TRUE))
h3 <- pdfstrings(forest(r0, header=c("Trial", "RR and interval")))
A$forest <- list(one=h1, true=h2, two=h3)
# plot() of a selection model with col= (one of the '...' that go to lines())
sl <- selmodel(r0, type="beta")
pdf(NULL); p1 <- plot(sl); p2 <- plot(sl, add=TRUE, col="blue", n=200, scale=TRUE); dev.off()
A$selplot <- list(delta=nn(sl$delta), ys=nn(p1$ys[c(1, 250, 500, 750, 1000)]), xs=nn(p1$xs[c(1, 250, 500, 750, 1000)]), n2=nrow(p2), ys2=nn(p2$ys[c(1, 50, 100, 150, 200)]))
out$audit <- A
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", pretty=TRUE), "oracle-jlfix7.json")
tab <- sapply(out$inf$res, function(z) if (z$ok) paste("fit beta", paste(unlist(z$beta), collapse=",")) else z$msg)
print(noquote(cbind(substr(tab, 1, 110))))
for (n in names(SUB)) cat(sprintf("%-10s", n), paste(sapply(out$sub[[n]], function(z) if (z$ok) "ok" else substr(z$msg, 1, 34)), collapse=" | "), "\n")
