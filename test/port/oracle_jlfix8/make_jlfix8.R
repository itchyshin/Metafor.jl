# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for the points found outside the claims by the independent check of runtests_jlfix7.jl
# (planning/overnight/JLFIX7-VERIFY.md):
#   1. cumul() of rma.mh() fits with IRR and IRD (person-time data): plain, order, decreasing, collapse, transf, subset,
#      digits, a table with no events
#   3. an explicit digits= in regtest(), ranktest(), matreg() and selmodel()
#   4. poly() of degree 1 (named, positional, default, raw and orthogonal): the coefficient name
#   6. predict() of a model with one moderator and named newmods: the names are the row labels
#   7. predict() with newmods named in part: read by position
#   and, for the two deliberate differences written in COMPATIBILITY.md, R's own result:
#   2. funnel(yi, vi, yaxis="wi") with a missing vi (R stops)
#   5. the full-rank check for yi ~ year + I(year^2) (dat.hackshaw1998: R fits; dat.bcg: R stops)
# For every case the JSON holds R's error message or the values compared, and the text R prints.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix8.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
rec <- function(expr, f) {
   r <- tryCatch(suppressWarnings(expr), error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r)) else c(list(ok=TRUE), f(r))
}
txt <- function(x) capture.output(print(x))
out <- list(version=as.character(packageVersion("metafor")))

# 1. cumul() of rma.mh() with IRR and IRD
hart <- dat.hart1999
pt <- data.frame(x1i=c(5, 0, 2, 14, 7, 3, 11, 0, 1, 8), t1i=c(210, 480, 95, 520, 300, 160, 610, 250, 88, 400),
                 x2i=c(8, 0, 5, 9, 10, 1, 15, 4, 3, 12), t2i=c(190, 510, 100, 495, 310, 150, 590, 260, 92, 380),
                 yr=c(3, 1, 2, 2, 5, 4, 1, 3, 2, 5))
cumf <- function(r) list(k=nn(r$k), estimate=nn(r$estimate), se=nn(r$se), zval=nn(r$zval), pval=nn(r$pval), ci.lb=nn(r$ci.lb),
                         ci.ub=nn(r$ci.ub), Q=nn(r$Q), Qp=nn(r$Qp), I2=nn(r$I2), H2=nn(r$H2), slab=as.character(r$slab), text=txt(r))
nn <- function(v) num(v)
mh <- function(m, d, ...) rma.mh(measure=m, x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=d, ...)
out$cumul <- list(
   hart_irr       = rec(cumul(mh("IRR", hart)), cumf),
   hart_ird       = rec(cumul(mh("IRD", hart)), cumf),
   hart_irr_order = rec(cumul(mh("IRR", hart), order=hart$year), cumf),
   hart_ird_dec   = rec(cumul(mh("IRD", hart), order=hart$year, decreasing=TRUE), cumf),
   hart_irr_coll  = rec(cumul(mh("IRR", hart), order=hart$year, collapse=TRUE), cumf),
   hart_irr_exp   = rec(cumul(mh("IRR", hart), transf=TRUE), cumf),
   hart_irr_sub   = rec(cumul(mh("IRR", hart, subset=-2), order=hart$year), cumf),
   hart_ird_dig   = rec(cumul(mh("IRD", hart, digits=2)), cumf),
   hart_irr_arg   = rec(cumul(mh("IRR", hart), digits=3), cumf),
   pt_irr         = rec(cumul(mh("IRR", pt)), cumf),
   pt_ird         = rec(cumul(mh("IRD", pt)), cumf),
   pt_irr_order   = rec(cumul(mh("IRR", pt), order=pt$yr), cumf),
   pt_ird_coll    = rec(cumul(mh("IRD", pt), order=pt$yr, collapse=TRUE), cumf),
   pt_irr_nodrop  = rec(cumul(mh("IRR", pt, drop00=FALSE, add=0.5, to="all")), cumf))
out$pt <- lapply(pt, nn)

# 3. digits= in the call
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
r3 <- rma(yi, vi, data=dat, digits=3)
r0 <- rma(yi, vi, data=dat)
rm <- rma(yi, vi, mods = ~ ablat, data=dat)
Rs <- matrix(c(1, 0.3, 0.5, 0.3, 1, 0.2, 0.5, 0.2, 1), 3, 3)
Vs <- diag(c(0.010, 0.012, 0.011))
out$digits <- list(
   regtest_fit5   = txt(regtest(r3, digits=5)),
   regtest_def2   = txt(regtest(r0, digits=2)),
   regtest_lm1    = txt(regtest(r0, model="lm", predictor="vi", digits=1)),
   regtest_mod6   = txt(regtest(rm, digits=6)),
   regtest_vec2   = txt(regtest(dat$yi, dat$vi, digits=2)),
   regtest_named  = txt(regtest(r3, digits=c(est=1))),
   ranktest_fit2  = txt(ranktest(r3, digits=2)),
   ranktest_def6  = txt(ranktest(r0, digits=6)),
   ranktest_vec1  = txt(ranktest(dat$yi, dat$vi, digits=1)),
   matreg_n2      = txt(matreg(3, c(1, 2), R=Rs, n=40, digits=2)),
   matreg_n6      = txt(matreg(1, 3, R=Rs, n=25, digits=6)),
   matreg_V3      = txt(matreg(3, c(1, 2), R=Rs, V=Vs, digits=3)),
   matreg_sum2    = txt(summary(matreg(3, c(1, 2), R=Rs, n=40, digits=2))),
   sel_log2       = txt(selmodel(r3, type="logistic", digits=2)),
   sel_step2      = txt(selmodel(r0, type="stepfun", steps=c(0.05, 0.10), digits=2)),
   sel_pred2      = txt(predict(selmodel(r3, type="logistic", digits=2))))

# 4. poly() of degree 1
pfit <- function(r) list(beta=nn(r$beta), se=nn(r$se), tau2=nn(r$tau2), names=rownames(r$beta))
out$poly <- list(
   named_raw  = rec(rma(yi ~ poly(ablat, degree=1, raw=TRUE), vi, data=dat), pfit),
   pos_raw    = rec(rma(yi ~ poly(ablat, 1, raw=TRUE), vi, data=dat), pfit),
   named_orth = rec(rma(yi ~ poly(ablat, degree=1), vi, data=dat), pfit),
   pos_orth   = rec(rma(yi ~ poly(ablat, 1), vi, data=dat), pfit),
   default    = rec(rma(yi ~ poly(ablat), vi, data=dat), pfit),
   with_year  = rec(rma(yi ~ poly(ablat, degree=1, raw=TRUE) + year, vi, data=dat), pfit),
   two_terms  = rec(rma(yi ~ poly(ablat, 1, raw=TRUE) + poly(year, 2, raw=TRUE), vi, data=dat), pfit))

# 6, 7. predict() with named newmods
pf <- function(p) list(pred=nn(p$pred), se=nn(p$se), ci.lb=nn(p$ci.lb), ci.ub=nn(p$ci.ub), pi.lb=nn(p$pi.lb), pi.ub=nn(p$pi.ub),
                       slab=as.character(p$slab), text=txt(p))
r1 <- rma(yi, vi, mods = ~ year, data=dat)
r1n <- rma(yi, vi, mods = ~ 0 + ablat, data=dat)
bd <- dat.bangertdrowns2004
r4 <- rma(yi, vi, mods = ~ grade + length + minutes + meta, data=bd)
out$named <- list(
   one_ab      = rec(predict(r1, newmods=c(a=1985, b=1990)), pf),
   one_year    = rec(predict(r1, newmods=c(year=1990)), pf),
   one_three   = rec(predict(r1, newmods=c(early=1950, mid=1965, late=1980), transf=exp), pf),
   one_noint   = rec(predict(r1n, newmods=c(north=50, south=-20)), pf),
   one_partial = rec(predict(r1, newmods=c(a=1985, 1990)), pf),
   part_four   = rec(predict(r4, newmods=c(grade=2, 10, minutes=30, meta=1)), pf),
   part_first  = rec(predict(r4, newmods=c(4, length=5, 20, 0)), pf),
   part_transf = rec(predict(r4, newmods=c(grade=2, 10, minutes=30, meta=1), transf=exp), pf))

# 2. funnel(yi, vi, yaxis="wi") with a missing vi: R stops (the check any(vi <= 0) runs before the missing are removed)
yi <- c(0.41, -0.12, 0.77, 0.05, 0.28); vi <- c(0.090, 0.031, NA, 0.054, 0.047)
pdf(NULL)
out$funnel_wi <- list(
   na_vi  = rec(funnel(yi, vi, yaxis="wi"), function(r) list(x=nn(r$x), y=nn(r$y))),
   na_yi  = rec(funnel(c(0.41, NA, 0.77, 0.05, 0.28), c(0.090, 0.031, 0.21, 0.054, 0.047), yaxis="wi"), function(r) list(x=nn(r$x), y=nn(r$y))),
   yi=nn(yi), vi=nn(vi))
dev.off()

# 5. the full-rank check (bound 1e-7 on the eigenvalues of X'X)
hk <- dat.hackshaw1998
ffit <- function(r) list(beta=nn(r$beta), se=nn(r$se), tau2=nn(r$tau2), names=rownames(r$beta))
X <- cbind(1, hk$year, hk$year^2)
out$fullrank <- list(
   hk_quad   = rec(rma(yi, vi, mods = ~ year + I(year^2), data=hk), ffit),
   hk_poly   = rec(rma(yi, vi, mods = ~ poly(year, degree=2, raw=TRUE), data=hk), ffit),
   hk_evtol  = rec(rma(yi, vi, mods = ~ year + I(year^2), data=hk, control=list(evtol=1e-10)), ffit),
   bcg_quad  = rec(rma(yi, vi, mods = ~ year + I(year^2), data=dat), ffit),
   hk_ev_R   = nn(min(eigen(crossprod(X), symmetric=TRUE, only.values=TRUE)$values)))

writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", pretty=TRUE), "oracle-jlfix8.json")
