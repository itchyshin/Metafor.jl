# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for the points of the final audit of the Julia package (FINALAUDIT-julia.md):
#   1. fits made with 'subset': robust() (cluster with one value per row of the original data, and R's error for one per
#      row of the fit; rma.uni and rma.mv), forest(order=, slab=, ilab=, pch=, colout=), regplot() with a subset and a
#      missing value, regtest(ni=), labbe() of an rma.mh fit with a study dropped by drop00 or left out by subset
#   2. vcov(type="resid") of an rma.mv fit; fsn(), ranktest(), regtest(), tes(), hettest() with 'data' and 'subset';
#      anova(btt=list(2, 3:4)); summary(digits=)
#   3. confint() of a selection model with 'type' (R: "Extra argument ... disregarded."), control=list(trace=NULL) for a
#      location-scale model and an rma.mv model (R stops), rma.glmm() with a column that 'data' does not have
#   5. funnel(yi, vi, yaxis="wi") with the study whose vi is missing left out of the data (the values the Julia funnel()
#      now gives when it removes that study)
#   6. selmodel() when delta sits at its bound: estimates and standard errors (COMPATIBILITY.md)
#   7. a sweep of vector arguments over fits made with 'subset' (forest, regplot, funnel, radial, baujat, labbe,
#      leave1out, cumul, cooks.distance, rstudent, dfbetas, influence)
# Plot functions run inside the trace harness of ../oracle_forest_jlfix1/trace-lib.R, which records the text() and points()
# calls R makes. For every case the JSON holds R's error message or the values compared.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix9.R
source("../oracle_forest_jlfix1/trace-lib.R"); E <- mk_env()
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
rec <- function(expr, f) {
   r <- tryCatch(suppressWarnings(expr), error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r)) else c(list(ok=TRUE), f(r))
}
txt <- function(x) capture.output(print(x))
# warnings of a call, then its value through f
recw <- function(expr, f) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
# the study rows of a traced forest(): labels and y of the text() call at pos 4 with k labels, the annotations (pos 2),
# and the pch and x of the points() call of the estimates
forest_rows <- function(r) {
   tx <- Filter(function(t) t$fn == "text" && identical(t$args$pos, 4) && length(t$args$labels) > 1, r$trace)[[1]]
   k <- length(tx$args$labels)
   il <- Filter(function(t) t$fn == "text" && is.null(t$args$pos) && length(t$args$labels) == k, r$trace)
   an <- Filter(function(t) t$fn == "text" && identical(t$args$pos, 2) && length(t$args$labels) == k + 1, r$trace)
   pt <- Filter(function(t) t$fn == "points" && length(t$args$x) == 1 && is.element(unlist(t$args$y), unlist(tx$args$y)), r$trace)
   list(slab=unlist(tx$args$labels), rows=unlist(tx$args$y),
        ilab=if (length(il)) as.character(unlist(il[[1]]$args$labels)) else NULL,
        anno=if (length(an)) unlist(an[[1]]$args$labels)[1:k] else NULL,
        pch=num(sapply(pt, function(t) unlist(t$args$pch))), x=num(sapply(pt, function(t) unlist(t$args$x))))
}
fr <- function(...) { r <- tryCatch(run_traced(E, "forest.rma", ...), error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r)) else c(list(ok=TRUE), forest_rows(r)) }
out <- list(version=as.character(packageVersion("metafor")))

# ---------------------------------------------------------------------------------------------------------------
# data
d8 <- data.frame(yi=c(0.1, 0.3, 0.2, 0.25, 0.5, 0.4, 0.05, 0.33), vi=c(.1, .2, .15, .12, .3, .25, .11, .09),
                 x=c(1, 2, 3, 4, 5, 6, 7, 8), cl=c(1, 1, 2, 2, 3, 3, 4, 4), ni=c(40, 55, 32, 80, 21, 60, 45, 70))
sub8 <- c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE)
d8na <- d8; d8na$x[3] <- NA
d12 <- data.frame(yi=c(0.12, 0.35, -0.05, 0.41, 0.22, 0.18, 0.30, 0.02, 0.27, 0.15, 0.44, 0.09),
                  vi=c(0.020, 0.035, 0.050, 0.041, 0.030, 0.025, 0.044, 0.038, 0.029, 0.052, 0.033, 0.047),
                  x=c(1.2, 2.1, 0.4, 3.3, 2.0, 1.7, 2.8, 0.9, 2.4, 1.1, 3.0, 0.6),
                  cl=c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6), id=1:12)
d12na <- d12; d12na$yi[5] <- NA
dat6 <- data.frame(study=paste("Study", 1:6), yi=c(0.10, 0.30, 0.20, 0.25, 0.50, 0.40),
                   vi=c(0.10, 0.20, 0.15, 0.12, 0.30, 0.25), year=c(2001, 2002, 2003, 2004, 2005, 2006),
                   oy=c(2004, 2001, 2006, 2002, 2005, 2003), grp=c(1, 2, 1, 2, 1, 2))
mhd <- data.frame(ai=c(5, 0, 3, 8, 2, 6, 4, 7), bi=c(45, 30, 47, 42, 48, 44, 46, 43),
                  ci=c(8, 0, 6, 9, 5, 7, 8, 9), di=c(42, 30, 44, 41, 45, 43, 42, 41))
dm <- data.frame(yi=c(0.4457, 0.3699, 0.603, NA, 0.5592, 0.9884, 0.5208, -0.1952, 1.1045, 0.5831, -0.2551, 0.5796, 0.2041, 0.7891, 0.5484, 0.5201),
                 vi=c(0.2497, 0.0531, 0.1253, 0.188, 0.1631, 0.1271, 0.0243, 0.1876, NA, 0.2383, 0.0659, 0.0985, 0.2482, 0.0779, 0.1761, 0.0217),
                 x=c(13.71, 10.96, 11.2, 8.6, 15.02, 10.86, 11.06, 7.59, 11.34, 11.26, 10.7, NA, 6.91, 9.04, 13.58, 6.89),
                 g=c("a", "b", "c", "b", "a", "b", "c", "b", "a", "b", "c", "b", "a", "b", "c", "b"),
                 tm=rep(c(1, 3), 8), ni=c(78, 92, 60, 75, 74, 75, 99, 86, 63, 73, 70, 85, 97, 77, 79, 74))
out$data <- list(d8=lapply(d8, num), d12=lapply(d12, num), dat6=list(yi=num(dat6$yi), vi=num(dat6$vi), year=num(dat6$year),
                 oy=num(dat6$oy), grp=num(dat6$grp)), mhd=lapply(mhd, num),
                 dm=list(yi=num(dm$yi), vi=num(dm$vi), x=num(dm$x), g=dm$g, tm=num(dm$tm), ni=num(dm$ni)))

# ---------------------------------------------------------------------------------------------------------------
# 1a. robust()
rob <- function(r) list(beta=num(r$beta), se=num(r$se), zval=num(r$zval), pval=num(r$pval), ci.lb=num(r$ci.lb), ci.ub=num(r$ci.ub),
                        QM=num(r$QM), QMp=num(r$QMp), n=num(r$n), dfs=num(r$dfs), text=txt(r))
fu <- rma(yi, vi, mods=~x, data=d8, subset=sub8)
fu_na <- rma(yi, vi, mods=~x, data=d8na, subset=-7)
fm <- rma.mv(yi, vi, random=~1|cl, data=d12, subset=1:10)
fm_na <- rma.mv(yi, vi, mods=~x, random=~1|id, data=d12na, subset=c(rep(TRUE, 10), FALSE, TRUE))
out$robust <- list(
   uni_full     = rec(robust(fu, cluster=d8$cl), rob),
   uni_sublen   = rec(robust(fu, cluster=d8$cl[sub8]), rob),
   uni_na_full  = rec(robust(fu_na, cluster=d8$cl, adjust=FALSE), rob),
   uni_na_stata = rec(robust(fu_na, cluster=d8$cl, adjust="Stata"), rob),
   mv_full      = rec(robust(fm, cluster=d12$cl), rob),
   mv_sublen    = rec(robust(fm, cluster=d12$cl[1:10]), rob),
   mv_na_full   = rec(robust(fm_na, cluster=d12$cl), rob))

# 1b. forest() of a fit made with 'subset'
fs <- rma(yi, vi, data=dat6, slab=study, subset=study != "Study 5")
keep <- dat6$study != "Study 5"
fk <- rma(yi, vi, data=dat6[keep, ], slab=study)                       # the same fit made from the kept rows
fs1 <- rma(yi, vi, data=dat6, slab=study, subset=-1)                    # the first row left out: R's mapping is sound here
fk1 <- rma(yi, vi, data=dat6[-1, ], slab=study)
fmv <- rma.mv(yi, vi, random=~1|grp, data=dat6, slab=study, subset=study != "Study 5")
out$forest <- list(
   R_order_year    = fr(fs, order=dat6$year),                        # R's defect: 4 rows, "Study 4" is not drawn
   R_order_oy      = fr(fs, order=dat6$oy),                          # R's defect: R stops
   kept_order_year = fr(fk, order=dat6$year[keep]),                  # the plain meaning
   kept_order_oy   = fr(fk, order=dat6$oy[keep]),
   kept_order_dec  = fr(fk, order=dat6$oy[keep], decreasing=TRUE),
   first_year      = fr(fs1, order=dat6$year),                       # R's index is right here
   kept1_year      = fr(fk1, order=dat6$year[-1]),
   slab            = fr(fs, slab=paste0("s", 1:6)),
   ilab_pch        = fr(fs, ilab=dat6$year, pch=c(15, 16, 17, 18, 19, 20), colout=c("red", "blue", "red", "blue", "red", "blue")),
   order_len       = fr(fs, order=dat6$year[keep]),
   mv_slab         = fr(fmv, slab=paste0("m", 1:6)),
   mv_order_kept   = fr(rma.mv(yi, vi, random=~1|grp, data=dat6[keep, ], slab=study), order=dat6$oy[keep]))

# 1c. regplot() with a subset and a missing moderator value
rg <- function(r) list(slab=as.character(r$slab), ids=num(r$ids), xi=num(r$xi), yi=num(r$yi), pch=num(r$pch), label=as.logical(r$label))
fr8 <- rma(yi, vi, mods=~x, data=d8na, subset=sub8)
pdf(NULL)
out$regplot <- list(
   plain = rec(regplot(fr8), rg),
   pch   = rec(regplot(fr8, pch=1:8, label=c(1, 2, 8)), rg),
   slab  = rec(regplot(fr8, slab=paste0("r", 1:8), label=TRUE), rg),
   lablog= rec(regplot(fr8, label=c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE)), rg))

# 1d. labbe() of rma.mh fits
lb <- function(r) list(x=num(r$x), y=num(r$y), cex=num(r$cex), pch=num(r$pch), ids=num(r$ids), slab=as.character(r$slab))
m00 <- rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhd)
msub <- rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhd, subset=-6)
out$labbe <- list(
   drop00     = rec(labbe(m00), lb),
   drop00_pch = rec(labbe(m00, pch=1:8), lb),
   sub_pch    = rec(labbe(msub, pch=1:8), lb),
   rr_sub     = rec(labbe(rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhd, measure="RR", subset=c(1, 2, 4, 5, 7, 8))), lb))
dev.off()

# 1e. regtest(ni=) of a fit made with 'subset'
rt <- function(r) list(zval=num(r$zval), pval=num(r$pval), est=num(r$est), ci.lb=num(r$ci.lb), ci.ub=num(r$ci.ub), dfs=num(r$dfs))
out$regtest_ni <- list(
   sub    = rec(regtest(rma(yi, vi, data=d8, subset=sub8), predictor="ni", ni=d8$ni), rt),
   sub_na = rec(regtest(rma(yi, vi, data=d12na, subset=-3), predictor="sqrtninv", ni=40 + 3 * (1:12)), rt),
   sublen = rec(regtest(rma(yi, vi, data=d8, subset=sub8), predictor="ni", ni=d8$ni[sub8]), rt))

# ---------------------------------------------------------------------------------------------------------------
# 2a. vcov(type="resid") of rma.mv fits
mvr <- rma.mv(yi, vi, mods=~x, random=~1|cl/id, data=d12)
out$vcov_resid <- list(
   mv      = rec(vcov(mvr, type="resid"), function(v) list(v=num(v), n=nrow(v))),
   mv_na   = rec(vcov(fm_na, type="resid"), function(v) list(v=num(v), n=nrow(v))),
   mv_pass = rec(local({ op <- options(na.action="na.pass"); on.exit(options(op)); vcov(rma.mv(yi, vi, random=~1|cl, data=d12na), type="resid") }),
                 function(v) list(v=num(v), n=nrow(v))),
   robust  = rec(vcov(robust(mvr, cluster=d12$cl), type="resid"), function(v) list(n=nrow(v))))

# 2b. fsn(), ranktest(), regtest(), tes(), hettest() with 'data' and 'subset'
sb <- dm$x > 8                         # logical with an NA (row 12): R counts it as FALSE
fsnf <- function(r) list(fsnum=num(r$fsnum), pval=num(r$pval), meanes=num(r$meanes), est=num(r$est), text=txt(r))
out$bias <- list(
   fsn_ros      = rec(fsn(yi, vi, data=dm, subset=sb), fsnf),
   fsn_orwin    = rec(fsn(yi, vi, data=dm, subset=sb, type="Orwin", target=0.1), fsnf),
   fsn_gen      = rec(fsn(yi, sei=sqrt(vi), data=dm, subset=c(1, 2, 3, 5, 6, 7, 8, 10, 11), type="General"), fsnf),
   fsn_model    = recw(fsn(rma(yi, vi, data=dm), subset=sb), fsnf),
   ranktest     = rec(ranktest(yi, vi, data=dm, subset=sb), function(r) list(tau=num(r$tau), pval=num(r$pval), text=txt(r))),
   ranktest_neg = rec(ranktest(yi, vi, data=dm, subset=-(1:3)), function(r) list(tau=num(r$tau), pval=num(r$pval))),
   regtest      = rec(regtest(yi, vi, data=dm, subset=sb), rt),
   regtest_ni   = rec(regtest(yi, vi, ni=ni, data=dm, subset=sb, predictor="ninv", model="lm"), rt),
   regtest_mod  = recw(regtest(rma(yi, vi, data=dm), subset=sb), rt),
   tes          = rec(tes(yi, vi, data=dm, subset=sb), function(r) list(O=num(r$O), E=num(r$E), OEratio=num(r$OEratio), pval=num(r$pval), theta=num(r$theta), text=txt(r))),
   tes_theta    = rec(tes(yi, vi, data=dm, subset=sb, theta=0.3), function(r) list(O=num(r$O), E=num(r$E), pval=num(r$pval))),
   hettest      = rec(hettest(yi, vi, data=dm, subset=sb, boot=FALSE), function(r) list(stat=num(unlist(r$stat)), pval=num(unlist(r$pval)))),
   hettest_lrt  = rec(hettest(yi, vi, data=dm, subset=-(1:2), test="lrt", boot=FALSE, method="ML"), function(r) list(stat=num(unlist(r$stat)), pval=num(unlist(r$pval)))),
   sub_wrong    = rec(ranktest(yi, vi, data=dm, subset=c(TRUE, FALSE)), function(r) list()))

# 2c. anova(btt=list(...)) and summary(digits=)
rx <- rma(yi, vi, mods=~x + g, data=dm)
out$anova_list <- list(
   two  = rec(anova(rx, btt=list(2, 3:4)), function(r) list(QM=num(sapply(r, function(a) a$QM)), QMp=num(sapply(r, function(a) a$QMp)), text=txt(r))),
   adj  = rec(anova(rx, btt=list(2, 3:4, "gc"), adjust="holm"), function(r) list(QMp=num(sapply(r, function(a) a$QMp)), text=txt(r))),
   rhs  = rec(anova(rx, btt=list(2, 3:4), rhs=1), function(r) list()))
r0 <- rma(yi, vi, data=dm)
out$summary_digits <- list(
   uni2  = rec(summary(r0, digits=2), function(r) list(text=txt(r))),
   uni_v = rec(summary(rx, digits=c(est=2, se=3, test=2, pval=3, ci=2, var=3, sevar=2, fit=2, het=2)), function(r) list(text=txt(r))),
   mv3   = rec(summary(mvr, digits=3), function(r) list(text=txt(r))),
   mh2   = rec(summary(m00, digits=2), function(r) list(text=txt(r))))

# ---------------------------------------------------------------------------------------------------------------
# 3. selmodel confint(type=), control=list(trace=NULL), rma.glmm() column names
ds <- data.frame(yi=c(0.62, 0.35, 0.91, 0.18, 0.48, 0.77, 0.29, 1.05, 0.40, 0.55, 0.12, 0.83, 0.66, 0.24, 0.71, 0.38),
                 vi=c(0.09, 0.04, 0.16, 0.02, 0.06, 0.12, 0.03, 0.20, 0.05, 0.07, 0.02, 0.14, 0.10, 0.03, 0.11, 0.05))
sel <- selmodel(rma(yi, vi, data=ds, method="ML"), type="halfnorm")
cfs <- function(r) list(tau2=num(r[[1]]$random[1, ]), delta=num(r[[2]]$random[1, ]))
out$selconf <- list(
   type   = recw(confint(sel, type="wald"), cfs),
   random = recw(confint(sel, random=FALSE, type="PL"), cfs),
   plain  = recw(confint(sel), cfs))
d16 <- data.frame(yi=c(0.4457, 0.3699, 0.603, 0.21, 0.5592, 0.9884, 0.5208, -0.1952, 1.1045, 0.5831, -0.2551, 0.5796, 0.2041, 0.7891, 0.5484, 0.5201),
                  vi=c(0.2497, 0.0531, 0.1253, 0.188, 0.1631, 0.1271, 0.0243, 0.1876, 0.11, 0.2383, 0.0659, 0.0985, 0.2482, 0.0779, 0.1761, 0.0217),
                  x=c(13.71, 10.96, 11.2, 8.6, 15.02, 10.86, 11.06, 7.59, 11.34, 11.26, 10.7, 9.1, 6.91, 9.04, 13.58, 6.89), tm=rep(c(1, 3), 8))
out$data$d16 <- lapply(d16, num)
lsf <- function(r) list(beta=num(r$beta), alpha=num(r$alpha), se=num(r$se), se.alpha=num(r$se.alpha))
out$control_null <- list(
   ls_trace = rec(rma(yi, vi, mods=~x, scale=~tm, data=d16, control=list(trace=NULL)), lsf),
   ls_plain = rec(rma(yi, vi, mods=~x, scale=~tm, data=d16), lsf),
   mv_trace = rec(rma.mv(yi, vi, random=~1|tm, data=d16, control=list(trace=NULL)), function(r) list()),
   uni_ml   = rec(rma(yi, vi, data=d16, method="ML", control=list(trace=NULL)), function(r) list(beta=num(r$beta), tau2=num(r$tau2))))
dmh <- data.frame(ai=mhd$ai, bi=mhd$bi, ci=mhd$ci, di=mhd$di)
out$glmm_col <- list(
   ai = rec(rma.glmm(measure="OR", ai=foo, bi=bi, ci=ci, di=di, data=dmh), function(r) list()),
   di = rec(rma.glmm(measure="OR", ai=ai, bi=bi, ci=ci, di=bar, data=dmh), function(r) list()),
   x1i = rec(rma.glmm(measure="IRR", x1i=ai, x2i=foo, t1i=bi, t2i=di, data=dmh), function(r) list()))

# ---------------------------------------------------------------------------------------------------------------
# 5. funnel(yaxis="wi"): R's values once the study with the missing vi is left out
yi5 <- c(0.41, -0.12, 0.77, 0.05, 0.28); vi5 <- c(0.090, 0.031, NA, 0.054, 0.047)
pdf(NULL)
out$funnel_wi <- list(
   na_vi    = rec(funnel(yi5, vi5, yaxis="wi"), function(r) list(x=num(r$x), y=num(r$y))),
   dropped  = rec(funnel(yi5[-3], vi5[-3], yaxis="wi"), function(r) list(x=num(r$x), y=num(r$y))),
   sub      = rec(funnel(yi5[c(1, 2, 4)], vi5[c(1, 2, 4)], yaxis="wi"), function(r) list(x=num(r$x), y=num(r$y))),
   yi=num(yi5), vi=num(vi5))
dev.off()

# 6. selmodel() with delta at its bound (dm: every continuous selection function estimates delta near 0)
s0 <- rma(yi, vi, data=dm, method="ML"); sx <- rma(yi, vi, mods=~x, data=dm, method="ML")
smf <- function(r) list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2), se.tau2=num(r$se.tau2), delta=num(r$delta),
                        se.delta=num(r$se.delta), ll=num(logLik(r)))
out$selmodel_bound <- list(
   halfnorm  = rec(selmodel(s0, type="halfnorm"), smf),
   logistic  = rec(selmodel(s0, type="logistic"), smf),
   power     = rec(selmodel(s0, type="power"), smf),
   negexp    = rec(selmodel(s0, type="negexp"), smf),
   halfnormx = rec(selmodel(sx, type="halfnorm"), smf))

# ---------------------------------------------------------------------------------------------------------------
# 7. sweep: vector arguments with one value per row of the original data, on fits made with 'subset' (rows 3 and 8 left
#    out) that also have a missing value (row 5: yi; row 9: the moderator)
d10 <- data.frame(yi=c(0.21, 0.43, 0.10, 0.35, NA, 0.52, 0.18, 0.39, 0.27, 0.48),
                  vi=c(0.030, 0.045, 0.060, 0.025, 0.050, 0.070, 0.035, 0.040, 0.055, 0.028),
                  x=c(1.5, 2.2, 0.8, 3.1, 2.6, 1.1, 2.9, 0.5, NA, 1.9), cl=c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5),
                  year=c(2005, 2001, 2009, 2003, 2007, 2002, 2010, 2004, 2008, 2006), ni=c(60, 85, 40, 120, 75, 50, 95, 66, 80, 110),
                  ai=c(4, 7, 2, 9, 5, 3, 8, 6, 4, 7), n1i=c(50, 60, 45, 70, 55, 40, 65, 58, 52, 62),
                  ci=c(8, 9, 5, 12, 7, 6, 11, 9, 8, 10), n2i=c(52, 58, 47, 69, 57, 42, 63, 60, 50, 61))
s10 <- -c(3, 8)
out$data$d10 <- lapply(d10, num)
L <- function(v) as.list(v)
pts <- function(r) { p <- Filter(function(t) t$fn == "points" && length(t$args$x) > 1, r$trace)[[1]]
   list(x=num(unlist(p$args$x)), y=num(unlist(p$args$y)), pch=num(unlist(p$args$pch)), col=as.character(unlist(p$args$col)),
        bg=as.character(unlist(p$args$bg))) }
tr <- function(f, ...) { r <- tryCatch(run_traced(E, f, ...), error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r)) else list(ok=TRUE, ret=r$ret, r=r) }
u10 <- rma(yi, vi, data=d10, subset=s10, slab=paste0("S", 1:10))
x10 <- rma(yi, vi, mods=~x, data=d10, subset=s10)
m10 <- rma.mv(yi, vi, random=~1|cl, data=d10, subset=s10, slab=paste0("S", 1:10))
h10 <- rma.mh(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=d10, subset=s10)
ml10 <- rma(yi, vi, data=d10, subset=s10, method="ML")
six <- c("a", "b", "c", "d", "e", "f", "g", "h", "i", "j")
cols <- c("red", "blue", "green", "orange", "purple", "black", "grey", "brown", "pink", "cyan")
fun <- function(fit, ...) { r <- tr("funnel.rma", fit, ...); if (!r$ok) return(r[c("ok", "msg")])
   c(list(ok=TRUE, rx=num(r$ret$x), ry=num(r$ret$y), slab=as.character(r$ret$slab)), pts(r$r)) }
bau <- function(fit, ...) { r <- tr("baujat.rma", fit, ...); if (!r$ok) return(r[c("ok", "msg")])
   p <- Filter(function(t) t$fn == "points", r$r$trace)[[1]]
   list(ok=TRUE, x=num(r$ret$x), y=num(r$ret$y), ids=num(r$ret$ids), pch=num(unlist(p$args$pch))) }
l1 <- function(r) list(estimate=num(r$estimate), se=num(r$se), slab=as.character(r$slab))
cu <- function(r) list(estimate=num(r$estimate), se=num(r$se), slab=as.character(r$slab))
pdf(NULL)
out$sweep <- list(
   forest_uni_slab   = fr(u10, slab=six),
   forest_uni_vec    = fr(u10, ilab=d10$year, pch=1:10, psize=seq(0.5, 2.3, by=0.2), colout=cols),
   forest_mv_vec     = fr(m10, slab=six, pch=1:10, ilab=d10$ni),
   forest_mh_vec     = fr(h10, slab=six, pch=1:10),
   forest_mods_vec   = fr(x10, slab=six, pch=1:10),
   regplot_vec       = rec(regplot(x10, pch=1:10, psize=seq(1, 1.9, by=0.1), col=cols, bg=cols, slab=six, label=c(1, 4, 10)),
                           function(r) c(rg(r), list(psize=num(r$psize), col=as.character(r$col), bg=as.character(r$bg)))),
   funnel_uni_vec    = fun(u10, pch=1:10, col=cols, bg=cols, slab=six),
   funnel_mv_vec     = fun(m10, pch=1:10),
   funnel_mods_vec   = fun(x10, pch=1:10, col=cols),
   baujat_symbol     = bau(u10, symbol=1:10),
   labbe_vec         = rec(labbe(h10, pch=1:10, psize=seq(1, 1.9, by=0.1), col=cols, bg=cols),
                           function(r) c(lb(r), list(col=as.character(r$col), bg=as.character(r$bg)))),
   leave1out_cl      = rec(leave1out(u10, cluster=d10$cl), l1),
   cumul_order       = rec(cumul(u10, order=d10$year), cu),
   cumul_mh_order    = rec(cumul(h10, order=d10$year), cu),
   cooks_mv_cl       = rec(cooks.distance(m10, cluster=d10$cl), function(r) list(v=num(r))),
   rstudent_mv_cl    = rec(rstudent(m10, cluster=d10$cl), function(r) list(resid=num(r$obs$resid), z=num(r$obs$z), X2=num(r$cluster$X2))),
   dfbetas_mv_cl     = rec(dfbetas(m10, cluster=d10$cl), function(r) list(v=num(unlist(r)))),
   selmodel_pval     = rec(selmodel(ml10, type="stepfun", steps=c(0.05, 1), pval=c(0.01, 0.2, 0.5, 0.03, 0.4, 0.04, 0.6, 0.02, 0.3, 0.07)),
                           function(r) list(beta=num(r$beta), delta=num(r$delta), tau2=num(r$tau2))),
   selmodel_pval_len = rec(selmodel(ml10, type="stepfun", steps=c(0.05, 1), pval=c(0.01, 0.2, 0.03, 0.4, 0.04, 0.6, 0.3, 0.07)),
                           function(r) list()))
dev.off()

writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", pretty=TRUE), "oracle-jlfix9.json")
