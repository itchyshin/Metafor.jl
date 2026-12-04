# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for the findings of JLFIX9-VERIFY.md that this round fixes:
#   1. labbe() of rma.glmm fits made with 'subset': pch, psize, col and bg have one value per row of the original data;
#      labbe(psize=<vector>) when a study has no arm-level outcome (R stops with the message of `$<-.data.frame`)
#   2. selmodel(subset=) with one value per row of the original data (logical, positive and negative row numbers, NA),
#      on fits made with 'subset', with a missing value and with REML (refitted with ML); selmodel(pval=) with NA
#   3. leave1out(cluster=) of rma.mh and rma.peto fits
#   4. anova(btt=<names>) (R: several names are one test per name) and anova(att=<names>)
#   5. confint() of a selection model: the warning about extra arguments, in the order of the call
#   6. control=list(trace=NULL, ...): nlminb() recycles the values left (R fits), optim() stops (R's message)
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix10.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
recw <- function(expr, f) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
rec <- function(expr, f) { r <- recw(expr, f); r$warnings <- NULL; r }
out <- list(version=as.character(packageVersion("metafor")))

# ---------------------------------------------------------------------------------------------------------------
# 1. labbe() of rma.glmm fits made with 'subset'
lb <- function(r) list(x=num(r$x), y=num(r$y), cex=num(r$cex), pch=num(r$pch), col=as.character(r$col), bg=as.character(r$bg),
                       ids=num(r$ids), slab=as.character(r$slab))
bcg <- dat.bcg[, c("tpos", "tneg", "cpos", "cneg")]
nw <- dat.nielweise2008[, c("x1i", "t1i", "x2i", "t2i")]
c13 <- rep(c("red", "blue", "green", "orange"), length.out=13)
c9 <- rep(c("red", "blue", "green"), 3)
lsub <- c(FALSE, rep(TRUE, 11), FALSE)
mhd <- data.frame(ai=c(5, 0, 3, 8, 2, 6, 4, 7), bi=c(45, 30, 47, 42, 48, 44, 46, 43),
                  ci=c(8, 0, 6, 9, 5, 7, 8, 9), di=c(42, 30, 44, 41, 45, 43, 42, 41))
mhna <- mhd; mhna$ai[4] <- NA
out$data <- list(bcg=lapply(bcg, num), nw=lapply(nw, num), mhd=lapply(mhd, num), mhna=lapply(mhna, num))
pdf(NULL)
g_fs  <- rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.FS", subset=-c(3, 7))
g_al  <- rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="CM.AL", subset=lsub)
g_irr <- rma.glmm(measure="IRR", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=nw, subset=-c(2, 5))
g_na  <- rma.glmm(measure="OR", ai=ai, bi=bi, ci=ci, di=di, data=mhna)
out$labbe_glmm <- list(
   fs_plain = rec(labbe(g_fs), lb),
   fs_vec   = rec(labbe(g_fs, pch=1:13, col=c13, bg=rev(c13)), lb),
   fs_short = rec(labbe(g_fs, pch=1:11), lb),
   fs_psize = rec(labbe(g_fs, psize=seq(1, 2.2, by=0.1)), lb),
   al_vec   = rec(labbe(g_al, pch=1:13, col=c13, psize=seq(0.6, 3.0, by=0.2)), lb),
   al_short = rec(labbe(g_al, col=c13[lsub]), lb),
   irr_vec  = rec(labbe(g_irr, pch=c(15:19, 15:18), bg=c9, psize=c(1, 2, 3, 1, 2, 3, 1, 2, 3)), lb),
   na_pch   = rec(labbe(g_na, pch=1:8), lb),
   na_psize = rec(labbe(g_na, psize=1:8), lb))
m00 <- rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhd)
mna <- rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhna, measure="RR")
una <- rma(measure="OR", ai=ai, bi=bi, ci=ci, di=di, data=mhna)
out$labbe_psize <- list(
   mh00  = rec(labbe(m00, psize=1:8), lb),
   mhna  = rec(labbe(mna, psize=1:8), lb),
   unina = rec(labbe(una, psize=1:8), lb),
   mhsub = rec(labbe(rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhna, subset=-1), psize=1:8), lb))
dev.off()

# ---------------------------------------------------------------------------------------------------------------
# 2. selmodel(subset=) and selmodel(pval=) with NA
hk <- dat.hackshaw1998[, c("yi", "vi")]
hkna <- hk; hkna$yi[10] <- NA
out$data$hk <- lapply(hk, num)
smf <- function(r) list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2), delta=num(r$delta), se.delta=num(r$se.delta),
                        k1=num(r$k1), ll=num(logLik(r)), text=txt(r))
s_sub <- rma(yi, vi, data=hk, method="ML", subset=-c(2, 5))
s_na  <- rma(yi, vi, data=hkna, method="ML")
s_reml <- rma(yi, vi, data=hkna, subset=-c(1, 37))
lg <- c(rep(TRUE, 20), NA, rep(FALSE, 3), rep(TRUE, 13))
# (selmodel() is called directly: through a wrapper with '...', R's .getx() cannot evaluate 'subset' after update())
st <- function(expr) recw(expr, smf)
sf <- c(0.05, 1)
pv <- round(seq(0.011, 0.97, length.out=37), 4)
pv_na_out <- pv; pv_na_out[5] <- NA        # row 5 is left out of s_sub
pv_na_in  <- pv; pv_na_in[6] <- NA
out$selmodel_subset <- list(
   sub_pos    = st(selmodel(s_sub, type="stepfun", steps=sf, subset=1:20)),
   sub_neg    = st(selmodel(s_sub, type="stepfun", steps=sf, subset=-(1:5))),
   sub_lg     = st(selmodel(s_sub, type="stepfun", steps=sf, subset=lg)),
   sub_short  = st(selmodel(s_sub, type="stepfun", steps=sf, subset=rep(TRUE, 35))),
   sub_big    = st(selmodel(s_sub, type="stepfun", steps=sf, subset=c(1, 40))),
   sub_mix    = st(selmodel(s_sub, type="stepfun", steps=sf, subset=c(-1, 3))),
   na_pos     = st(selmodel(s_na, type="stepfun", steps=sf, subset=1:30)),
   na_lg      = st(selmodel(s_na, type="stepfun", steps=sf, subset=lg)),
   na_short   = st(selmodel(s_na, type="stepfun", steps=sf, subset=rep(TRUE, 36))),
   reml_neg   = st(selmodel(s_reml, type="stepfun", steps=sf, subset=-(30:37))),   # R refits a REML fit from its k studies
   reml_k     = st(selmodel(s_reml, type="stepfun", steps=sf, subset=-(30:34))),
   halfnorm   = st(selmodel(s_sub, type="halfnorm", subset=-(1:5))),
   pv_na_out  = st(selmodel(s_sub, type="stepfun", steps=sf, pval=pv_na_out)),
   pv_na_in   = st(selmodel(s_sub, type="stepfun", steps=sf, pval=pv_na_in)),
   pv_sub     = st(selmodel(s_sub, type="stepfun", steps=sf, pval=pv, subset=-(1:5))),
   pv=num(pv))

# ---------------------------------------------------------------------------------------------------------------
# 3. leave1out(cluster=) of rma.mh and rma.peto fits
l1 <- function(r) list(estimate=num(r$estimate), se=num(r$se), ci.lb=num(r$ci.lb), Q=num(r$Q), I2=num(r$I2),
                       slab=as.character(r$slab), text=txt(r))
cl8 <- c(1, 1, 2, 2, 3, 3, 4, 4)
cl9 <- c(3, 1, 1, 2, 2, 3, 4, 4, 5)
out$leave1out_cl <- list(
   mh       = rec(leave1out(m00, cluster=cl8), l1),
   mh_rr    = rec(leave1out(rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhna, measure="RR"), cluster=cl8, transf=TRUE), l1),
   mh_sub   = rec(leave1out(rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=mhd, subset=-7), cluster=c("b", "a", "a", "c", "c", "b", "d", "d")), l1),
   mh_irr   = rec(leave1out(rma.mh(measure="IRR", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=nw, subset=-4), cluster=cl9, digits=3), l1),
   peto     = rec(leave1out(rma.peto(ai=ai, bi=bi, ci=ci, di=di, data=mhd, subset=-6), cluster=cl8), l1),
   peto_tr  = rec(leave1out(rma.peto(ai=ai, bi=bi, ci=ci, di=di, data=mhna), cluster=cl8, transf=TRUE), l1),
   mh_short = rec(leave1out(m00, cluster=cl8[-1]), l1),
   peto_na  = rec(leave1out(rma.peto(ai=ai, bi=bi, ci=ci, di=di, data=mhd), cluster=c(1, NA, 2, 2, 3, 3, 4, 4)), l1))
out$data$cl9 <- num(cl9)

# ---------------------------------------------------------------------------------------------------------------
# 4. anova(btt=<names>), anova(att=<names>)
eb <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
out$data$eb <- list(yi=num(eb$yi), vi=num(eb$vi), ablat=num(eb$ablat), year=num(eb$year), alloc=as.character(eb$alloc))
rx <- rma(yi, vi, mods=~ablat + year + alloc, data=eb)
rls <- rma(yi, vi, mods=~ablat, scale=~ablat + year, data=eb)
an <- function(r) list(text=txt(r))
out$anova_names <- list(
   three   = rec(anova(rx, btt=c("ablat", "year", "alloc")), an),
   two_adj = rec(anova(rx, btt=c("year", "ablat"), adjust="bonferroni"), an),
   list2   = rec(anova(rx, btt=list("ablat", "year")), an),
   one     = rec(anova(rx, btt=c("alloc")), an),
   att     = rec(anova(rls, att=c("ablat", "year")), an),
   unknown = rec(anova(rx, btt=c("ablat", "zzz")), an))

# ---------------------------------------------------------------------------------------------------------------
# 5. confint() of a selection model: extra arguments
ds <- data.frame(yi=c(0.62, 0.35, 0.91, 0.18, 0.48, 0.77, 0.29, 1.05, 0.40, 0.55, 0.12, 0.83, 0.66, 0.24, 0.71, 0.38),
                 vi=c(0.09, 0.04, 0.16, 0.02, 0.06, 0.12, 0.03, 0.20, 0.05, 0.07, 0.02, 0.14, 0.10, 0.03, 0.11, 0.05))
sel <- suppressWarnings(selmodel(rma(yi, vi, data=ds, method="ML"), type="halfnorm"))
cfs <- function(r) list(text=txt(r))
out$selconf <- list(
   type_random = recw(confint(sel, type="wald", random=FALSE), cfs),
   random_type = recw(confint(sel, random=FALSE, type="wald"), cfs),
   zzz         = recw(confint(sel, zzz=1), cfs),
   zzz_level   = recw(confint(sel, zzz=1, level=90, yyy="a"), cfs))

# ---------------------------------------------------------------------------------------------------------------
# 6. control=list(trace=NULL, ...)
d16 <- data.frame(yi=c(0.4457, 0.3699, 0.603, 0.21, 0.5592, 0.9884, 0.5208, -0.1952, 1.1045, 0.5831, -0.2551, 0.5796, 0.2041, 0.7891, 0.5484, 0.5201),
                  vi=c(0.2497, 0.0531, 0.1253, 0.188, 0.1631, 0.1271, 0.0243, 0.1876, 0.11, 0.2383, 0.0659, 0.0985, 0.2482, 0.0779, 0.1761, 0.0217),
                  x=c(13.71, 10.96, 11.2, 8.6, 15.02, 10.86, 11.06, 7.59, 11.34, 11.26, 10.7, 9.1, 6.91, 9.04, 13.58, 6.89), tm=rep(c(1, 3), 8))
out$data$d16 <- lapply(d16, num)
lsf <- function(r) list(beta=num(r$beta), alpha=num(r$alpha), se=num(r$se), ll=num(logLik(r)))
mvf <- function(r) list(beta=num(r$beta), sigma2=num(r$sigma2), se=num(r$se), ll=num(logLik(r)))
quietly <- function(expr) { o <- capture.output(r <- expr); attr(r, "printed") <- o; r }
withprint <- function(f) function(r) c(f(r), list(printed=attr(r, "printed")))
out$control_null <- list(
   ls_maxiter  = rec(quietly(rma(yi, vi, mods=~x, scale=~tm, data=d16, control=list(trace=NULL, maxiter=500))), withprint(lsf)),
   ls_itermax  = rec(quietly(rma(yi, vi, mods=~x, scale=~tm, data=d16, control=list(iter.max=500, trace=NULL))), withprint(lsf)),
   ls_reltol   = rec(rma(yi, vi, mods=~x, scale=~tm, data=d16, control=list(trace=NULL, rel.tol=1e-8)), lsf),
   ls_optim    = rec(rma(yi, vi, mods=~x, scale=~tm, data=d16, control=list(trace=NULL, optimizer="optim")), lsf),
   ls_bfgs     = rec(rma(yi, vi, mods=~x, scale=~tm, data=d16, control=list(trace=NULL, optimizer="BFGS")), lsf),
   ls_nm_maxit = rec(rma(yi, vi, mods=~x, scale=~tm, data=d16, control=list(maxit=NULL, optimizer="Nelder-Mead")), lsf),
   mv_maxiter  = rec(quietly(rma.mv(yi, vi, random=~1|tm, data=d16, control=list(trace=NULL, maxiter=500))), withprint(mvf)),
   mv_evalmax  = rec(quietly(rma.mv(yi, vi, random=~1|tm, data=d16, control=list(eval.max=500, trace=NULL))), withprint(mvf)),
   mv_optim    = rec(rma.mv(yi, vi, random=~1|tm, data=d16, control=list(trace=NULL, optimizer="optim")), mvf),
   mv_bfgs     = rec(rma.mv(yi, vi, random=~1|tm, data=d16, control=list(trace=NULL, optimizer="BFGS")), mvf),
   sel_trace   = rec(selmodel(rma(yi, vi, data=ds, method="ML"), type="halfnorm", control=list(trace=NULL)), function(r) list()),
   sel_maxit   = rec(selmodel(rma(yi, vi, data=ds, method="ML"), type="halfnorm", control=list(maxit=NULL)), function(r) list()))

writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", pretty=TRUE), "oracle-jlfix10.json")
