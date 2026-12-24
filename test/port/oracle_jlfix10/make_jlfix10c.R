# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for further Julia items of the defect sweep (planning/overnight/SWEEP-FINAL.md):
#   JL-4  methods of rma.uni fits on a trimfill() result (R's object is the fit with the filled studies)
#   JL-5  regplot() of a location-scale fit
#   JL-6  forest() and plot() of cumul(..., transf=)
#   JL-7  print() of an rma.mv fit with R=
#   JL-8  rma.mh() / rma.peto() with the columns in a data frame
#   JL-9  conv.wald() with a data frame
#   JL-10 rcalc() of a matrix with NA
#   JL-20 forest() of a location-scale fit (R's message)
# Plot functions run inside the trace harness of ../oracle_forest_jlfix1/trace-lib.R.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix10c.R
source("../oracle_forest_jlfix1/trace-lib.R"); E <- mk_env()
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
out <- list(version=as.character(packageVersion("metafor")))
hk <- dat.hackshaw1998
out$data <- list(hk=list(yi=num(hk$yi), vi=num(hk$vi), or=num(hk$or), or.lb=num(hk$or.lb), or.ub=num(hk$or.ub)))

# JL-4
res <- rma(yi, vi, data=hk)
tf <- trimfill(res)
pr <- predict(tf)
rs <- rstandard(tf)
rt <- regtest(tf); rk <- ranktest(tf)
out$trimfill <- list(k0=tf$k0, coef=num(coef(tf)), vcov=num(vcov(tf)), pred=num(pr$pred), pi.ub=num(pr$pi.ub),
   rstd_z=num(rs$z), fitted=num(fitted(tf)), resid=num(residuals(tf)), confint=txt(confint(tf)),
   regtest_z=num(rt$zval), regtest_p=num(rt$pval), ranktest_tau=num(rk$tau), ranktest_p=num(rk$pval),
   loglik=num(logLik(tf)), hat=num(hatvalues(tf)), l1o=num(leave1out(tf)$estimate))

# JL-5
eb <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
out$data$eb <- list(yi=num(eb$yi), vi=num(eb$vi), ablat=num(eb$ablat), year=num(eb$year))
ls <- rma(yi, vi, mods=~ablat, scale=~year, data=eb)
r5 <- tryCatch(run_traced(E, "regplot.rma", ls), error=function(e) e)
pick <- function(tr, fn) Filter(function(t) t$fn == fn, tr)
out$regplot_ls <- if (inherits(r5, "error")) list(ok=FALSE, msg=conditionMessage(r5)) else
   list(ok=TRUE, xi=num(r5$ret$xi), yi=num(r5$ret$yi), psize=num(r5$ret$psize), pred=num(r5$ret$pred),
        lines=lapply(pick(r5$trace, "lines"), function(t) list(x=t$args$x, y=t$args$y)),
        polygon=lapply(pick(r5$trace, "polygon"), function(t) list(x=t$args$x, y=t$args$y)), usr=r5$usr)

# JL-6
re <- rma(yi, vi, data=eb)
ct <- cumul(re, transf=exp)
f6 <- run_traced(E, "forest.cumul.rma", ct)
p6 <- run_traced(E, "plot.cumul.rma", ct)
out$cumul_transf <- list(
   forest_segments=lapply(pick(f6$trace, "segments"), function(t) unlist(t$args[c("x0", "y0", "x1", "y1")])),
   forest_text=lapply(pick(f6$trace, "text"), function(t) list(labels=t$args$labels, x=t$args$x)),
   forest_mtext=lapply(pick(f6$trace, "mtext"), function(t) t$args$text),
   forest_usr=f6$usr,
   plot_points=lapply(pick(p6$trace, "points"), function(t) list(x=t$args$x, y=t$args$y)),
   plot_title=lapply(pick(p6$trace, "title"), function(t) t$args), plot_ret=list(estim=num(p6$ret$estim), yval=num(p6$ret$yval)))

# JL-7
Rm <- matrix(c(1, 0.5, 0.2, 0.5, 1, 0.3, 0.2, 0.3, 1), 3, dimnames=list(c("a", "b", "c"), c("a", "b", "c")))
d7 <- data.frame(yi=c(0.1, 0.3, 0.2, 0.4, 0.25, 0.35, 0.05, 0.5), vi=c(0.02, 0.03, 0.025, 0.04, 0.03, 0.02, 0.05, 0.03),
                 sp=c("a", "b", "c", "a", "b", "c", "a", "b"), id=1:8)
out$data$d7 <- list(yi=num(d7$yi), vi=num(d7$vi), sp=d7$sp, id=num(d7$id))
m7 <- rma.mv(yi, vi, random=list(~1|sp, ~1|id), R=list(sp=Rm), data=d7)
out$print_R <- list(text=txt(m7), summary=txt(summary(m7)))

# JL-8
mh <- rma.mh(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
pe <- rma.peto(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
out$mh_df <- list(mh=num(c(mh$beta, mh$se, mh$QE)), peto=num(c(pe$beta, pe$se, pe$QE)))

# JL-9
cw <- conv.wald(out=or, ci.lb=or.lb, ci.ub=or.ub, data=hk, transf=log)
out$conv_wald <- list(yi=num(cw$yi), vi=num(cw$vi))

# JL-10
Rna <- matrix(c(1, 0.4, NA, 0.4, 1, 0.3, NA, 0.3, 1), 3)
rc <- rcalc(Rna, ni=50)
out$rcalc_na <- list(dat_yi=num(rc$dat$yi), dat_vi=num(rc$dat$vi), V=num(rc$V))

# JL-20
pdf(NULL); out$forest_ls <- tryCatch({forest(ls); "NO ERROR"}, error=function(e) conditionMessage(e)); dev.off()

writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", pretty=TRUE), "oracle-jlfix10c.json")
