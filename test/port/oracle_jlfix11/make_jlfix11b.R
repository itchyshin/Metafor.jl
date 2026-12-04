# Oracle for test/port/runtests_jlfix11.jl, part B: warnings of confint() of selection models (order and repeats),
# selmodel(subset=) fits with delta near its bound (R's own spread of the standard errors), conv.wald(transf=) with values
# outside the domain of transf, vcalc() with a negative variance.
#   R_LIBS=<Rlib-5.3-4> Rscript make_jlfix11b.R
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
recw <- function(expr, f) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
out <- list(version=as.character(packageVersion("metafor")))
# ---- 2. confint() of selection models: 'parm' and extra arguments
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
out$data$bcg <- list(yi=num(dat$yi), vi=num(dat$vi))
ds <- data.frame(yi=c(0.62, 0.35, 0.91, 0.18, 0.48, 0.77, 0.29, 1.05, 0.40, 0.55, 0.12, 0.83, 0.66, 0.24, 0.71, 0.38),
                 vi=c(0.09, 0.04, 0.16, 0.02, 0.06, 0.12, 0.03, 0.20, 0.05, 0.07, 0.02, 0.14, 0.10, 0.03, 0.11, 0.05))
out$data$ds <- list(yi=num(ds$yi), vi=num(ds$vi))
s3 <- suppressWarnings(selmodel(rma(yi, vi, data=dat, method="ML"), type="stepfun", steps=c(0.05, 0.5, 1)))
hn <- suppressWarnings(selmodel(rma(yi, vi, data=ds, method="ML"), type="halfnorm"))
fe <- suppressWarnings(selmodel(rma(yi, vi, data=ds, method="EE"), type="negexp"))
sb <- suppressWarnings(selmodel(rma(yi, vi, data=dat, method="ML"), type="halfnorm", beta=0))
cfs <- function(r) list(text=txt(r))
out$selconf <- list(
   all_parm_zzz   = recw(confint(s3, parm=1, zzz=2), cfs),
   zzz_parm_tau2  = recw(confint(s3, zzz=2, parm=1, tau2=TRUE), cfs),
   parm_ab_delta  = recw(confint(s3, parm=1, a=1, b=2, delta=2), cfs),
   hn_parm_zzz    = recw(confint(hn, parm=2, zzz="x"), cfs),
   hn_zzz_parm    = recw(confint(hn, zzz="x", parm=2), cfs),
   hn_parm_only   = recw(confint(hn, parm=1), cfs),
   fe_parm_zzz    = recw(confint(fe, parm=1, zzz=1), cfs),
   fixed_parm_zzz = recw(confint(hn, parm=1, fixed=TRUE, zzz=1, delta=1), cfs),
   beta_parm_zzz  = recw(confint(sb, parm=1, zzz=1), cfs),
   beta_zzz       = recw(confint(sb, zzz=1), cfs))
# ---- 3. selmodel(subset=) where delta lies near its lower bound: R's standard errors at points within a relative 1e-10
# of its own optimum
bd <- dat.bangertdrowns2004; kb <- nrow(bd)
out$data$bd <- list(yi=num(bd$yi), vi=num(bd$vi))
yna <- bd$yi; yna[7] <- NA
nfit <- suppressWarnings(rma(yna, bd$vi, method="ML"))
rfit <- rma(yi, vi, data=bd, subset=-c(2, 48))
lg <- rep(TRUE, kb); lg[5] <- NA; lg[40:44] <- FALSE
fitfun <- list(na_lg = function() selmodel(nfit, type="halfnorm", subset=lg),
               reml_pos = function() selmodel(rfit, type="negexp", subset=1:40),
               plain_hn = function() selmodel(rma(yi, vi, data=bd, method="ML"), type="halfnorm", subset=-(1:5)),
               plain_sf = function() selmodel(rma(yi, vi, data=bd, method="ML"), type="stepfun", steps=c(0.025, 1), subset=1:40))
sel0 <- lapply(fitfun, function(f) suppressWarnings(f()))
suppressMessages(trace(numDeriv:::hessian.default, tracer=quote({ if (exists("mult", .GlobalEnv)) x <- x * get("mult", .GlobalEnv) }),
                       print=FALSE, where=asNamespace("numDeriv")))
set.seed(11)
out$selsub <- lapply(names(fitfun), function(n) {
   s <- sel0[[n]]
   se <- sapply(1:20, function(i) { mult <<- 1 + rnorm(length(s$beta) + 2) * 1e-10; r <- suppressWarnings(fitfun[[n]]()); c(r$se, r$se.tau2, r$se.delta) })
   if (exists("mult", .GlobalEnv)) rm(mult, envir=.GlobalEnv)
   list(beta=num(s$beta), tau2=num(s$tau2), delta=num(s$delta), ll=num(s$ll), se=num(s$se), se.tau2=num(s$se.tau2), se.delta=num(s$se.delta),
        se_min=num(apply(se, 1, min)), se_max=num(apply(se, 1, max)))
})
names(out$selsub) <- names(fitfun)
out$lg <- lapply(lg, function(z) if (is.na(z)) NULL else z)
untrace(numDeriv:::hessian.default, where=asNamespace("numDeriv"))
# ---- 4a. JL-12: conv.wald(transf=) with values outside the domain of transf
cw <- function(r) list(yi=num(r$yi), vi=num(r$vi))
out$convw <- list(
   neg_out   = recw(conv.wald(out=c(1.5, -0.2, 0, 2), ci.lb=c(1.1, 0.1, 0.5, 1.2), ci.ub=c(2.0, 0.9, 1.5, 3.1), transf=log), cw),
   neg_lb    = recw(conv.wald(out=c(1.5, 0.8, 2), ci.lb=c(1.1, -0.1, 1.2), ci.ub=c(2.0, 0.9, 3.1), transf=log), cw),
   two_neg   = recw(conv.wald(out=c(-1.5, 0.8, -2, 1.1), ci.lb=c(1.1, 0.5, 1.2, 0.9), ci.ub=c(2.0, 0.9, 3.1, 1.4), transf=log), cw),
   neg_ub    = recw(conv.wald(out=c(1.5, 0.8), ci.lb=c(1.1, 0.5), ci.ub=c(-2.0, 0.9), transf=log), cw),
   sqrt_neg  = recw(conv.wald(out=c(4, -1, 9), ci.lb=c(1, 0.5, 4), ci.ub=c(9, 2, 16), transf=sqrt), cw),
   neg_pval  = recw(conv.wald(out=c(1.5, -0.8, 2), pval=c(0.01, 0.2, 0.03), transf=log), cw))
# ---- 4b. JL-13: vcalc() with a negative variance
vc <- function(r) list(V=num(as.matrix(r)), dim=dim(as.matrix(r)))
out$vcalc <- list(
   one_neg   = recw(vcalc(vi=c(0.1, -0.2, 0.3, 0.4), cluster=c(1,1,2,2), obs=c(1,2,1,2), rho=0.5), vc),
   two_neg   = recw(vcalc(vi=c(-0.1, 0.2, 0.3, -0.4, 0.5), cluster=c(1,1,2,2,2), obs=c(1,2,1,2,3), rho=0.6), vc),
   neg_alone = recw(vcalc(vi=c(0.1, 0.2, -0.3), cluster=c(1,2,3), obs=c(1,1,1), rho=0.5), vc),
   neg_time  = recw(vcalc(vi=c(0.1, -0.2, 0.3, 0.4), cluster=c(1,1,1,1), time1=c(1,2,3,4), phi=0.8), vc),
   neg_type  = recw(vcalc(vi=c(0.1, 0.2, -0.3, 0.4), cluster=c(1,1,2,2), type=c(1,2,1,2), rho=0.3), vc))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, pretty=FALSE, null="null"), "oracle-jlfix11b.json")
