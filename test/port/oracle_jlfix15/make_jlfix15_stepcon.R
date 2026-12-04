# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4, R 4.6.0, Rsolnp 2.0.1) for JLFIX15 item 2: selmodel(type = "stepcon") (fitted with
# Rsolnp::solnp and the inequality constraints delta1 >= delta2 >= ...), its warnings and errors, and
# selmodel(control = list(optimizer = "solnp")) for other types (unconstrained solnp).
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix15_stepcon.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite)); stopifnot(as.character(packageVersion("Rsolnp")) == "2.0.1")
num <- function(v) lapply(as.numeric(unlist(v)), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
recw <- function(expr, f = function(r) list()) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
sm <- function(s) list(beta=num(s$beta), se=num(s$se), tau2=num(s$tau2), se.tau2=num(s$se.tau2), delta=num(s$delta),
                       se.delta=num(s$se.delta), ll=num(s$ll), LRT=num(s$LRT), LRTdf=s$LRTdf, LRTp=num(s$LRTp),
                       LRT.tau2=num(s$LRT.tau2), LRTp.tau2=num(s$LRTp.tau2), QM=num(s$QM), ci.lb.delta=num(s$ci.lb.delta),
                       ci.ub.delta=num(s$ci.ub.delta), value=num(tail(s$opt$values, 1)), conv=s$opt$convergence,
                       outer=s$opt$outer.iter, nfun=s$opt$nfuneval, par=num(s$opt$pars), text=txt(s))
dat <- list()
d <- dat.hackshaw1998; dat$hack <- data.frame(yi=d$yi, vi=d$vi)
d <- dat.bangertdrowns2004; d <- d[!is.na(d$yi), ]; dat$bd <- data.frame(yi=d$yi, vi=d$vi)
d <- dat.baskerville2012; dat$bask <- data.frame(yi=d$smd, vi=d$se^2)
d <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.mcdaniel1994); d <- d[!is.na(d$yi), ]; dat$mcd <- data.frame(yi=as.numeric(d$yi), vi=d$vi)
d <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.molloy2014); dat$mol <- data.frame(yi=as.numeric(d$yi), vi=d$vi)
d <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg); dat$bcg <- data.frame(yi=as.numeric(d$yi), vi=d$vi, ablat=d$ablat)
d <- dat.raudenbush1985; dat$raud <- data.frame(yi=d$yi, vi=d$vi)
out <- list(version=as.character(packageVersion("metafor")), arch=R.version$arch,
            data=lapply(dat, function(z) lapply(z, num)))
fit <- function(dn, method="ML", mods=FALSE, tau2=NULL) {
   D <- dat[[dn]]
   if (mods) rma(yi, vi, mods=~ablat, data=D, method=method) else if (is.null(tau2)) rma(yi, vi, data=D, method=method) else rma(yi, vi, data=D, method=method, tau2=tau2)
}
C <- list(
   list(id="hack3", d="hack", args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="bd4", d="bd", args=list(type="stepcon", steps=c(0.025, 0.10, 0.50, 1))),
   list(id="bask2", d="bask", args=list(type="stepcon", steps=c(0.05, 1))),
   list(id="mcd4", d="mcd", args=list(type="stepcon", steps=c(0.01, 0.05, 0.2, 1))),
   list(id="mol3", d="mol", args=list(type="stepcon", steps=c(0.05, 0.3, 1))),
   list(id="bcgmod", d="bcg", mods=TRUE, args=list(type="stepcon", steps=c(0.05, 0.5, 1), alternative="less")),
   list(id="hack2s", d="hack", args=list(type="stepcon", steps=c(0.05, 0.2, 1), alternative="two.sided")),
   list(id="hackEE", d="hack", method="EE", args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="bcgless", d="bcg", args=list(type="stepcon", steps=c(0.05, 0.5, 1), alternative="less")),
   list(id="raud3", d="raud", args=list(type="stepcon", steps=c(0.05, 0.10, 1))),
   list(id="hackREML", d="hack", method="REML", args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="hacktau", d="hack", tau2=0.02, args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="precdec", d="hack", args=list(type="stepcon", steps=c(0.025, 0.5, 1), prec="sei", decreasing=TRUE)),
   list(id="optreset", d="hack", args=list(type="stepcon", steps=c(0.025, 0.5, 1), control=list(optimizer="nlminb"))),
   list(id="nosteps", d="hack", args=list(type="stepcon")),
   list(id="delta2fix", d="bd", args=list(type="stepcon", steps=c(0.025, 0.10, 0.50, 1), delta=c(NA, 0.8, NA, NA))),
   list(id="empty", d="bask", args=list(type="stepcon", steps=c(0.001, 0.002, 1))),
   list(id="solnp_halfnorm", d="hack", args=list(type="halfnorm", control=list(optimizer="solnp"))),
   list(id="solnp_stepfun", d="bd", args=list(type="stepfun", steps=c(0.025, 0.5, 1), control=list(optimizer="solnp"))),
   list(id="solnp_negexp_mod", d="bcg", mods=TRUE, args=list(type="negexp", control=list(optimizer="solnp"))),
   list(id="constr_reset", d="hack", args=list(type="halfnorm", control=list(optimizer="constrOptim.nl")))
)
cases <- list()
for (cc in C) {
   method <- if (is.null(cc$method)) "ML" else cc$method
   x <- fit(cc$d, method=method, mods=isTRUE(cc$mods), tau2=cc$tau2)
   a <- c(list(x), cc$args)
   cases[[cc$id]] <- c(list(d=cc$d, method=method, mods=isTRUE(cc$mods), tau2arg=if (is.null(cc$tau2)) NULL else cc$tau2,
                            args=lapply(cc$args, function(z) if (is.list(z)) z else num(z))),
                       recw(do.call(selmodel, a), sm))
   if (is.character(cc$args$type)) cases[[cc$id]]$args$type <- cc$args$type
   if (is.character(cc$args$alternative)) cases[[cc$id]]$args$alternative <- cc$args$alternative
   if (is.character(cc$args$prec)) cases[[cc$id]]$args$prec <- cc$args$prec
   if (is.logical(cc$args$decreasing)) cases[[cc$id]]$args$decreasing <- cc$args$decreasing
}
out$cases <- cases
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix15-stepcon.json")
