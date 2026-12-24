# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4, R 4.6.0) for JLFIX14 (data sets not used by JLFIX13 or its verification, except
# dat.hahn2001, named in the defect report, and dat.lau1992, the case of item 5):
#   2. rma.mv(beta = ...): the stored p / p.eff (R: p <- sum(beta.est)) and the methods that read them
#   3. print of rma.mv fits whose structure needs x$formulas (GEN, GDIAG, spatial)
#   4. rma.glmm(model="CM.EL", method="ML"): the check "Standard errors of fixed effects appear to be unusually ..."
#   5. rma.glmm(measure="RD") with a continuous moderator: scale() of the moderator (bit pattern, "%a") and the warnings
#      (R with its default BLAS here; make_jlfix14_refblas.R repeats the RD fits with R's reference BLAS)
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix14.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite)); stopifnot(requireNamespace("BiasedUrn", quietly=TRUE))
num <- function(v) lapply(as.numeric(unlist(v)), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
hex <- function(v) sprintf("%a", as.numeric(v))
txt <- function(x) capture.output(print(x))
recw <- function(expr, f = function(r) list()) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
cols <- function(d, v) setNames(lapply(v, function(z) if (is.character(d[[z]]) || is.factor(d[[z]])) as.character(d[[z]]) else num(d[[z]])), v)
out <- list(version=as.character(packageVersion("metafor")), blas=unname(extSoftVersion()["BLAS"]), arch=R.version$arch)

# ---- data (item 2 and 3)
kn <- dat.knapp2017
cr <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.crede2010); cr <- cr[!is.na(cr$yi), ]
cr <- data.frame(yi=as.numeric(cr$yi), vi=cr$vi, studyid=cr$studyid, sampleid=cr$sampleid, source=as.character(cr$source))
ka <- dat.kalaian1996
ts <- dat.tannersmith2016; ts <- ts[!is.na(ts$propmale) & !is.na(ts$aget1), ]
cf <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.craft2003)
cf <- data.frame(yi=as.numeric(cf$yi), vi=cf$vi, study=cf$study, sport=as.character(cf$sport), id=seq_len(nrow(cf)))
ko <- dat.konstantopoulos2011; ko$yrc <- (ko$year - 1980) / 10
bc <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
bc <- data.frame(yi=as.numeric(bc$yi), vi=bc$vi, trial=bc$trial, ablat=bc$ablat, year=bc$year, grp=1)
out$data2 <- list(kn=cols(kn, c("yi", "vi", "study", "year", "task")), cr=cols(cr, names(cr)),
                  ka=cols(ka, c("yi", "vi", "study", "outcome", "hrs")), ts=cols(ts, c("yi", "vi", "studyid", "aget1", "propmale")),
                  cf=cols(cf, names(cf)), ko=cols(ko, c("yi", "vi", "district", "school", "yrc")), bc=cols(bc, names(bc)))

# ---- 2. rma.mv(beta=): fit, p, and the methods that read p
mvsum <- function(x, cl, pr) {
   o <- list(p=x$p, p.eff=x$p.eff, parms=x$parms, beta=num(x$beta), se=num(x$se), ddf=num(x$ddf), fs=num(x$fit.stats),
             dfres=df.residual(x), text=txt(x), QM=num(x$QM), QMdf=num(x$QMdf))
   o$fitstats <- num(fitstats(x)); o$fitstatsML <- num(fitstats(x, REML=FALSE)); o$logLik <- num(logLik(x)); o$lldf <- attr(logLik(x), "df")
   o$AIC <- num(AIC(x)); o$BIC <- num(BIC(x))
   o$anova <- recw(anova(x), function(a) list(QM=num(a$QM), QMdf=num(a$QMdf), QMp=num(a$QMp), text=txt(a)))
   o$anova_btt <- recw(anova(x, btt=2), function(a) list(QM=num(a$QM), QMdf=num(a$QMdf), text=txt(a)))
   o$anova_Xp <- recw(anova(x, X=rbind(rep(1, x$p))), function(a) list(text=txt(a)))
   o$anova_Xfull <- recw(anova(x, X=rbind(rep(1, ncol(x$X)))), function(a) list(text=txt(a)))
   o$predict <- recw(predict(x), function(p) list(pred=num(p$pred), se=num(p$se), ci.lb=num(p$ci.lb), pi.lb=num(p$pi.lb), pi.ub=num(p$pi.ub)))
   o$ranef <- recw(ranef(x), function(re) lapply(re, function(d) if (is.data.frame(d)) list(pred=num(d[[1]]), se=num(d$se), pi.lb=num(d$pi.lb), pi.ub=num(d$pi.ub)) else list(other=TRUE)))
   o$profile <- recw(do.call(profile, c(list(x), pr, list(steps=4, plot=FALSE, progbar=FALSE))), function(p) list(x=num(p[[1]]), ll=num(p$ll)))
   o$robust <- recw(robust(x, cluster=cl), function(r) list(text=txt(r), se=num(r$se), dfs=num(r$dfs), ddf=num(r$ddf)))
   o
}
F2 <- list(
 b1=list(quote(rma.mv(yi, vi, mods=~year, random=~1|study, data=kn, beta=c(NA, 0), test="t")), quote(kn$study), list(sigma2=1)),
 b2=list(quote(rma.mv(yi, vi, mods=~source, random=~1|studyid/sampleid, data=cr, beta=c(NA, 0, NA), test="t", dfs="contain")), quote(cr$studyid), list(sigma2=2)),
 b3=list(quote(rma.mv(yi, vi, mods=~outcome + hrs, random=~outcome|study, struct="UN", data=ka, beta=c(NA, NA, 0.01), method="ML", test="t")), quote(ka$study), list(tau2=1)),
 b4=list(quote(rma.mv(yi, vi, mods=~aget1 + propmale, random=~1|studyid, data=ts, beta=c(NA, 0.02, NA), optbeta=TRUE, test="t")), quote(ts$studyid), list(sigma2=1)),
 b5=list(quote(rma.mv(yi, vi, mods=~sport, random=~1|study/id, data=cf, beta=c(NA, 0.1), method="ML")), quote(cf$study), list(sigma2=1)),
 b6=list(quote(rma.mv(yi, vi, mods=~yrc, random=~yrc|district, struct="GEN", data=ko, beta=c(0.1, NA), test="t")), quote(ko$district), list(tau2=1)))
out$mv <- lapply(F2, function(z) recw(eval(z[[1]]), function(x) mvsum(x, eval(z[[2]]), z[[3]])))

# ---- 3. print of fits that need x$formulas
F3 <- list(
 g1=quote(rma.mv(yi, vi, mods=~outcome - 1, random=~outcome|study, struct="GEN", data=ka)),
 g2=quote(rma.mv(yi, vi, mods=~outcome - 1, random=~outcome||study, data=ka)),
 g3=quote(rma.mv(yi, vi, random=~yrc|district, struct="GEN", data=ko)),
 g4=quote(rma.mv(yi, vi, random=~ablat + year|grp, struct="SPEXP", data=bc)),
 g5=quote(rma.mv(yi, vi, mods=~yrc, random=list(~1|school, ~yrc|district), struct="GEN", data=ko, method="ML")),
 g6=quote(rma.mv(yi, vi, random=list(~1|trial, ~ablat + year|grp), struct="SPGAU", data=bc, method="ML")))
out$pr <- lapply(F3, function(z) recw(eval(z), function(x) list(text=txt(x), text3=capture.output(print(x, digits=3)), sigma2=num(x$sigma2), tau2=num(x$tau2), rho=num(x$rho))))

# ---- 4. CM.EL ML: the standard-error check (rma.uni(measure="PETO", ..., mods=X.fit, intercept=FALSE) inside rma.glmm)
four <- c("ai", "n1i", "ci", "n2i")
gb <- with(dat.gibson2002, data.frame(ai=ai, n1i=ai+bi, ci=ci, n2i=ci+di))
D4 <- list(hahn=dat.hahn2001[four], egger=dat.egger2001[c(four, "year")], lao=dat.laopaiboon2015[c(four, "age")],
           nw=dat.nielweise2007[c(four, "year")], gib=gb[!is.na(gb$ai), ], col=with(dat.collins1985a, data.frame(ai=b.xti, n1i=nti, ci=b.xci, n2i=nci)))
out$data4 <- lapply(D4, function(d) cols(d, names(d)))
cm <- function(dn, mods=NULL) { d <- D4[[dn]]
   e <- if (is.null(mods)) quote(rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=d, model="CM.EL"))
        else bquote(rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=d, mods=.(mods), model="CM.EL"))
   recw(eval(e), function(r) list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2), text=txt(r)))
}
# the ratio itself, as rma.glmm computes it (for the record): (det(vcov(PETO fit)) / det(vb))^(1/(2m))
out$cmel <- list(hahn=cm("hahn"), egger=cm("egger"), egger_yr=cm("egger", ~year), lao=cm("lao"), nw=cm("nw"), gib=cm("gib"), col=cm("col"))

# ---- 5. RD with a continuous moderator: scale() bit patterns and the warnings
bcg4 <- with(dat.bcg, data.frame(ai=tpos, n1i=tpos+tneg, ci=cpos, n2i=cpos+cneg, ablat=ablat))
lau <- dat.lau1992[c(four, "year")]; lau$yr <- lau$year - 1980
D5 <- list(lau=lau[c(four, "year")], lauyr=lau[c(four, "yr")], nw=dat.nielweise2007[c(four, "year")], li=dat.li2007[c(four, "year")],
           anand=dat.anand1999[c(four, "year")], lee=dat.lee2004[c(four, "year")], bcg=bcg4)
out$data5 <- lapply(D5, function(d) cols(d, names(d)))
mv5 <- c(lau="year", lauyr="yr", nw="year", li="year", anand="year", lee="year", bcg="ablat")
out$scale <- lapply(names(D5), function(n) { v <- D5[[n]][[mv5[n]]]; X <- cbind(1, v)
   list(scaled=hex(scale(v)), mean=hex(colMeans(X[, 2, drop=FALSE])), sd=hex(apply(X[, 2, drop=FALSE], 2, sd))) })
names(out$scale) <- names(D5)
# 40 random columns (lengths 3 to 60, several scales and offsets) for colMeans / sd / scale
set.seed(14)
out$scalerand <- lapply(1:40, function(i) { v <- round(rnorm(sample(3:60, 1), mean=sample(c(0, 1, 1990, -5e3), 1), sd=10^runif(1, -3, 3)), sample(0:6, 1))
   list(v=hex(v), scaled=hex(scale(v)), mean=hex(colMeans(cbind(v))), sd=hex(sd(v))) })
out$rd <- lapply(names(D5), function(n) { d <- D5[[n]]
   recw(eval(bquote(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, mods=~.(as.name(mv5[n])), data=d))),
        function(r) list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2))) })
names(out$rd) <- names(D5)
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix14.json")
