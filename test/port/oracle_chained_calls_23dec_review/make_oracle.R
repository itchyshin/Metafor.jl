# Expected values for runtests_chained_calls_23dec_review.jl: R 4.6.0, metafor 5.3-4. Run: Rscript make_oracle.R > oracle.tsv
suppressMessages(library(metafor)); pdf(NULL); options(width=80)
o <- function(key, x) { cat(key, paste(if (is.character(x)) x else sprintf("%.15g", as.numeric(x)), collapse="|"), sep="\t"); cat("\n") }
p <- function(key, x) { l <- sub("\\s+$", "", capture.output(print(x))); o(key, l[l != ""]) }
quiet <- suppressWarnings
e <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, slab=author)
e0 <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
eN <- e; eN$yi[3] <- NA

# selmodel() of a fit that is refitted with ML: labels, measure, sample sizes
fits <- list(esc=rma(yi, vi, data=e), arg=rma(yi, vi, data=e0, slab=author), sub=rma(yi, vi, data=e, subset=-3), na=quiet(rma(yi, vi, data=eN)), ML=rma(yi, vi, data=e, subset=-3, method="ML"))
for (n in names(fits)) {
   s <- quiet(selmodel(fits[[n]], type="halfnorm"))
   o(paste0(n, ".slab"), as.character(s$slab)); o(paste0(n, ".measure"), s$measure); o(paste0(n, ".ids"), s$ids); o(paste0(n, ".beta"), s$beta)
   f <- funnel(s); o(paste0(n, ".fun.x"), f$x); o(paste0(n, ".fun.slab"), as.character(f$slab)); o(paste0(n, ".fun.ni"), funnel(s, yaxis="ni")$y)
   o(paste0(n, ".for.xlim"), forest(s)$xlim)
}
p("sel.pred", predict(quiet(selmodel(rma(yi, vi, mods=~ablat, data=e), type="halfnorm"))))

# forest(), funnel() of an outcome column with labels, measure and sample sizes
o("yi.for.xlim", forest(e$yi, e$vi)$xlim); o("yi.for.xlim.slab", forest(e$yi, e$vi, slab=1:13)$xlim); o("yi.fun.slab", funnel(e$yi, e$vi)$slab); o("yi.fun.sub", funnel(e$yi, e$vi, subset=2:7)$slab)
o("yi.fun.ni", funnel(e$yi, e$vi, yaxis="ni")$y)
pr <- escalc("PR", xi=xi, ni=ni, data=dat.pritz1997, slab=authors)
cd <- conv.delta(yi=yi, vi=vi, data=pr, transf=transf.logit)
o("cd.for.xlim", forest(cd$yi, cd$vi)$xlim); o("cd.fun.slab", funnel(cd$yi, cd$vi)$slab)

# rbind(), cbind(), print() of conv.*() results; replace="complete" takes the attributes of 'out'
p("cd.print", cd); r <- rma(yi, vi, data=rbind(cd, cd)); o("rb.beta", r$beta); o("rb.slab", r$slab); o("rbe.beta", rma(yi, vi, data=rbind(pr, cd))$beta)
d2 <- data.frame(ori=c(NA, 1.5), ri=c(0.2, NA), ni=c(100, 200), n1i=c(50, 100), n2i=c(40, 90))
c2 <- conv.2x2(ori=ori, ri=ri, ni=ni, n1i=n1i, n2i=n2i, data=d2)
p("c2.print", c2); p("c2.cbind", cbind(c2, z=1:2)); p("c2.rbind", rbind(c2, c2))
s1 <- summary(e); x <- e; x$est <- s1$yi; x$lb <- s1$ci.lb; x$ub <- s1$ci.ub
r <- rma(yi, vi, data=conv.wald(out=est, ci.lb=lb, ci.ub=ub, data=x, replace="complete")); o("rep.slab", r$slab); o("rep.measure", r$measure)

# labels of a numeric column with duplicates; aggregate() of a factor: ties in the order of the levels
dat <- dat.bcg; dat$y2 <- as.numeric(dat$year); dat$big <- dat$year * 1e5
o("num.slab", rma(yi, vi, data=escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat, slab=y2))$slab)
o("big.slab", rma(yi, vi, data=escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat, slab=big))$slab)
L <- to.long("OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
o("agg.group", as.character(aggregate(escalc("PLO", xi=out1, mi=out2, data=L), cluster=study, struct="ID")$group))
