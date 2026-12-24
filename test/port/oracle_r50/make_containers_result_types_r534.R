.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))  # R 5.3-4 private library first
suppressMessages(library(metafor)); stopifnot(packageVersion("metafor") == "5.3.4", startsWith(find.package("metafor"), "/Users/z3437171/metafor-work/Rlib-5.3-4"))
# R 5.3-4 cross-check golden values: container / result-type contents. Simulated data only.
suppressMessages({library(metafor); library(jsonlite)})
set.seed(5012)
k <- 16
yi <- round(rnorm(k, 0.3, 0.4), 4); vi <- round(runif(k, 0.02, 0.12), 4)
mod1 <- round(rnorm(k), 4)
dat <- data.frame(yi=yi, vi=vi, mod1=mod1, study=1:k, grp=rep(1:4, each=4))
n1 <- sample(40:100, k, TRUE); n2 <- sample(40:100, k, TRUE)
ai <- rbinom(k, n1, 0.15); ci <- rbinom(k, n2, 0.25)
tab <- data.frame(ai=ai, bi=n1-ai, ci=ci, di=n2-ci)
Rm <- matrix(c(1,.4,.3,.4,1,.2,.3,.2,1), 3, dimnames=list(c("y","x1","x2"), c("y","x1","x2")))

num <- function(x) if (is.null(x)) NULL else as.numeric(x)
mat <- function(m) if (is.null(m)) NULL else list(dim=dim(m), rownames=rownames(m), colnames=colnames(m), values=as.numeric(m))
g <- function(e) tryCatch(e, error=function(err) NULL)

summ <- function(f) {
  fs <- g(as.data.frame(f$fit.stats))
  list(class=class(f), names=names(f), k=f$k, p=f$p, method=f$method,
       tau2=num(f$tau2), se_tau2=num(f$se.tau2), I2=num(f$I2), H2=num(f$H2), QE=num(f$QE), QEp=num(f$QEp),
       beta=num(f$beta), se=num(f$se), zval=num(f$zval), pval=num(f$pval), ci_lb=num(f$ci.lb), ci_ub=num(f$ci.ub),
       vb=mat(f$vb), yi=num(f$yi), vi=num(if (is.matrix(f$V)) diag(f$V) else f$vi),
       fit_stats=if (!is.null(fs)) list(rownames=rownames(fs), colnames=colnames(fs), values=as.numeric(as.matrix(fs))) else NULL)
}

# escalc
es <- escalc(measure="OR", ai=ai, bi=bi, ci=ci, di=di, data=tab)
es_out <- list(class=class(es), names=names(es), nrow=nrow(es), yi=num(es$yi), vi=num(es$vi),
  yi_attr_ni=num(attr(es$yi,"ni")), measure=attr(es$yi,"measure"),
  vi_attr_names=names(attributes(es$vi)), head=g(as.list(head(es,3))), tail=g(as.list(tail(es,3))))
es2 <- escalc(measure="GEN", yi=yi, vi=vi, data=dat)
es_out$gen <- list(class=class(es2), names=names(es2), yi=num(es2$yi), vi=num(es2$vi))

outputs <- list(
  Escalc  = es_out,
  RmaUni  = summ(rma(yi, vi, mods=~mod1, data=dat, method="REML")),
  RmaLs   = summ(rma(yi, vi, scale=~mod1, data=dat, method="REML")),
  RmaMh   = summ(rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=tab)),
  RmaPeto = summ(rma.peto(ai=ai, bi=bi, ci=ci, di=di, data=tab)),
  RmaMv   = summ(rma.mv(yi, vi, random=~1|study, data=dat, method="REML")),
  RmaGlmm = g(summ(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=tab, measure="OR", model="UM.FS"))),
  Matreg  = { mr <- matreg(y="y", x=c("x1","x2"), R=Rm, n=200)
              list(class=class(mr), names=names(mr), beta=num(mr$beta), se=num(mr$se), vb=mat(mr$vb),
                   zval=num(mr$zval), pval=num(mr$pval), k=mr$k, p=mr$p, QE=num(mr$QE), QEp=num(mr$QEp)) }
)
lr <- function(l) list(class=class(l), length=length(l), names=names(l),
  slots=lapply(seq_along(l), function(i) { e <- l[[i]]
    if (is.list(e) || is.data.frame(e)) list(class=class(e), names=names(e), n=length(e)) else list(class=class(e)) }))
rf <- rma(yi, vi, data=dat, method="REML")
cu <- cumul(rf, order=dat$yi); l1 <- leave1out(rf)
pt <- g(permutest(rma(yi, vi, mods=~mod1, data=dat), exact=FALSE, iter=200))
outputs$ListRma <- list(
  cumul=list(class=class(cu), names=names(cu), estimate=num(cu$estimate), se=num(cu$se), tau2=num(cu$tau2), QE=num(cu$QE), I2=num(cu$I2), H2=num(cu$H2),
             n_studies=length(cu$estimate)),
  leave1out=list(class=class(l1), names=names(l1), estimate=num(l1$estimate), se=num(l1$se), tau2=num(l1$tau2), QE=num(l1$QE)),
  permutest_class=if (!is.null(pt)) class(pt) else NULL,
  permutest_names=if (!is.null(pt)) names(pt) else NULL,
  rma_list_structure=g(lr(structure(list(rf, rf), class="list.rma"))))

res <- list(r_version=paste0("R ", R.version$major, ".", R.version$minor, "; metafor ", as.character(packageVersion("metafor")), " (R 5.3-4 cross-check)"),
  inputs=list(seed=5012, k=k, dat=as.list(dat), tab=as.list(tab), Rm=mat(Rm), n_matreg=200),
  outputs=outputs)
write(toJSON(res, auto_unbox=TRUE, digits=NA, null="null", na="null"), "containers_result_types_r534.json")
