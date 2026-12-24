.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))  # R 5.3-4 private library first
suppressMessages(library(metafor)); stopifnot(packageVersion("metafor") == "5.3.4", startsWith(find.package("metafor"), "/Users/z3437171/metafor-work/Rlib-5.3-4"))
# R 5.3-4 cross-check golden values: fit statistics. Simulated data only.
suppressMessages({library(metafor); library(jsonlite)})
set.seed(5011)
k <- 20
yi <- rnorm(k, 0.3, 0.4); vi <- round(runif(k, 0.02, 0.12), 4)
mod1 <- round(rnorm(k), 4); mod2 <- round(runif(k), 4)
yi <- round(yi + 0.2*mod1, 4)
dat <- data.frame(yi=yi, vi=vi, mod1=mod1, mod2=mod2, study=1:k, grp=rep(1:5, each=4))
# 2x2 counts for MH/Peto
n1 <- sample(40:100, k, TRUE); n2 <- sample(40:100, k, TRUE)
ai <- rbinom(k, n1, 0.15); ci <- rbinom(k, n2, 0.25)
tab <- data.frame(ai=ai, bi=n1-ai, ci=ci, di=n2-ci)

stats <- function(f) {
  g <- function(e) tryCatch(e, error=function(err) NULL)
  ll <- g(logLik(f))
  list(AIC=g(as.numeric(AIC(f))), BIC=g(as.numeric(BIC(f))),
       logLik=if (!is.null(ll)) list(value=as.numeric(ll), df=attr(ll,"df")) else NULL,
       deviance=g(as.numeric(deviance(f))), nobs=g(as.integer(nobs(f))),
       df_residual=g(as.numeric(df.residual(f))), fitted=g(as.numeric(fitted(f))))
}
fits <- list(
  rma_FE   = rma(yi, vi, data=dat, method="FE"),
  rma_REML = rma(yi, vi, data=dat, method="REML"),
  rma_ML   = rma(yi, vi, data=dat, method="ML"),
  rma_REML_mods = rma(yi, vi, mods=~mod1+mod2, data=dat, method="REML"),
  rma_ML_mods   = rma(yi, vi, mods=~mod1+mod2, data=dat, method="ML"),
  rma_FE_mods   = rma(yi, vi, mods=~mod1, data=dat, method="FE"),
  rma_mv   = rma.mv(yi, vi, random=~1|study, data=dat, method="REML"),
  rma_mv_ML = rma.mv(yi, vi, mods=~mod1, random=list(~1|grp, ~1|study), data=dat, method="ML"),
  rma_mh   = rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=tab),
  rma_peto = rma.peto(ai=ai, bi=bi, ci=ci, di=di, data=tab)
)
outputs <- lapply(fits, stats)

# matreg: simulated correlation matrix
Rm <- matrix(c(1,.4,.3,.4,1,.2,.3,.2,1), 3, dimnames=list(c("y","x1","x2"), c("y","x1","x2")))
mr <- matreg(y="y", x=c("x1","x2"), R=Rm, n=200)
outputs$matreg <- list(
  AIC=tryCatch(as.numeric(AIC(mr)), error=function(e) NULL),
  BIC=tryCatch(as.numeric(BIC(mr)), error=function(e) NULL),
  logLik=tryCatch({l <- logLik(mr); list(value=as.numeric(l), df=attr(l,"df"))}, error=function(e) NULL))

inputs <- list(seed=5011, dat=dat, tab=tab, R=unname(Rm), n_matreg=200,
  note="Simulated data only; R 5.3-4 cross-check")
out <- list(r_version=R.version.string, metafor_version=as.character(packageVersion("metafor")),
  label="R 5.3-4 cross-check", inputs=inputs, outputs=outputs)
write_json(out, "/Users/z3437171/metafor-work/metafor-py-m2/tests/port/oracle_r50/fit_statistics_r534.json",
  digits=NA, auto_unbox=TRUE, null="null", na="string")
