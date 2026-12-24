# Oracle for funnel() with sample-size y-axes, labbe() for the person-time measures (IRR, IRD, IRSD) and labbe(pi=TRUE)
# for rma.mh / rma.peto fits (R metafor 5.3-4). Every graphics primitive the R plot functions call is recorded
# (../oracle_glmm_plots/trace-lib.R). Data: dat.bcg, dat.nielweise2008, dat.normand1999 (no data rows are stored).
# Run from this folder:  ORACLE_LIB=$R_LIBS_5_3_4 Rscript make_flb.R
source("../oracle_glmm_plots/trace-lib.R"); E <- mk_env()
cases <- list()
thin <- function(v) {
  if (!is.numeric(v) || length(v) <= 400) return(v)
  n <- length(v); i <- unique(round(seq(1, n, length.out=101)))
  list(thinned=TRUE, n=n, i=i, v=v[i])
}
add <- function(name, f, ...) {
  cat("case", name, "\n")
  r <- tryCatch(run_traced(E, f, ...), error=function(e) list(error=conditionMessage(e)))
  if (!is.null(r$error)) { cat("  ERROR:", r$error, "\n"); cases[[name]] <<- r; return(invisible()) }
  r$ret <- conv(if (is.data.frame(r$ret)) as.list(r$ret) else r$ret)
  r$trace <- lapply(r$trace, function(tc) { tc$args <- lapply(tc$args, thin); tc })
  cases[[name]] <<- r
}
bcg <- dat.bcg
bcg$ni <- with(bcg, tpos + tneg + cpos + cneg)
bcg <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg)
u1 <- rma(yi, vi, ni=ni, data=bcg, method="DL")
u2 <- rma(yi, vi, mods=~ablat, ni=ni, data=bcg, method="DL")
bn <- bcg; bn$ni[4] <- NA
u3 <- rma(yi, vi, ni=ni, data=bn, method="DL")
u4 <- rma(as.vector(bcg$yi), as.vector(bcg$vi), method="DL")
nm <- escalc(measure="SMD", m1i=m1i, sd1i=sd1i, n1i=n1i, m2i=m2i, sd2i=sd2i, n2i=n2i, data=dat.normand1999)
u5 <- rma(yi, vi, data=nm, method="REML")
mh <- rma.mh(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, measure="OR")
pt <- rma.peto(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
FN <- "funnel.rma"
add("funnel.ni", FN, u1, yaxis="ni")
add("funnel.ninv", FN, u1, yaxis="ninv")
add("funnel.sqrtni", FN, u1, yaxis="sqrtni")
add("funnel.sqrtninv", FN, u1, yaxis="sqrtninv", ylim=c(0.1, 0.01))
add("funnel.lni", FN, u1, yaxis="lni")
add("funnel.ni.mods", FN, u2, yaxis="ni")
add("funnel.ni.na", FN, u3, yaxis="lni")
add("funnel.ni.none", FN, u4, yaxis="ni")
add("funnel.ni.attr", FN, u5, yaxis="sqrtni")
add("funnel.ni.mh", FN, mh, yaxis="ni")
add("funnel.ni.peto", FN, pt, yaxis="lni")
est <- function(g) list(beta=num(g$beta), k=g$k, k.all=g$k.all)
# labbe: person-time measures
nw <- dat.nielweise2008
v1 <- rma(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRR", method="DL")
v2 <- rma(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRD", method="DL")
v3 <- rma(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRSD", method="REML")
nz <- nw; nz$x1i[2] <- NA
v4 <- rma(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nz, measure="IRR", method="DL")
nw0 <- nw; nw0$x1i[3] <- 0; nw0$x2i[3] <- 0
v5 <- rma(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw0, measure="IRR", method="FE")
m1 <- rma.mh(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRR")
m2 <- rma.mh(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRD")
LB <- "labbe.rma"
add("labbe.irr", LB, v1)
add("labbe.irr.all", LB, v1, ci=TRUE, pi=TRUE, grid=TRUE, legend=TRUE)
add("labbe.irr.flip", LB, v1, flip=TRUE, transf=exp)
add("labbe.ird", LB, v2, ci=TRUE)
add("labbe.ird.pi", LB, v2, pi=TRUE, lim=c(0, 1))
add("labbe.irsd", LB, v3, pi=TRUE, legend=TRUE)
add("labbe.irr.na", LB, v4)
add("labbe.irr.00", LB, v5)
add("labbe.mh.irr", LB, m1, ci=TRUE)
add("labbe.mh.ird", LB, m2, flip=TRUE)
add("labbe.mh.irr.pi", LB, m1, pi=TRUE, legend=TRUE)
add("labbe.mh.or.pi", LB, mh, pi=TRUE, ci=TRUE, legend=TRUE)
add("labbe.peto.pi", LB, pt, pi=TRUE)
# labbe(pi=TRUE) for rma.uni with method FE / EE is an R error (predict() has no pi.lb there); ci=TRUE works
bF <- rma(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, measure="OR", method="FE")
vE <- rma(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRR", method="EE")
add("labbe.fe.pi", LB, bF, pi=TRUE)
add("labbe.ee.pi", LB, vE, pi=TRUE)
add("labbe.fe.ci", LB, bF, ci=TRUE, legend=TRUE)
add("labbe.ee.ci", LB, vE, ci=TRUE)
# funnel() with sample-size y-axes for rma.glmm (refline given: the Julia GLMM fit differs from lme4's at about 3e-5)
# and for rma.mv (sigma2 held at the value R's nlminb stops at)
gl <- rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, measure="OR", model="UM.FS")
add("funnel.ni.glmm", FN, gl, yaxis="ni", refline=0)
add("funnel.lni.glmm", FN, gl, yaxis="lni", refline=0)
mvf <- rma.mv(yi, vi, random=~1|trial, data=bcg, method="REML", sigma2=0.31324353332939392)
add("funnel.ni.mv", FN, mvf, yaxis="ni")
add("funnel.sqrtninv.mv", FN, mvf, yaxis="sqrtninv", ylim=c(0.1, 0.01))
# labbe(pi=TRUE) for rma.uni with method CE is the same R error as for FE / EE
bC <- rma(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, measure="OR", method="CE")
vC <- rma(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRR", method="CE")
add("labbe.ce.pi", LB, bC, pi=TRUE)
add("labbe.ce.pi.ci", LB, bC, pi=TRUE, ci=TRUE)
add("labbe.ce.irr.pi", LB, vC, pi=TRUE)
add("labbe.ce.ci", LB, bC, ci=TRUE, legend=TRUE)
# funnel() for rma.mv with moderators: residuals of rstandard.rma.mv / rstudent.rma.mv (sigma2 held fixed)
mvm <- rma.mv(yi, vi, mods=~ablat, random=~1|trial, data=bcg, method="ML", sigma2=0.05)
add("funnel.mv.mods", FN, mvm)
add("funnel.mv.mods.vi", FN, mvm, yaxis="vi")
add("funnel.mv.mods.seinv", FN, mvm, yaxis="seinv")
add("funnel.mv.mods.ni", FN, mvm, yaxis="ni")
add("funnel.mv.mods.rstudent", FN, mvm, type="rstudent")
mvm2 <- rma.mv(yi, vi, mods=~ablat+year, random=~1|alloc, data=bcg, method="REML", sigma2=0.02)
add("funnel.mv.mods2", FN, mvm2, level=c(90, 95, 99), shade=c("white", "gray55", "gray75"), refline=0, legend=TRUE)
write_json(list(meta=list(R=R.version.string, metafor="5.3.4"),
                est=list(u1=est(u1), u2=est(u2), v1=est(v1), v2=est(v2), v3=est(v3), v4=est(v4), v5=est(v5)),
                cases=cases), "oracle-flb.json", auto_unbox=TRUE, digits=NA, na="string", pretty=FALSE, null="null")
cat("done", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors\n")
