# Oracle for the axis labels and titles of plot(profile(fit)) (R metafor 5.3-4): the xlab, ylab and main of every plot()
# call that plot.profile.rma() makes, for rma.uni (also sqrt=TRUE, exp=TRUE), location-scale models (one and two scale
# coefficients), selection models (one and two delta, tau^2) and rma.mv (two sigma^2, one of them fixed, one named
# component, a tau^2 / rho structure with one tau^2 fixed, exp=TRUE). Only the labels are stored (deparsed plotmath).
# Run from this folder:  ORACLE_LIB=$R_LIBS_5_3_4 Rscript make_profile_labels.R
source("../oracle_forest_jlfix1/trace-lib.R"); E <- mk_env()
bcg <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
kn <- dat.konstantopoulos2011[1:40,]; bk <- dat.berkey1998
cases <- list()
add <- function(name, fit, ...) {
  p <- suppressWarnings(profile(fit, progbar=FALSE, steps=3, plot=FALSE, ...))
  r <- run_traced(E, "plot.profile.rma", p)
  pl <- Filter(function(t) t$fn == "plot", r$trace)
  cases[[name]] <<- lapply(pl, function(t) list(xlab=t$args$xlab, ylab=t$args$ylab, main=t$args$main))
  cat(name, ":", sapply(cases[[name]], function(z) paste(z$xlab, "|", z$ylab, "|", z$main)), "\n")
}
u <- rma(yi, vi, data=bcg)
add("uni", u); add("uni.sqrt", u, sqrt=TRUE); add("uni.exp", u, exp=TRUE); add("uni.ml.exp", rma(yi, vi, data=bcg, method="ML"), exp=TRUE)
l1 <- rma(yi, vi, scale=~1, data=bcg); l2 <- rma(yi, vi, scale=~ablat, data=bcg)
add("ls.q1", l1); add("ls.q2", l2); add("ls.q2.alpha2", l2, alpha=2); add("ls.q2.exp", l2, alpha=1, exp=TRUE)
s1 <- selmodel(rma(yi, vi, data=bcg, method="ML"), type="logistic"); s2 <- selmodel(rma(yi, vi, data=bcg, method="ML"), type="beta")
add("sel.d1", s1); add("sel.d1.tau2", s1, tau2=1); add("sel.d1.delta", s1, delta=1); add("sel.d2", s2); add("sel.d2.delta2", s2, delta=2)
m2 <- rma.mv(yi, vi, random=~1|district/school, data=kn)
m2f <- rma.mv(yi, vi, random=~1|district/school, data=kn, sigma2=c(0.05, NA))
m1 <- rma.mv(yi, vi, random=~1|district, data=kn)
add("mv2", m2); add("mv2.sigma2.2", m2, sigma2=2); add("mv2.sigma2.1", m2, sigma2=1); add("mv2.fixed", m2f); add("mv2.exp", m2, exp=TRUE)
add("mv2.sigma2.2.exp", m2, sigma2=2, exp=TRUE); add("mv1", m1); add("mv1.exp", m1, exp=TRUE)
h <- rma.mv(yi, vi, mods=~0+outcome, random=~outcome|trial, struct="HCS", data=bk)
hf <- rma.mv(yi, vi, mods=~0+outcome, random=~outcome|trial, struct="HCS", data=bk, tau2=c(0.01, NA))
add("hcs", h); add("hcs.tau2.2", h, tau2=2); add("hcs.rho", h, rho=1); add("hcs.fixed", hf); add("hcs.fixed.tau2.2", hf, tau2=2)
write_json(list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor"))), cases=cases),
           "oracle-profile-labels.json", auto_unbox=TRUE, pretty=TRUE)
