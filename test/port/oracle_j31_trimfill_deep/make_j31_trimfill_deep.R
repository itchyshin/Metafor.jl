# J31 trimfill-deep (13 Dec 2026): element names of R's rma.uni.trimfill object and the coefficient names its methods return.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j31_trimfill_deep.R
suppressMessages(library(metafor)); library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
cases <- list(
  list(id="bcg/FE",  yi=dat$yi, vi=dat$vi, method="FE",  side=NULL),
  list(id="bcg/REML",yi=dat$yi, vi=dat$vi, method="REML",side=NULL),
  list(id="bcg/DL/right", yi=dat$yi, vi=dat$vi, method="DL", side="right"))
out <- list(metafor=as.character(packageVersion("metafor")), R=R.version.string, cases=list())
for (c in cases) {
  res <- rma(c$yi, c$vi, method=c$method)
  tf <- if (is.null(c$side)) trimfill(res) else trimfill(res, side=c$side)
  dm <- deltamethod(tf, fun=function(x) exp(x))
  out$cases[[c$id]] <- list(yi=c$yi, vi=c$vi, method=c$method, side=c$side, k0=tf$k0, names=names(tf),
                            fit_names=names(res), coef_names=names(coef(tf)), dm_names=rownames(dm$tab),
                            dm_est=unname(dm$tab$coef))
}
writeLines(toJSON(out, digits=NA, auto_unbox=TRUE, null="null", pretty=TRUE), "oracle-j31-trimfill-deep.json")
