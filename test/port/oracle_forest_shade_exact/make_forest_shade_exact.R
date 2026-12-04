# Oracle for the colours of forest(predstyle = "shade") and addpoly(predstyle = "shade"), all 10000 of them, as exact
# strings (R metafor 5.3-4). R's last colour is decided by a comparison in the last bit (the density at the upper end
# against the minimum density), so the oracle keeps the inputs as hexadecimal doubles:
#   exact: addpoly.default() with a given estimate and SE of the prediction interval (normal and t based); the same
#          doubles go into the Julia function, so every colour has to agree;
#   fits:  forest.rma() of 62 fits, with R's own pred and pi.se of each fit (hexadecimal). The fit of R depends on the
#          BLAS library in the last bit (here: the one named in 'blas' below), hence so does R's last colour.
# Colours are stored run-length encoded. Run from this folder:
#   ORACLE_LIB=$R_LIBS_5_3_4 Rscript make_forest_shade_exact.R
source("../oracle_forest_jlfix1/trace-lib.R"); E <- mk_env()
hx <- function(x) sprintf("%a", x)
enc <- function(cols) { r <- rle(cols); list(n=length(cols), values=r$values, lengths=r$lengths) }
shadecols <- function(f, ...) {
  r <- run_traced(E, f, ...)
  rc <- Filter(function(t) t$fn == "rect" && length(t$args$col) > 1000, r$trace)
  unlist(rc[[1]]$args$col)
}
b <- dat.bcg; b$slab <- paste0("T", b$trial)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=b)
resD <- rma(yi, vi, data=dat, method="DL", slab=slab)
hk <- dat.hackshaw1998; rd <- dat.raudenbush1985; kn <- dat.konstantopoulos2011
ml <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.molloy2014)

# ------------------------------------------------------------------ fits: forest.rma(res, predstyle="shade", ...)
fits <- list()
fit <- function(nm, res, ..., level=95, predtype=NULL) {
  p <- if (is.null(predtype)) predict(res, level=level) else predict(res, level=level, predtype=predtype)
  args <- c(list(res, predstyle="shade"), list(...), if (level != 95) list(level=level), if (!is.null(predtype)) list(predtype=predtype))
  cols <- do.call(shadecols, c(list("forest.rma"), args))
  fits[[nm]] <<- list(pred=hx(p$pred), pi_se=hx(p$pi.se), dist=p$pi.dist, ddf=hx(if (is.null(p$pi.ddf)) Inf else p$pi.ddf), level=level, cols=enc(cols))
}
for (k in 20:37) for (m in c("DL","REML")) fit(paste0("hk", k, m), rma(yi, vi, data=hk[1:k,], method=m, measure="OR"))
for (k in 6:19) fit(paste0("rd", k, "PM"), rma(yi, vi, data=rd[1:k,], method="PM", measure="SMD"))
rD <- rma(yi, vi, data=rd, method="DL", measure="SMD"); rK <- rma(yi, vi, data=rd, method="REML", test="knha", measure="SMD")
fit("rdDL", rD); fit("rdK", rK); fit("knDL", rma(yi, vi, data=kn, method="DL", measure="SMD"))
fit("rdDL.atransf.exp", rD, atransf=exp); fit("rdDL.t", rD, predtype="t"); fit("rdK.riley", rK, predtype="riley"); fit("rdDL90", rD, level=90)
fit("bcgREML", rma(yi, vi, data=dat))
fit("rdDL.transf.exp", rD, transf=exp); fit("bcgREML.transf.exp", rma(yi, vi, data=dat), transf=exp)
mD <- rma(yi, vi, data=ml, method="DL")
fit("molloyDL.transf.tanh", mD, transf=tanh); fit("molloyDL.transf.ztor", mD, transf=transf.ztor)

# ------------------------------------------------------------------ exact: addpoly.default() with given doubles
exact <- list()
ex <- function(nm, pred, se, dist="norm", ddf=Inf, level=95) {
  a <- (100 - level) / 100
  crit <- if (dist == "norm") qnorm(a/2, lower.tail=FALSE) else qt(a/2, df=ddf, lower.tail=FALSE)
  pil <- structure(pred - crit*se, se=se, dist=dist, ddf=ddf); piu <- pred + crit*se
  cols <- shadecols(function() {
    E$forest.rma(resD, addfit=FALSE, ylim=c(-3, resD$k+5), rows=3:(resD$k+2), alim=c(-6,6), xlim=c(-12,10))
    E$addpoly.default(pred, ci.lb=pred - se/3, ci.ub=pred + se/3, pi.lb=pil, pi.ub=piu, rows=1, level=level, predstyle="shade")
  })
  exact[[nm]] <<- list(pred=hx(pred), pi_se=hx(se), pi_lb=hx(as.numeric(pil)), pi_ub=hx(piu), dist=dist, ddf=hx(ddf), level=level, cols=enc(cols))
}
for (nm in names(fits)) if (!grepl("transf", nm)) { f <- fits[[nm]]
  ex(paste0("fit.", nm), as.numeric(f$pred), as.numeric(f$pi_se), f$dist, as.numeric(f$ddf), f$level) }
set.seed(20261130)
for (i in 1:40) ex(sprintf("rnd.norm.%02d", i), runif(1, -1, 1), runif(1, 0.05, 0.6), level=c(95, 90, 99, 80)[(i %% 4) + 1])
for (i in 1:12) ex(sprintf("rnd.t.%02d", i), runif(1, -1, 1), runif(1, 0.05, 0.6), dist="t", ddf=c(3, 5, 12, 30.5, 7, 100)[(i %% 6) + 1], level=c(95, 90)[(i %% 2) + 1])

# the annotation of all 16 rows of dat.molloy2014 with transf=tanh (row 7 is 0.17500000000000002 in R: rounds to 0.18)
labs <- function(...) { r <- run_traced(E, "forest.rma", ...); as.character(unlist(lapply(Filter(function(t) t$fn == "text", r$trace), function(t) t$args$labels))) }
labels <- list(molloy.tanh=labs(mD, transf=tanh), molloy.atransf.tanh=labs(mD, atransf=tanh), rd.atransf.exp=labs(rD, atransf=exp, digits=4))

# R's own nmath and C library values (hexadecimal), for the helpers the colours rest on
p <- c(runif(300), 10^-runif(60, 0, 12), 1 - 10^-runif(60, 0, 10), 0.025, 0.975, 0.05, 0.95, 0.005, 0.995, 0.1, 0.9)
x <- c(rnorm(300, 0, 3), runif(100, -8, 8)); z <- c(rnorm(200), ml$yi)
nm <- list(p=hx(p), qnorm=hx(qnorm(p)), qnorm2=hx(qnorm(p, 0.3, 0.7)), x=hx(x), dnorm=hx(dnorm(x)), dnorm2=hx(dnorm(x, 0.3, 0.7)),
           z=hx(z), tanh=hx(tanh(z)), exp=hx(exp(z)))
write_json(list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor")), platform=R.version$platform,
                          blas=basename(dirname(dirname(dirname(extSoftVersion()[["BLAS"]]))))),
                fits=fits, exact=exact, labels=labels, nmath=nm),
           "oracle-forest-shade-exact.json", auto_unbox=TRUE, digits=NA, pretty=FALSE)
cat("fits", length(fits), "exact", length(exact), "\n")
