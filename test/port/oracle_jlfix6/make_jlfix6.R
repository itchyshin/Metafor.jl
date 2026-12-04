# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for two points left open by the independent check of oracle_jlfix4:
#   1. funnel(yaxis="wi") of rma.mh / rma.peto fits that have studies without an estimate (k.yi < k). funnel.rma()
#      replaces x$not.na by x$not.na.yivi before it calls weights(x), so R warns ("number of items to replace is not a
#      multiple of replacement length") and plots the first k.yi weights against the k.yi studies
#   2. escalc(measure="UCOR") where the Gauss series of 2F1 converges slowly (ni of 5 to 9, abs(ri) down to 1e-9), and
#      where gsl::hyperg_2F1() is too large (even ni of 8 to 22, abs(ri) up to 0.06). Next to R's values the JSON holds a
#      reference that uses no power series: Euler's integral of 2F1 by adaptive quadrature (stats::integrate)
# The harness (every graphics call is recorded) is read from ../oracle_jlfix3/make_jlfix3.R. All inputs are stored in
# the JSON.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix6.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
src <- readLines("../oracle_jlfix3/make_jlfix3.R")
i1 <- grep("^num <- function", src)[1]; i2 <- grep("^# -+ fits", src)[1] - 1
eval(parse(text=src[i1:i2]))                     # num, conv, FORM, mk_env, E, cases, thin, add, est, ests
nas <- function(v) lapply(v, function(z) if (is.na(z)) NULL else z)      # NA -> null
FN <- "funnel.rma"; W <- suppressWarnings

# ------------------------------------------------------------------ 1. funnel(yaxis="wi"), studies without an estimate
yt <- function(t) dat.yusuf1985[dat.yusuf1985$table == t,]
y6 <- yt("6"); y11 <- yt("11"); y12 <- yt("12b")                       # k = 22, 24, 16 (rows), with NA and zero cells
nw <- dat.nielweise2008; nw$x1i[c(2, 7)] <- 0; nw$x2i[c(2, 7)] <- 0; nw$x1i[5] <- NA      # person-time data
ca <- dat.collins1985a
tb <- function(d) list(ai=nas(d$ai), n1i=nas(d$n1i), ci=nas(d$ci), n2i=nas(d$n2i), slab=as.character(d$trial))
DATA <- list(y6=tb(y6), y11=tb(y11), y12=tb(y12),
             nw=list(x1i=nas(nw$x1i), t1i=nas(nw$t1i), x2i=nas(nw$x2i), t2i=nas(nw$t2i), slab=nw$authors),
             ca=list(ai=nas(ca$d.xti), n1i=nas(ca$nti), ci=nas(ca$d.xci), n2i=nas(ca$nci), slab=as.character(ca$id)))
FITS <- list(
  y6M   = W(rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y6, slab=trial)),
  y6R   = W(rma.mh(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y6, slab=trial, subset=2:21)),
  y6P   = W(rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y6, slab=trial)),
  y11M  = W(rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y11, slab=trial, subset=-c(1, 24))),
  y11P  = W(rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y11, slab=trial)),
  y12M  = W(rma.mh(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y12, slab=trial)),
  y12P  = W(rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y12, slab=trial, subset=c(16:9, 1:6))),
  nwI   = W(rma.mh(measure="IRR", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=nw, slab=authors)),
  nwIs  = W(rma.mh(measure="IRR", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=nw, slab=authors, subset=2:9)),
  caM   = W(rma.mh(measure="OR", ai=d.xti, n1i=nti, ci=d.xci, n2i=nci, data=ca, slab=id)),
  caP   = W(rma.peto(ai=d.xti, n1i=nti, ci=d.xci, n2i=nci, data=ca, slab=id, subset=id != 3)),
  y11D  = W(rma.mh(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y11, slab=trial)))    # RD: every study has an estimate
SUBSET <- list(y6R=2:21, y11M=setdiff(1:24, c(1, 24)), y12P=c(16:9, 1:6), nwIs=2:9, caP=which(ca$id != 3))
RWARN <- list()
addw <- function(name, ...) {                    # add(), and R's warnings in RWARN
  w <- character(0)
  withCallingHandlers(add(name, ...), warning=function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  RWARN[[name]] <<- as.list(w)
}
for (nm in names(FITS)) {
  g <- FITS[[nm]]
  ests[[nm]] <- list(beta=num(g$beta), k=g$k, k.f=g$k.f, k.yi=g$k.yi, k.all=g$k.all, weights=num(weights(g)))
  addw(paste0("WI.", nm), FN, g, yaxis="wi")
}
addw("WI.y6M.label", FN, FITS$y6M, yaxis="wi", label="all", legend=TRUE)
addw("WI.y6P.vec", function() E$funnel.rma(FITS$y6P, yaxis="wi", pch=rep(21:24, 6)[1:22], col=rep(c("red", "blue"), 11), bg=rep(c("gray80", "white"), 11), label=3))
addw("WI.y11M.atransf", FN, FITS$y11M, yaxis="wi", atransf=exp, level=c(90, 99), refline=0)
addw("WI.y12P.ylim", FN, FITS$y12P, yaxis="wi", ylim=c(0, 30), digits=c(1, 1))
addw("WI.nwI.slab", function() E$funnel.rma(FITS$nwI, yaxis="wi", slab=paste("S", 1:9), label="out"))
addw("WI.caM.back", FN, FITS$caM, yaxis="wi", back="white", shade="gray90", hlines="gray70")
addw("SEI.y6M", FN, FITS$y6M)                                          # the other axes are untouched
addw("NI.y11P", FN, FITS$y11P, yaxis="ni")

# ------------------------------------------------------------------ 2. escalc(measure="UCOR")
pieces <- function(f, r, hi) {      # integral of f over [0, hi], split at r, 10 r, 100 r, ... (the integrand bends at r)
  br <- c(0, if (r > 0) r * 10^(0:20), hi); br <- sort(unique(br[br <= hi]))
  sum(sapply(seq_len(length(br) - 1), function(i) integrate(f, br[i], br[i + 1], rel.tol=1e-13, abs.tol=0, subdivisions=4000L)$value))
}
F1int <- function(n, r) {            # 2F1(1/2, 1/2; (n-2)/2; 1 - r^2), n >= 5, after t = cos(s)^2
  cc <- (n - 2) / 2
  f <- function(s) sin(s)^(n - 4) / sqrt(sin(s)^2 + r^2 * cos(s)^2)
  exp(lgamma(cc) - lgamma(0.5) - lgamma(cc - 0.5)) * 2 * pieces(f, abs(r), pi / 2)
}
F2int <- function(n, r) {            # 2F1(1, 1; n/2; 1 - r^2), n >= 5, after t = 1 - s^2
  cc <- n / 2
  f <- function(s) 2 * s^(2 * cc - 3) / (r^2 + (1 - r^2) * s^2)
  (cc - 1) * pieces(f, abs(r), 1)
}
h17 <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))
small <- expand.grid(ni=c(5, 6, 7, 8, 9, 11), ri=c(1e-9, -1e-7, 1e-5, -1e-4, 3e-4, -5e-4, 1e-3, 4e-3, -0.02, 0.07, 0.2, -0.31, 0.33))
gslbad <- expand.grid(ni=c(8, 10, 12, 14, 16, 18, 20, 22), ri=c(0.0007, -0.003, 0.011, 0.025, -0.052, 0.06))
wide <- expand.grid(ni=c(5, 6, 13, 24, 27, 50, 75, 200, 403, 2000, 40001), ri=c(1e-6, -0.002, 0.04, 0.1, -0.25, 0.3, 0.32, 0.5, -0.8, 0.97, 0.9999))
frac <- data.frame(ni=c(5.5, 6.25, 7.9, 9.5, 12.4, 30.7, 6.25, 8.5), ri=c(1e-5, 2e-4, -0.01, 0.05, 0.2, -0.3, 0.6, 1e-8))   # ni not a whole number
edge <- data.frame(ni=c(12, 7, 10, 9, 4, 5, 3, 6, 5), ri=c(0, 0, 1, -1, 0.3, 0, 0.5, 1, -1))
UC <- list()
for (nm in c("small", "gslbad", "wide", "frac", "edge")) {
  d <- get(nm)
  eL <- W(escalc(measure="UCOR", ri=ri, ni=ni, data=d)); eU <- W(escalc(measure="UCOR", ri=ri, ni=ni, data=d, vtype="UB"))
  x <- 1 - d$ri^2; ok <- d$ni >= 5 & x < 1
  UC[[nm]] <- list(ri=h17(d$ri), ni=d$ni, yi=h17(as.numeric(eL$yi)), vi=h17(as.numeric(eL$vi)), vi_ub=h17(as.numeric(eU$vi)),
                   gF1=h17(W(gsl::hyperg_2F1(1/2, 1/2, (d$ni - 2)/2, x))), gF2=h17(W(gsl::hyperg_2F1(1, 1, d$ni/2, x))),
                   iF1=h17(sapply(seq_len(nrow(d)), function(i) if (ok[i]) tryCatch(F1int(d$ni[i], d$ri[i]), error=function(e) NA) else NA)),
                   iF2=h17(sapply(seq_len(nrow(d)), function(i) if (ok[i]) tryCatch(F2int(d$ni[i], d$ri[i]), error=function(e) NA) else NA)))
}

meta <- list(metafor=as.character(packageVersion("metafor")), R=R.version.string, gsl=as.character(packageVersion("gsl")), generator="make_jlfix6.R")
writeLines(toJSON(list(meta=meta, data=DATA, subset=SUBSET, est=ests, cases=cases, rwarn=RWARN, ucor=UC), auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix6.json")
cat(length(cases), "cases;", sum(sapply(cases, function(c) !is.null(c$error))), "R errors\n")
for (nm in names(UC)) cat(nm, "points", length(UC[[nm]]$ni), "no reference:", sum(UC[[nm]]$iF1 == "NA"), sum(UC[[nm]]$iF2 == "NA"), "\n")
for (nm in names(FITS)) cat(nm, "k", FITS[[nm]]$k, "k.yi", FITS[[nm]]$k.yi, "warnings:", unlist(RWARN[[paste0("WI.", nm)]]), "\n")
