# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for eight plot defects found by an independent check:
#   1. forest(fonts=): R sets the font before it computes 'cex' from strheight("O"), so the font changes the layout
#   2. funnel(yaxis="ni" / "ninv" / "lni" / ...) of fits made from raw data with an 'ni' argument (ZCOR, COR, PLO)
#   3. funnel() when a study is missing: trim-and-fill with no study filled in, rma.mh / rma.peto fits with NA
#      estimates, and fits made with 'subset'
#   4. the tick label "0" (not "-0") of an axis whose ticks pass through zero
#   5. the forest panel of plot(fit): the pdf device rounds the font size (9.96 pt at par("cex") = 0.83) to whole points
#   6. qqnorm() of rma.mh / rma.peto fits with NA estimates and 'label': R stops
#   7. plot(profile(fit)) with an NA in the profiled log-likelihood
# Own harness: every graphics call is recorded, and for text / mtext / axis also par("family") and par("font").
# Data sets: dat.bangertdrowns2004, dat.hackshaw1998, dat.mcdaniel1994, dat.molloy2014, dat.pritz1997, dat.bcg,
# dat.yusuf1985 (table 6), dat.berkey1998 (no data rows are stored).
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix3.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(x) if (is.null(x)) NULL else unname(as.numeric(x))
conv <- function(v) {
  if (is.null(v)) return(NULL)
  if (is.function(v)) return("<function>")
  if (is.expression(v) || is.call(v) || is.name(v)) return(paste(deparse(v), collapse = ""))
  if (is.data.frame(v)) return(lapply(as.list(v), conv))
  if (is.list(v)) return(lapply(v, conv))
  if (inherits(v, "noquote")) v <- unclass(v)
  if (is.factor(v)) return(as.character(v))
  if (is.numeric(v)) {
    v <- unname(as.vector(v))
    if (all(is.finite(v))) return(v)
    return(lapply(v, function(z) if (is.nan(z)) "NaN" else if (is.na(z)) "NA" else if (z == Inf) "Inf" else if (z == -Inf) "-Inf" else z))
  }
  if (is.logical(v)) { v <- unname(as.vector(v)); if (anyNA(v)) return(lapply(v, function(z) if (is.na(z)) "NA" else z)); return(v) }
  if (is.character(v)) return(unname(as.vector(v)))
  paste(deparse(v), collapse = "")
}
FORM <- list(plot=c("x","y"), points=c("x","y"), lines=c("x","y"), segments=c("x0","y0","x1","y1"),
  text=c("x","y","labels"), polygon=c("x","y"), axis=c("side","at","labels"), abline=c("a","b"),
  arrows=c("x0","y0","x1","y1"), rect=c("xleft","ybottom","xright","ytop"), mtext=c("text","side","line"),
  title=c("main","sub","xlab","ylab"), legend=c("x","y","legend"), rug=c("x"), box=character(0), grid=c("nx","ny"),
  layout=c("mat"), hist=c("x"), density=c("x"), qqnorm=c("y"), pairs=c("x"), symbols=c("x","y"))
mk_env <- function() {
  ns <- asNamespace("metafor"); E <- new.env(parent = parent.env(ns)); E$.trace <- list()
  for (nm in ls(ns, all.names = TRUE)) { o <- get(nm, envir = ns); if (is.function(o)) environment(o) <- E; assign(nm, o, envir = E) }
  for (fn in names(FORM)) local({ fn <- fn; fm <- FORM[[fn]]
    orig <- tryCatch(get(fn, envir = asNamespace("graphics")), error = function(e) get(fn, envir = asNamespace("stats")))
    f <- function(...) {
      a <- list(...); nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
      free <- setdiff(fm, nm); j <- 1
      for (i in seq_along(a)) if (nm[i] == "" && j <= length(free)) { nm[i] <- free[j]; j <- j + 1 }
      names(a) <- nm
      pf <- par("family"); pft <- par("font")
      rv <- orig(...)
      if (fn == "qqnorm" && isFALSE(a$plot.it)) return(invisible(rv))
      rec <- list(fn = fn, args = lapply(a, conv))
      if (fn %in% c("text", "mtext", "axis")) { rec$parfamily <- pf; rec$parfont <- pft }
      if (fn == "plot") rec$usr <- num(par("usr"))
      E$.trace[[length(E$.trace) + 1]] <- rec
      invisible(rv)
    }
    E[[fn]] <- f
  })
  tplot <- E$plot
  E$plot <- function(x, ...) if (inherits(x, "profile.rma")) E$plot.profile.rma(x, ...) else tplot(x, ...)
  tqq <- E$qqnorm
  E$qqnorm <- function(y, ...) if (inherits(y, "rma.uni")) E$qqnorm.rma.uni(y, ...) else if (inherits(y, "rma.mh")) E$qqnorm.rma.mh(y, ...) else
    if (inherits(y, "rma.peto")) E$qqnorm.rma.peto(y, ...) else tqq(y, ...)
  E
}
E <- mk_env()
cases <- list()
thin <- function(v) {
  if (!is.numeric(v) || length(v) <= 600 || !all(is.finite(v))) return(v)
  n <- length(v); i <- unique(round(seq(1, n, length.out=151)))
  list(thinned=TRUE, n=n, i=i, v=v[i], sum=sum(v), sumabs=sum(abs(v)))
}
add <- function(name, f, ...) {
  cat("case", name, "\n")
  E$.trace <- list(); pdf(NULL)
  r <- tryCatch({ ret <- (if (is.function(f)) f else get(f, envir = E))(...); list(ret = ret, trace = E$.trace) }, error = function(e) list(error = conditionMessage(e)))
  dev.off()
  if (!is.null(r$error)) cat("  ERROR:", r$error, "\n") else {
    rr <- r$ret
    r$ret <- if (is.list(rr) && all(c("x", "y") %in% names(rr))) c(list(x = conv(rr$x), y = conv(rr$y)), if (!is.null(rr$slab)) list(slab = conv(rr$slab)), if (!is.null(rr$fill)) list(fill = conv(rr$fill))) else NULL
    r$trace <- lapply(r$trace, function(tc) { tc$args <- lapply(tc$args, thin); tc })
  }
  cases[[name]] <<- r
}
est <- function(g) list(beta = num(g$beta), tau2 = num(g$tau2), k = g$k, k.f = g$k.f, se = num(g$se))
ests <- list()

# ------------------------------------------------------------------ fits
bd <- dat.bangertdrowns2004
bdD <- rma(yi, vi, data=bd, method="DL")                                   # k = 48
hk <- dat.hackshaw1998; hy <- as.numeric(hk$yi); hv <- as.numeric(hk$vi); hsl <- paste(hk$author, hk$year)
hS <- rma(hy, hv, method="SJ", slab=hsl)                                   # k = 37
mc <- dat.mcdaniel1994[1:60,]
mcZ <- rma(measure="ZCOR", ri=ri, ni=ni, data=mc, method="DL")             # k = 60, raw input with 'ni'
mcC <- rma(measure="COR", ri=ri, ni=ni, data=mc, method="HE")
ml <- dat.molloy2014
mZ <- rma(measure="ZCOR", ri=ri, ni=ni, data=ml, method="DL", slab=paste(authors, year))
mZs <- rma(measure="ZCOR", ri=ri, ni=ni, data=ml, method="DL", subset=c(1:5, 8:16))
tfZ <- trimfill(mZ); tfC <- trimfill(mcZ)
pz <- dat.pritz1997
pP <- rma(measure="PLO", xi=xi, ni=ni, data=pz, method="DL")
bc <- dat.bcg; bc$slab <- paste(bc$author, bc$year)
bRs <- rma(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bc, method="DL", slab=slab, subset=-c(2, 7))
tfRs <- trimfill(bRs)
bcNA <- bc; bcNA$tpos[3] <- NA
bNA <- rma(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcNA, method="DL", slab=slab)
tfNA <- trimfill(bNA)
hyNA <- hy; hyNA[5] <- NA
hNA <- rma(hyNA, hv, method="DL", slab=hsl)
tfHR <- trimfill(hNA, side="right")
yu <- dat.yusuf1985; yu6 <- yu[yu$table == "6",]
yMH <- rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=yu6, slab=trial)
yRR <- rma.mh(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=yu6, slab=trial)
yPT <- rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=yu6, slab=trial)
for (nm in c("bdD","hS","mcZ","mcC","mZ","mZs","pP","bRs","bNA","hNA","yMH","yRR","yPT")) ests[[nm]] <- est(get(nm))
for (nm in c("tfZ","tfC","tfRs","tfNA","tfHR")) ests[[nm]] <- c(est(get(nm)), list(k0=get(nm)$k0))
ests$yusuf <- list(k.yi=c(yMH$k.yi, yRR$k.yi, yPT$k.yi))
F <- "forest.rma"; FD <- "forest.default"; FN <- "funnel.rma"

# ------------------------------------------------------------------ 1. forest(fonts=) with dense rows
add("F.k48.plain", F, bdD)
add("F.k48.serif", F, bdD, fonts="serif")
add("F.k48.mono.sans", F, bdD, fonts=c("mono", "sans"))
add("F.k48.serif.bold", F, bdD, fonts=c(serif=2))
add("F.k48.faces3", F, bdD, fonts=c(serif=3, mono=1, sans=4), ilab=cbind(bd$grade), ilab.xpos=-2.5)
add("F.k48.palatino.bold", F, bdD, fonts=c(Palatino=2, Helvetica=1))
add("F.k48.bookman", F, bdD, fonts="Bookman")
add("F.k60.serif4", F, mcC, fonts=c(serif=4))
add("F.k60.mono.transf", F, mcZ, fonts="mono", transf=transf.ztor)
add("F.k37.serif.knha", F, hS, fonts="serif", addpred=TRUE)
add("FD.k37.serif", FD, hy, hv, slab=hsl, fonts="serif")
add("FD.k37.mono.w", FD, hy, hv, fonts=c(mono=2, serif=1), showweights=TRUE)
add("FD.k48.times.italic", FD, as.numeric(bd$yi), as.numeric(bd$vi), fonts=c(Times=3))
add("FC.k48.mono", function() E$forest.cumul.rma(cumul(bdD), fonts="mono"))
add("FC.k37.serif.bold", function() E$forest.cumul.rma(cumul(hS), fonts=c(serif=2, sans=1)))

# ------------------------------------------------------------------ 5. the forest panel of plot(fit), and forest() in a layout
add("PR.hS", "plot.rma.uni", hS)
add("PR.bd", "plot.rma.uni", bdD)
add("PR.mc", "plot.rma.uni", mcC)
add("PR.bNA", "plot.rma.uni", bNA)
add("PR.peto.yusuf", "plot.rma.peto", yPT)
add("PR.mh.yusuf.qq", "plot.rma.mh", yMH, qqplot=TRUE)
add("PR.mh.yusuf", "plot.rma.mh", yMH)
add("PR.peto.yusuf.qq", "plot.rma.peto", yPT, qqplot=TRUE)
add("F.mfrow33", function() { par(mfrow=c(3, 3)); E$forest.rma(bdD) })
add("F.mfrow22.serif", function() { par(mfrow=c(2, 2)); E$forest.rma(hS, fonts="serif") })
add("F.mfrow21", function() { par(mfrow=c(2, 1)); E$forest.rma(bdD) })

# ------------------------------------------------------------------ 2. funnel() with sample sizes of fits made with 'ni'
for (ya in c("ni", "ninv", "sqrtni", "sqrtninv", "lni")) add(paste0("FU.zraw.", ya), FN, mZ, yaxis=ya)
add("FU.zraw.ni.label", FN, mZ, yaxis="ni", label="all", legend=TRUE)
for (ya in c("ni", "ninv", "lni")) add(paste0("FU.tfzraw.", ya), FN, tfZ, yaxis=ya)
for (ya in c("ni", "lni")) add(paste0("FU.tfmc.", ya), FN, tfC, yaxis=ya)
add("FU.mcraw.cor.ninv", FN, mcC, yaxis="ninv")
add("FU.plo.ni", FN, pP, yaxis="ni", xlab="Log odds")
add("FU.plo.sqrtni.atransf", FN, pP, yaxis="sqrtni", atransf=transf.ilogit, xlab="Proportion")
add("FU.zsub.ni", FN, mZs, yaxis="ni")
add("FU.zsub.lni", FN, mZs, yaxis="lni")

# ------------------------------------------------------------------ 3. funnel() when a study is missing or left out
add("FU.bNA", FN, bNA)
add("FU.tfNA", FN, tfNA)
add("FU.tfNA.legend", FN, tfNA, legend=TRUE)
add("FU.tfNA.label", FN, tfNA, label="all", yaxis="vi")
add("FU.hNA", FN, hNA)
add("FU.tfHR", FN, tfHR)
add("FU.sub", FN, bRs)
add("FU.sub.vec", FN, bRs, pch=1:13, col=rep(c("red", "blue", "darkgreen"), length.out=13), bg=rep(c("gray80", "white"), length.out=13), label="all")
add("FU.sub.slab", FN, bRs, slab=paste0("S", 1:13), label=3)
add("FU.sub.ni", FN, bRs, yaxis="ni")
add("FU.tfsub", FN, tfRs)
add("FU.peto.yusuf", FN, yPT)
add("FU.peto.yusuf.label", FN, yPT, label="all")
add("FU.peto.yusuf.vec", FN, yPT, pch=1:22, col=rep(c("red", "blue"), 11), bg=rep(c("gray80", "white"), 11), legend=TRUE)
add("FU.peto.yusuf.ninv", FN, yPT, yaxis="ninv")
add("FU.mh.yusuf", FN, yMH)
add("FU.mh.yusuf.ni", FN, yMH, yaxis="ni")
add("FU.mh.yusuf.lni.slab", FN, yMH, yaxis="lni", slab=paste0("T", 1:22), label="all")
add("FU.mhrr.yusuf.sqrtni", FN, yRR, yaxis="sqrtni")
add("FU.mhrr.yusuf.wi", FN, yRR, yaxis="wi")

# ------------------------------------------------------------------ 4. tick labels at zero
add("FU.zcor", FN, mZ)
add("FU.zcor.atransf", FN, mZ, atransf=transf.ztor)
add("FU.zcor.vinv", FN, mZ, yaxis="vinv", digits=3)
add("FU.default.zcor", function() E$funnel.default(as.numeric(mZ$yi), as.numeric(mZ$vi)))

# ------------------------------------------------------------------ 6. qqnorm() of fits with NA estimates
add("Q.peto.yusuf.true", "qqnorm.rma.peto", yPT, label=TRUE, pos=24)
add("Q.peto.yusuf.2", "qqnorm.rma.peto", yPT, label=2)
add("Q.mh.yusuf.all", "qqnorm.rma.mh", yMH, label="all")
add("Q.mh.yusuf.3.rstudent", "qqnorm.rma.mh", yMH, label=3, type="rstudent")
add("Q.peto.yusuf.none", "qqnorm.rma.peto", yPT)
add("Q.mh.yusuf.none", "qqnorm.rma.mh", yRR, grid=TRUE)

# ------------------------------------------------------------------ 7. plot(profile()) with NA in the log-likelihood
pfout <- function(p) c(list(comps=p$comps), if (p$comps > 1) list(parts=lapply(seq_len(p$comps), function(j) pfout(p[[j]]))) else
  conv(unclass(p)[sapply(unclass(p), function(z) is.numeric(z) || is.character(z) || is.logical(z) || is.expression(z) || is.call(z))]))
bk <- dat.berkey1998
Vb <- bldiag(lapply(split(bk[c("v1i","v2i")], bk$trial), as.matrix))
mvB <- rma.mv(yi, Vb, mods=~outcome-1, random=~outcome|trial, struct="UN", data=bk)
pfB <- suppressWarnings(profile(mvB, progbar=FALSE, steps=4, plot=FALSE))
pfR <- suppressWarnings(profile(mvB, rho=1, progbar=FALSE, steps=6, plot=FALSE))
pfN <- pfR; pfN$ll[2] <- NA; pfN$ll[5] <- NA                                # two points set to NA by hand as well
PFS <- list(B=c(pfout(pfB), list(method=pfB$method)), R=pfout(pfR), N=pfout(pfN))
nNA <- c(B=sum(sapply(seq_len(pfB$comps), function(j) sum(is.na(pfB[[j]]$ll)))), R=sum(is.na(pfR$ll)), N=sum(is.na(pfN$ll)))
add("PP.berkey.un", "plot.profile.rma", pfB)
add("PP.berkey.un.cline", "plot.profile.rma", pfB, cline=TRUE, ylab="ll")
add("PP.berkey.rho", "plot.profile.rma", pfR)
add("PP.berkey.rho.na", "plot.profile.rma", pfN, cline=TRUE)

writeLines(toJSON(list(meta=list(metafor="5.3.4", R=R.version.string), est=ests, profile=PFS, profile_na=as.list(nNA), cases=cases),
                  digits=NA, auto_unbox=TRUE, null="null", na="string"), "oracle-jlfix3.json")
cat("wrote", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors; NA in profiles:", nNA, "\n")
