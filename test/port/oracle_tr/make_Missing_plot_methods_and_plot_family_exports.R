# SPDX-License-Identifier: GPL-2.0-only
#
# R oracle for the translation group "Missing plot methods and plot-family exports":
#   plot.permutest.rma.uni, plot.vif.rma, points.regplot, plot.rma.mv, plot.rma.glmm, qqnorm.rma.mv,
#   qqnorm.rma.glmm, gosh / gosh.rma, addpoly (generic).
# metafor 5.3-4 (Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later) is re-run with every graphics primitive
# recorded (same harness as planning/w3/trace-lib.R; hist() calls also store par("usr") afterwards).
# Simulated data only (set.seed below); no dataset rows are bundled.
#
# Run: Rscript make_Missing_plot_methods_and_plot_family_exports.R   (writes the .json beside this file)

lib534 <- "/Users/z3437171/metafor-work/Rlib-5.3-4"
if (dir.exists(lib534)) .libPaths(c(lib534, .libPaths()))
suppressMessages(library(metafor)); suppressMessages(library(jsonlite))
VERSION <- as.character(packageVersion("metafor"))
args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)])))
OUT <- file.path(here, "Missing_plot_methods_and_plot_family_exports.json")

# ------------------------------------------------------------------------------------------------ trace harness
num <- function(x) if (is.null(x)) NULL else unname(as.numeric(x))
conv <- function(v) {
  if (is.null(v)) return(NULL)
  if (is.function(v)) return("<function>")
  if (is.expression(v) || is.call(v) || is.name(v)) return(paste(deparse(v), collapse = ""))
  if (is.data.frame(v)) return(lapply(as.list(v), conv))
  if (is.matrix(v) && is.numeric(v)) return(list(dim = dim(v), colnames = colnames(v), data = conv(as.vector(v))))
  if (is.list(v)) return(lapply(v, conv))
  if (inherits(v, "noquote")) v <- unclass(v)
  if (is.factor(v)) return(as.character(v))
  if (is.numeric(v)) {
    v <- unname(as.vector(v))
    if (all(is.finite(v))) return(v)
    return(lapply(v, function(z) if (is.nan(z)) "NaN" else if (is.na(z)) "NA" else if (z == Inf) "Inf" else if (z == -Inf) "-Inf" else z))
  }
  if (is.logical(v)) return(unname(as.vector(v)))
  if (is.character(v)) return(unname(as.vector(v)))
  paste(deparse(v), collapse = "")
}
FORM <- list(plot = c("x", "y"), points = c("x", "y"), lines = c("x", "y"), segments = c("x0", "y0", "x1", "y1"),
  text = c("x", "y", "labels"), polygon = c("x", "y"), axis = c("side", "at", "labels"), abline = c("a", "b"),
  arrows = c("x0", "y0", "x1", "y1"), rect = c("xleft", "ybottom", "xright", "ytop"), mtext = c("text", "side", "line"),
  title = c("main", "sub", "xlab", "ylab"), legend = c("x", "y", "legend"), box = character(0), layout = c("mat"),
  hist = c("x"), density = c("x"))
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
      rec <- list(fn = fn, args = lapply(a, conv))
      rv <- orig(...)
      if (fn == "plot" || (fn == "hist" && !isFALSE(a$plot))) rec$usr <- num(par("usr"))
      if (fn %in% c("hist", "density")) rec$ret <- list(breaks = conv(rv$breaks), counts = conv(rv$counts),
        density = conv(rv$density), x = conv(if (fn == "density") rv$x else NULL), y = conv(if (fn == "density") rv$y else NULL),
        bw = conv(rv$bw))
      E$.trace[[length(E$.trace) + 1]] <- rec
      invisible(rv)
    }
    E[[fn]] <- f
  })
  # plot() on a vif.rma object must dispatch to the traced copy of plot.vif.rma (S3 lookup would find the untraced one)
  tplot <- E$plot
  E$plot <- function(x, ...) if (inherits(x, "vif.rma")) E$plot.vif.rma(x, ...) else tplot(x, ...)
  E
}
E <- mk_env()
run_traced <- function(f, ..., pre = NULL) {
  E$.trace <- list(); pdf(NULL); on.exit(dev.off())
  if (!is.null(pre)) { pre(); E$.trace <- list() }
  ret <- f(...)
  list(ret = ret, trace = E$.trace, usr = num(par("usr")))
}
cases <- list()
add <- function(name, group, f, ..., pre = NULL, input = NULL) {
  cat("case", name, "\n")
  r <- tryCatch(withCallingHandlers(run_traced(f, ..., pre = pre), warning = function(w) invokeRestart("muffleWarning")),
                error = function(e) list(error = conditionMessage(e)))
  if (!is.null(r$error)) cat("  ERROR:", r$error, "\n")
  r$ret <- conv(r$ret)
  r$group <- group
  if (!is.null(input)) r$input <- input
  cases[[name]] <<- r
}

# ------------------------------------------------------------------------------------------------ simulated data
set.seed(20261128)
k <- 6
x1 <- round(rnorm(k), 3)
x2 <- round(0.8 * x1 + rnorm(k, sd = 0.4), 3)
vi <- round(runif(k, 0.02, 0.12), 4)
yi <- round(0.2 + 0.3 * x1 + rnorm(k, sd = sqrt(vi + 0.04)), 4)
n1i <- sample(30:80, k); n2i <- sample(30:80, k)
ai <- rbinom(k, n1i, 0.25); ci <- rbinom(k, n2i, 0.35)
bi <- n1i - ai; di <- n2i - ci
dat <- data.frame(yi = yi, vi = vi, x1 = x1, x2 = x2, ai = ai, bi = bi, ci = ci, di = di)
CT <- list(threshold = 1e-12, maxiter = 1000)

resDL  <- rma(yi, vi, data = dat, method = "DL")
resFE  <- rma(yi, vi, data = dat, method = "FE")
resR   <- rma(yi, vi, data = dat, method = "REML", control = CT)
resM   <- rma(yi, vi, mods = ~ x1 + x2, data = dat, method = "DL")
resMk  <- rma(yi, vi, mods = ~ x1 + x2, data = dat, method = "DL", test = "knha")
resM1  <- rma(yi, vi, mods = ~ x1, data = dat, method = "DL")
kL <- 14
datLS <- data.frame(z1 = round(rnorm(kL), 3), vi = round(runif(kL, 0.01, 0.08), 4))
datLS$yi <- round(0.1 + 0.4 * datLS$z1 + rnorm(kL, sd = sqrt(datLS$vi + exp(-2.5 + 1.2 * datLS$z1))), 4)
resLS  <- rma(yi, vi, mods = ~ z1, scale = ~ z1, data = datLS, method = "ML")
resMH  <- rma.mh(ai = ai, bi = bi, ci = ci, di = di, data = dat, measure = "OR")
resPT  <- rma.peto(ai = ai, bi = bi, ci = ci, di = di, data = dat)
resMV  <- rma.mv(yi, vi, random = ~ 1 | id, data = cbind(dat, id = seq_len(k)))
resGL  <- rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = dat, model = "UM.FS", method = "EE")

# ------------------------------------------------------------------------------------------------ permutest inputs
pdesc <- function(p) {
  out <- list(class = class(p), zval.perm = conv(p$zval.perm), beta.perm = conv(p$beta.perm), QM.perm = conv(p$QM.perm),
    names = names(p$zval.perm), zval = conv(p$zval), beta = conv(p$beta), QM = conv(p$QM), btt = conv(p$btt),
    ddf = conv(p$ddf), p = p$p, int.only = p$int.only, int.incl = p$int.incl, skip.beta = p$skip.beta,
    alternative = p$alternative, p2defn = p$p2defn, stat = p$stat)
  if (inherits(p, "permutest.rma.ls")) out <- c(out, list(zval.alpha.perm = conv(p$zval.alpha.perm),
    alpha.perm = conv(p$alpha.perm), QS.perm = conv(p$QS.perm), alpha.names = names(p$zval.alpha.perm),
    zval.alpha = conv(p$zval.alpha), alpha = conv(p$alpha), QS = conv(p$QS), att = conv(p$att),
    ddf.alpha = conv(p$ddf.alpha), q = p$q, Z.int.only = p$Z.int.only, Z.int.incl = p$Z.int.incl, skip.alpha = p$skip.alpha))
  out
}
pI   <- permutest(resDL, exact = TRUE, progbar = FALSE)
pM   <- permutest(resM, exact = TRUE, progbar = FALSE)
pMk  <- permutest(resMk, exact = TRUE, progbar = FALSE)
set.seed(7); pLS <- permutest(resLS, iter = 300, progbar = FALSE)   # random permutations; the port plots R's draws
PIN <- list(pI = pdesc(pI), pM = pdesc(pM), pMk = pdesc(pMk), pLS = pdesc(pLS))

P <- "plot.permutest.rma.uni"
add("perm.int.default", P, E[[P]], pI, input = "pI")
add("perm.int.dens", P, E[[P]], pI, lwd = c(2, 1, 1, 4), legend = TRUE, input = "pI")
add("perm.int.lwd1", P, E[[P]], pI, lwd = 1, input = "pI")
add("perm.int.lwd2", P, E[[P]], pI, lwd = c(3, 2), legend = "topleft", input = "pI")
add("perm.int.lwd3", P, E[[P]], pI, lwd = c(1, 0, 2), legend = list(x = "bottomright", cex = 0.8, inset = 0.05), input = "pI")
add("perm.int.freq", P, E[[P]], pI, freq = TRUE, lwd = c(2, 1, 1, 4), input = "pI")
add("perm.int.trim", P, E[[P]], pI, trim = 0.1, lwd = c(2, 1, 1, 0), input = "pI")
add("perm.int.breaks", P, E[[P]], pI, breaks = 8, col = "gray", border = "white", col.out = "orange", col.ref = "black",
    col.density = "green", adjust = 0.5, lwd = c(2, 1, 1, 4), input = "pI")
add("perm.int.greater", P, E[[P]], pI, alternative = "greater", input = "pI")
add("perm.int.less", P, E[[P]], pI, alternative = "less", input = "pI")
add("perm.int.px2", P, E[[P]], pI, p2defn = "px2", input = "pI")
add("perm.int.coef", P, E[[P]], pI, stat = "coef", lwd = c(2, 1, 1, 4), input = "pI")
add("perm.int.err.trim", P, E[[P]], pI, trim = 0.5, input = "pI")
add("perm.int.err.legend", P, E[[P]], pI, legend = 3, lwd = c(2, 1, 1, 4), input = "pI")
add("perm.int.err.none", P, E[[P]], pI, beta = NA, input = "pI")
add("perm.mods.default", P, E[[P]], pM, input = "pM")
add("perm.mods.QM", P, E[[P]], pM, QM = TRUE, lwd = c(2, 1, 1, 4), legend = TRUE, input = "pM")
add("perm.mods.QM.only", P, E[[P]], pM, QM = TRUE, beta = NA, lwd = c(2, 1, 1, 4), input = "pM")
add("perm.mods.QM.trim", P, E[[P]], pM, QM = TRUE, beta = 2, trim = 0.2, input = "pM")
add("perm.mods.beta1", P, E[[P]], pM, beta = 1, input = "pM")
add("perm.mods.beta.str", P, E[[P]], pM, beta = "x2", stat = "coef", input = "pM")
add("perm.mods.beta.neg", P, E[[P]], pM, beta = -1, p2defn = "px2", lwd = c(2, 1, 1, 4), input = "pM")
add("perm.mods.err.btt", P, E[[P]], pM, beta = 7, input = "pM")
add("perm.knha.QM", P, E[[P]], pMk, QM = TRUE, lwd = c(2, 1, 1, 4), input = "pMk")
add("perm.knha.coef", P, E[[P]], pMk, beta = 2:3, stat = "coef", alternative = "less", input = "pMk")
add("perm.ls.default", P, E[[P]], pLS, input = "pLS")
add("perm.ls.QMQS", P, E[[P]], pLS, QM = TRUE, QS = TRUE, lwd = c(2, 1, 1, 4), input = "pLS")
add("perm.ls.alpha12", P, E[[P]], pLS, alpha = 1:2, beta = NA, alternative = "greater", lwd = c(2, 1, 1, 4), input = "pLS")
add("perm.ls.alpha.px2", P, E[[P]], pLS, alpha = 2, beta = NA, p2defn = "px2", trim = 0.1, input = "pLS")
add("perm.ls.alpha.NA", P, E[[P]], pLS, alpha = NA, beta = 2, stat = "coef", input = "pLS")
add("perm.ls.alpha.str", P, E[[P]], pLS, alpha = "z1", input = "pLS")
add("perm.err.class", P, E[[P]], resDL)

# ------------------------------------------------------------------------------------------------ vif inputs
vdesc <- function(v) {
  if (!is.null(v$alpha)) return(list(beta = vdesc(v[[1]]), alpha = vdesc(v[[2]])))
  list(class = class(v), vifs = conv(v$vifs), names = names(v$vifs), m = sapply(v$vif, function(z) z$m),
       sim = conv(v$sim))
}
vM   <- vif(resM, sim = 200, seed = 1, progbar = FALSE)
vMb  <- vif(resM, btt = list(2, 3), sim = 100, seed = 2, progbar = FALSE)
vM0  <- vif(resM)
vLS2 <- rma(yi, vi, mods = ~ x1 + x2, scale = ~ x1 + x2, data = dat, method = "ML")
vL   <- vif(vLS2, sim = 50, seed = 3, progbar = FALSE)
VIN <- list(vM = vdesc(vM), vMb = vdesc(vMb), vL = vdesc(vL), vM0 = list(class = class(vM0), vifs = conv(vM0$vifs), sim = NULL))

V <- "plot.vif.rma"
add("vif.default", V, E[[V]], vM, input = "vM")
add("vif.dens", V, E[[V]], vM, lwd = c(2, 1), input = "vM")
add("vif.lwd1", V, E[[V]], vM, lwd = 3, input = "vM")
add("vif.freq", V, E[[V]], vM, freq = TRUE, lwd = c(2, 1), input = "vM")
add("vif.trim", V, E[[V]], vM, trim = 0.2, lwd = c(2, 1), breaks = 10, col = "gray", border = "white",
    col.out = "orange", col.density = "green", adjust = 2, input = "vM")
add("vif.nolines", V, E[[V]], vM, lwd = 0, input = "vM")
add("vif.btt", V, E[[V]], vMb, lwd = c(2, 1), input = "vMb")
add("vif.ls", V, E[[V]], vL, lwd = c(2, 1), input = "vL")
add("vif.err.nosim", V, E[[V]], vM0, input = "vM0")
add("vif.err.trim", V, E[[V]], vM, trim = 0.5, input = "vM")
add("vif.err.class", V, E[[V]], resM)

# ------------------------------------------------------------------------------------------------ points.regplot
rdesc <- function(rp) list(xi = conv(rp$xi), yi = conv(rp$yi), pch = conv(rp$pch), psize = conv(rp$psize),
  col = conv(rp$col), bg = conv(rp$bg), order = conv(rp$order), label = conv(rp$label), slab = conv(rp$slab),
  pred = conv(rp$pred), offset = conv(attr(rp, "offset")), labsize = conv(attr(rp, "labsize")))
rp1 <- local({ pdf(NULL); on.exit(dev.off()); regplot(resM1) })
rp2 <- local({ pdf(NULL); on.exit(dev.off()); regplot(resM1, label = c(1, 4, 6), offset = c(2, 1.5), labsize = 0.8, pch = 22) })
rp3 <- local({ pdf(NULL); on.exit(dev.off()); regplot(resM, mod = "x2", label = "all", pred = FALSE, offset = 3) })
RIN <- list(rp1 = rdesc(rp1), rp2 = rdesc(rp2), rp3 = rdesc(rp3))
R <- "points.regplot"
blank <- function() { plot.new(); plot.window(xlim = c(-3, 3), ylim = c(-2, 2)) }
add("pts.default", R, E[[R]], rp1, pre = blank, input = "rp1")
add("pts.label", R, E[[R]], rp2, pre = blank, input = "rp2")
add("pts.label.all", R, E[[R]], rp3, pre = blank, input = "rp3")
add("pts.dots", R, E[[R]], rp2, col = "red", pre = blank, input = "rp2")
add("pts.err.class", R, E[[R]], resM1, pre = blank)

# ------------------------------------------------------------------------------------------------ stubs (R errors)
add("stub.plot.rma.mv", "plot.rma.mv", E[["plot.rma.mv"]], resMV)
add("stub.plot.rma.mv.qq", "plot.rma.mv", E[["plot.rma.mv"]], resMV, qqplot = TRUE)
add("stub.plot.rma.glmm", "plot.rma.glmm", E[["plot.rma.glmm"]], resGL)
add("stub.qqnorm.rma.mv", "qqnorm.rma.mv", E[["qqnorm.rma.mv"]], resMV)
add("stub.qqnorm.rma.glmm", "qqnorm.rma.glmm", E[["qqnorm.rma.glmm"]], resGL)
add("stub.plot.rma.mv.wrong", "plot.rma.mv", E[["plot.rma.mv"]], resDL)
add("stub.qqnorm.rma.glmm.wrong", "qqnorm.rma.glmm", E[["qqnorm.rma.glmm"]], resDL)

# ------------------------------------------------------------------------------------------------ gosh
gdesc <- function(g) list(res = conv(as.list(g$res)), incl = conv(unname(g$incl) * 1), fit = conv(unname(g$fit)),
  k = g$k, int.only = g$int.only, method = g$method, measure = g$measure, class = class(g))
G <- list()
gadd <- function(name, ...) {
  cat("gosh", name, "\n")
  r <- tryCatch(gdesc(suppressMessages(gosh(...))), error = function(e) list(error = conditionMessage(e)))
  if (!is.null(r$error)) cat("  ERROR:", r$error, "\n")
  G[[name]] <<- r
}
gadd("gosh.DL", resDL, progbar = FALSE)
gadd("gosh.FE", resFE, progbar = FALSE)
gadd("gosh.REML", resR, progbar = FALSE)
gadd("gosh.mods", resM1, progbar = FALSE)
gadd("gosh.MH", resMH, progbar = FALSE)
gadd("gosh.PETO", resPT, progbar = FALSE)
gadd("gosh.subsets.big", resDL, subsets = 1000, progbar = FALSE)   # N.tot = 63 <= 1000: exact
gadd("gosh.err.subsets", resDL, subsets = 1, progbar = FALSE)
gadd("gosh.err.mv", resMV, progbar = FALSE)
gadd("gosh.err.glmm", resGL, progbar = FALSE)
gadd("gosh.err.ls", resLS, progbar = FALSE)
gadd("gosh.err.k1", rma(yi, vi, data = dat[1, ], method = "DL"), progbar = FALSE)
gadd("gosh.err.dots", resDL, progbar = FALSE, foo = 1)

# ------------------------------------------------------------------------------------------------ addpoly generic
fp <- function() { plot.new(); plot.window(xlim = c(-3, 3), ylim = c(-3, 2)) }
# the generic is called from a function whose environment is E, so UseMethod() finds the traced methods there
callgen <- function(...) addpoly(...); environment(callgen) <- E
add("addpoly.generic.rma", "addpoly", callgen, resDL, row = -1, mlab = "RE Model", pre = fp)
add("addpoly.method.rma", "addpoly", E[["addpoly.rma"]], resDL, row = -1, mlab = "RE Model", pre = fp)
add("addpoly.generic.default", "addpoly", callgen, c(0.1, 0.3), vi = c(0.01, 0.02), rows = c(-1, -2),
    mlab = c("A", "B"), pre = fp)
add("addpoly.generic.err", "addpoly", callgen, "a", pre = fp)

meta <- list(metafor = VERSION, lib = .libPaths()[1], R = R.version.string, created = format(Sys.time(), tz = "UTC"),
  note = "Simulated data (set.seed(20261128)); traces as planning/w3/TRACE-SPEC.md; hist records carry usr when plotted.")
DATA <- list(yi = yi, vi = vi, x1 = x1, x2 = x2, ai = ai, bi = bi, ci = ci, di = di, ls = as.list(datLS))
writeLines(toJSON(list(meta = meta, data = DATA, permutest = PIN, vif = VIN, regplot = RIN, cases = cases, gosh = G),
                  auto_unbox = TRUE, digits = NA, null = "null", na = "string"), OUT)
cat("wrote", OUT, ":", length(cases), "trace cases,", sum(sapply(cases, function(z) !is.null(z$error))), "errors;",
    length(G), "gosh cases\n")
