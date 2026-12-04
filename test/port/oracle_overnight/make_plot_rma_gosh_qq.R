# SPDX-License-Identifier: GPL-2.0-only
#
# R oracle for: R's random numbers (runif, rnorm, sample), supsmu(), abbreviate(), gosh() with random subsets,
# plot.gosh.rma() for models with moderators (pairs layout) and with trim, plot.infl.rma.uni(slab.style = 3),
# plot.profile.rma() for objects with several components, qqnorm.rma.uni() with the pseudo confidence envelope,
# qqnorm.rma.mh() / qqnorm.rma.peto() with type = "rstudent", and plot.rma.uni() / plot.rma.mh() / plot.rma.peto() with
# qqplot = TRUE. metafor 5.3-4 (Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later) is re-run with every graphics
# primitive recorded (same harness as the other trace oracles). Simulated data only; no dataset rows are bundled.
#
# Run: Rscript make_plot_rma_gosh_qq.R   (writes plot_rma_gosh_qq.json beside this file)

lib534 <- "/Users/z3437171/metafor-work/Rlib-5.3-4"
if (dir.exists(lib534)) .libPaths(c(lib534, .libPaths()))
suppressMessages(library(metafor)); suppressMessages(library(jsonlite))
VERSION <- as.character(packageVersion("metafor"))
args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)])))
OUT <- file.path(here, "plot_rma_gosh_qq.json")
hex <- function(x) sprintf("%a", x)                    # exact (bit for bit) text form of a double

# ------------------------------------------------------------------------------------------------ trace harness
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
  if (is.logical(v)) return(unname(as.vector(v)))
  if (is.character(v)) return(unname(as.vector(v)))
  paste(deparse(v), collapse = "")
}
FORM <- list(plot = c("x", "y"), points = c("x", "y"), lines = c("x", "y"), segments = c("x0", "y0", "x1", "y1"),
  text = c("x", "y", "labels"), polygon = c("x", "y"), axis = c("side", "at", "labels"), abline = c("a", "b"),
  arrows = c("x0", "y0", "x1", "y1"), rect = c("xleft", "ybottom", "xright", "ytop"), mtext = c("text", "side", "line"),
  title = c("main", "sub", "xlab", "ylab"), legend = c("x", "y", "legend"), rug = c("x"), box = character(0),
  grid = c("nx", "ny"), layout = c("mat"), hist = c("x"), density = c("x"), qqnorm = c("y"), pairs = c("x"),
  symbols = c("x", "y"))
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
      rv <- orig(...)
      if (fn == "qqnorm" && isFALSE(a$plot.it)) return(invisible(rv))            # qqnorm(lb, plot.it = FALSE): no drawing
      if (fn == "lines" && inherits(a$x, "density")) { d <- a$x; a$x <- d$x; a <- c(a["x"], list(y = d$y), a[names(a) != "x"]) }
      if (fn == "pairs") a$x <- as.vector(data.matrix(a$x))
      rec <- list(fn = fn, args = lapply(a, conv))
      if (fn == "plot") rec$usr <- num(par("usr"))
      E$.trace[[length(E$.trace) + 1]] <- rec
      invisible(rv)
    }
    E[[fn]] <- f
  })
  # generics of other packages called on metafor objects must reach the traced copies of the methods
  tplot <- E$plot
  E$plot <- function(x, ...) if (inherits(x, "profile.rma")) E$plot.profile.rma(x, ...) else tplot(x, ...)
  tqq <- E$qqnorm
  E$qqnorm <- function(y, ...) if (inherits(y, "rma.uni")) E$qqnorm.rma.uni(y, ...) else if (inherits(y, "rma.mh")) E$qqnorm.rma.mh(y, ...) else
    if (inherits(y, "rma.peto")) E$qqnorm.rma.peto(y, ...) else tqq(y, ...)
  E
}
E <- mk_env()
cases <- list()
add <- function(name, f, ..., seed = NULL) {
  cat("case", name, "\n")
  E$.trace <- list(); pdf(NULL)
  if (!is.null(seed)) set.seed(seed)
  r <- tryCatch({ ret <- get(f, envir = E)(...); list(ret = ret, trace = E$.trace) }, error = function(e) list(error = conditionMessage(e)))
  dev.off()
  if (!is.null(r$error)) cat("  ERROR:", r$error, "\n") else r$ret <- if (is.list(r$ret) && all(c("x", "y") %in% names(r$ret))) list(x = conv(r$ret$x), y = conv(r$ret$y)) else NULL
  cases[[name]] <<- r
}

# ------------------------------------------------------------------------------------------------ data (simulated)
set.seed(20261130)
k <- 14
vi <- round(runif(k, 0.02, 0.3), 4)
x1 <- round(rnorm(k), 3)
yi <- round(0.3 + 0.4 * x1 + rnorm(k, 0, sqrt(vi + 0.08)), 4)
yi[5] <- yi[5] + 1.8                                              # one outlying study
first <- c("Abernathy", "Blackwood", "Castellanos", "Dimitriou", "Eisenberg", "Fitzgerald", "Goldschmidt", "Hernandez",
           "Ishikawa", "Jankowski", "Kowalczyk", "Lindqvist", "Montgomery", "Nakagawa")
slab <- paste0(first, " et al. ", 1990 + c(1, 3, 3, 5, 8, 8, 9, 12, 14, 14, 17, 20, 21, 24))
n1 <- sample(40:200, k, TRUE); n2 <- sample(40:200, k, TRUE)
ai <- rbinom(k, n1, 0.25); ci <- rbinom(k, n2, 0.35); bi <- n1 - ai; di <- n2 - ci
grp <- rep(1:5, length.out = k)
DATA <- list(yi = yi, vi = vi, x1 = x1, slab = slab, ai = ai, bi = bi, ci = ci, di = di, grp = grp)
dat <- data.frame(yi, vi, x1, slab, ai, bi, ci, di, grp, id = 1:k)
resDL <- rma(yi, vi, data = dat, method = "DL", slab = slab)
resM  <- rma(yi, vi, mods = ~ x1, data = dat, method = "DL", slab = slab)
resMH <- rma.mh(ai = ai, bi = bi, ci = ci, di = di, data = dat, measure = "OR", slab = slab)
resPT <- rma.peto(ai = ai, bi = bi, ci = ci, di = di, data = dat, slab = slab)

# ------------------------------------------------------------------------------------------------ random numbers
set.seed(101)
RNG <- list(seed = 101, runif = hex(runif(5)), rnorm = hex(rnorm(2000)), perm = sample(10), sub = sample(50, 7),
            probrep = sample(4:9, 40, replace = TRUE, prob = dbinom(4:9, 9, 0.5)), rnorm2 = hex(rnorm(3)))
set.seed(5); QN <- list(p = hex(c(runif(300), 10^-runif(100, 1, 17), 1 - 10^-runif(100, 1, 15))))
QN$q <- hex(qnorm(as.numeric(QN$p)))

# ------------------------------------------------------------------------------------------------ supsmu / abbreviate
set.seed(7)
SM <- list()
for (i in 1:30) {
  n <- sample(c(4:15, 20, 37, 60, 150), 1)
  x <- if (i %% 5 == 0) round(rnorm(n), 1) else rnorm(n)
  y <- x^2 + rnorm(n) * runif(1, 0.05, 1)
  bass <- if (i %% 3 == 0) sample(c(1, 4, 8, 10, 11), 1) else 0
  span <- if (i %% 7 == 0) runif(1, 0.05, 0.9) else "cv"
  wt <- if (i %% 4 == 0) runif(n, 0.2, 3) else rep(1, n)
  r <- supsmu(x, y, wt = wt, span = span, bass = bass)
  SM[[i]] <- list(x = x, y = y, wt = wt, bass = bass, span = span, rx = I(r$x), ry = I(r$y))
}
wl <- c(slab, "Alpha", "alphabet soup", "a", "ab", "abcd", "abcde", "  leading", "trailing  ", "two  spaces", "UPPER CASE WORDS",
  "mIxEd CaSe", "x1", "intercept", "allocrandom", "allocsystematic", "aeiou", "queue", "strengths", "New York City",
  "a b c d e f", "Study 1", "Study 10", "Study 11", "Study 2", "e", "ee", "eee x", "Hyphen-Ated et al 1973", "O'Brien (2001)",
  "d.f. total", "under_score_name", "123456789", "1a2e3i4o5u", "Zz", "the quick brown fox")
AB <- list(); kk <- 0
for (ml in c(1, 2, 4, 6, 8, 12)) {
  kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = ml, strict = FALSE, method = "left.kept", out = unname(abbreviate(wl, ml)))
  kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = ml, strict = TRUE, method = "left.kept", out = unname(abbreviate(wl, ml, strict = TRUE)))
  kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = ml, strict = FALSE, method = "both.sides", out = unname(abbreviate(wl, ml, method = "both.sides")))
}
kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = 4, strict = FALSE, method = "left.kept", dot = TRUE, out = unname(abbreviate(wl, 4, dot = TRUE)))
kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = 4, strict = FALSE, method = "left.kept", ucl = FALSE, out = unname(abbreviate(wl, 4, use.classes = FALSE)))

# ------------------------------------------------------------------------------------------------ gosh, random subsets
gdesc <- function(g) list(res = conv(as.list(g$res)), incl = conv(unname(as.matrix(g$incl)) * 1), nrow = nrow(g$incl),
                          fit = conv(g$fit), int.only = g$int.only)
G <- list()
G[["rand.DL"]]   <- gdesc(gosh(resDL, subsets = 300, progbar = FALSE, seed = 4321))
G[["rand.mods"]] <- gdesc(gosh(resM, subsets = 200, progbar = FALSE, seed = 99))
G[["rand.MH"]]   <- gdesc(gosh(resMH, subsets = 150, progbar = FALSE, seed = 7))
G[["rand.PETO"]] <- gdesc(gosh(resPT, subsets = 120, progbar = FALSE, seed = 8))
set.seed(31); G[["rand.noseed"]] <- gdesc(gosh(resDL, subsets = 100, progbar = FALSE))    # generator state from set.seed()

# ------------------------------------------------------------------------------------------------ plot.gosh.rma
d8 <- dat[1:8, ]
r8M <- rma(yi, vi, mods = ~ x1, data = d8, method = "DL"); r8 <- rma(yi, vi, data = d8, method = "DL")
g8M <- gosh(r8M, progbar = FALSE); g8 <- gosh(r8, progbar = FALSE)
add("gosh.pairs", "plot.gosh.rma", g8M)
add("gosh.pairs.out", "plot.gosh.rma", g8M, het = "QE", out = 2)
add("gosh.pairs.opts", "plot.gosh.rma", g8M, het = "tau2", breaks = 15, adjust = 1.5, lwd = 0, pch = 19, cex = 0.8, col = "blue", alpha = 0.4)
add("gosh.pairs.H2", "plot.gosh.rma", g8M, het = "H2", out = 5, col = c("#006400", "#FFA500"), border = "white")
add("gosh.pairs.trim", "plot.gosh.rma", g8M, trim = 0.02)
add("gosh.trim", "plot.gosh.rma", g8, trim = 0.05)
add("gosh.trim2", "plot.gosh.rma", g8, het = "tau2", trim = list(c(0, 0.1), c(0.02, 0.03)))

# ------------------------------------------------------------------------------------------------ plot.infl.rma.uni
infD <- influence(resDL)
add("infl.slab3", "plot.infl.rma.uni", infD, slab.style = 3)
add("infl.slab3.min6", "plot.infl.rma.uni", infD, slab.style = 3, minlength = 6, plotinf = 1:2)
add("infl.slab3.strict", "plot.infl.rma.uni", infD, slab.style = 3, strict = TRUE, plotinf = c(1, 7))

# ------------------------------------------------------------------------------------------------ plot.profile.rma
resMV <- rma.mv(yi, vi, random = ~ 1 | grp/id, data = dat)
pf <- profile(resMV, progbar = FALSE, steps = 5, plot = FALSE)
pfout <- function(p) c(list(comps = p$comps), if (p$comps > 1) list(parts = lapply(seq_len(p$comps), function(j) pfout(p[[j]]))) else
  conv(unclass(p)[sapply(unclass(p), function(z) is.numeric(z) || is.character(z) || is.logical(z) || is.expression(z) || is.call(z))]))
PF <- pfout(pf); PF$method <- pf$method
add("profile.multi", "plot.profile.rma", pf)
add("profile.multi.opts", "plot.profile.rma", pf, cline = TRUE, xlab = c("first", "second"), main = "M", ylab = "LL", pch = 21)
add("profile.multi.lims", "plot.profile.rma", pf, xlim = c(0, 0.5), ylim = c(-20, -5), refline = FALSE)

# ------------------------------------------------------------------------------------------------ qqnorm
add("qq.env", "qqnorm.rma.uni", resDL, seed = 1234)
add("qq.env.raw", "qqnorm.rma.uni", resDL, seed = 1, smooth = FALSE, reps = 200, bonferroni = TRUE, level = 90)
add("qq.env.mods.out", "qqnorm.rma.uni", resM, seed = 5, label = "out", type = "rstudent", bass = 4)
add("qq.env.col", "qqnorm.rma.uni", resDL, seed = 3, envelope = "lightblue", label = 3, pos = 24, grid = TRUE, lty = "dashed")
add("qq.env.state", "qqnorm.rma.uni", resDL, reps = 50, seed = NULL)
set.seed(77); x0 <- runif(2); add("qq.env.noseed", "qqnorm.rma.uni", resM, reps = 300)   # generator state carried on
cases[["qq.env.noseed"]]$pre <- list(seed = 77, runif = 2)
add("qq.mh.rstudent", "qqnorm.rma.mh", resMH, type = "rstudent", label = 2)
add("qq.peto.rstudent", "qqnorm.rma.peto", resPT, type = "rstudent", label = "all", pos = 2)
cases[["qq.env.state"]] <- NULL

# ------------------------------------------------------------------------------------------------ plot.rma.*, qqplot = TRUE
add("plot.uni.qq", "plot.rma.uni", resDL, qqplot = TRUE, seed = 11)
add("plot.uni.mods.qq", "plot.rma.uni", resM, qqplot = TRUE, seed = 12)
add("plot.mh.qq", "plot.rma.mh", resMH, qqplot = TRUE)
add("plot.peto.qq", "plot.rma.peto", resPT, qqplot = TRUE)

# the first three panels (forest, funnel, radial / fitted values) are covered by the plot.rma oracle without qqplot:
# keep the names of all recorded calls and the full records from the qqnorm() call on
for (nm in c("plot.uni.qq", "plot.uni.mods.qq", "plot.mh.qq", "plot.peto.qq")) {
  tr <- cases[[nm]]$trace; fns <- sapply(tr, function(t) t$fn)
  cases[[nm]]$fns <- fns
  cases[[nm]]$trace <- tr[max(which(fns == "qqnorm")):length(tr)]
}

meta <- list(metafor = VERSION, R = R.version.string, generator = "make_plot_rma_gosh_qq.R")
writeLines(toJSON(list(meta = meta, data = DATA, rng = RNG, qnorm = QN, supsmu = SM, abbr = AB, gosh = G, profile = PF,
                       cases = cases), digits = NA, auto_unbox = TRUE, null = "null"), OUT)
cat("wrote", OUT, "with", length(cases), "cases\n")
