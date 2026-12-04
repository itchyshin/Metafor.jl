# SPDX-License-Identifier: GPL-2.0-only
#
# R oracle, second set, for: abbreviate() of labels with non-ASCII characters, plot.infl.rma.uni(slab.style = 3) with
# such labels, supsmu() bit for bit (also with tied x values at the ends), and plot.profile.rma() of profile()
# objects with R's stored axis labels and titles (rma.mv with two sigma^2, one of two sigma^2 fixed, one named
# component, and a tau^2 / rho structure). metafor 5.3-4 (Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later) is
# re-run with every graphics primitive recorded; the harness and the simulated data are those of
# make_plot_rma_gosh_qq.R (its first part is evaluated here). No dataset rows are bundled.
#
# Run: Rscript make_plot_rma_gosh_qq_fix1.R   (writes plot_rma_gosh_qq_fix1.json beside this file)

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)])))
src <- readLines(file.path(here, "make_plot_rma_gosh_qq.R"))
eval(parse(text = src[seq_len(grep("^# -+ random numbers", src)[1] - 1)]))          # harness, data, fits
OUT <- file.path(here, "plot_rma_gosh_qq_fix1.json")
cases <- list()

# ------------------------------------------------------------------------------------------------ abbreviate
wl <- c("Ångström 2001", "Müller et al. 1999", "García-López (2010)", "François & Noël", "Sørensen 1987",
  "Łukasiewicz 2004", "Dvořák and Čapek", "Öztürk", "José", "naïve café crème", "Σωκράτης αβγ 12",
  "Иванов и Петров 1975", "中村 真一 2020", "straße", "no break space", "wide　space here",
  "é", "ééé", "à la carte", "Nakagawa 2012", "plain ascii words", "Ångström 2002", "Ångström 2001")
AB <- list(); kk <- 0
ab <- function(...) suppressWarnings(unname(abbreviate(...)))
for (ml in c(1, 3, 5, 8, 10, 14)) {
  kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = ml, strict = FALSE, method = "left.kept", out = ab(wl, ml))
  kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = ml, strict = TRUE, method = "left.kept", out = ab(wl, ml, strict = TRUE))
  kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = ml, strict = FALSE, method = "both.sides", out = ab(wl, ml, method = "both.sides"))
  kk <- kk + 1; AB[[kk]] <- list(x = wl, minlength = ml, strict = FALSE, method = "left.kept", ucl = FALSE, dot = TRUE,
                                 out = ab(wl, ml, use.classes = FALSE, dot = TRUE))
}
ABWARN <- list(nonascii = tryCatch({ abbreviate(wl[1], 5); "" }, warning = function(w) conditionMessage(w)),
               ascii = tryCatch({ abbreviate("plain ascii words", 5); "" }, warning = function(w) conditionMessage(w)),
               short = tryCatch({ abbreviate("é", 5); "" }, warning = function(w) conditionMessage(w)))

slabU <- sub("Abernathy", "Ångström", sub("Castellanos", "García-López", sub("Lindqvist", "Sørensen", slab)))
resU <- rma(yi, vi, data = dat, method = "DL", slab = slabU)
infU <- influence(resU)
suppressWarnings(add("infl.slab3.utf8", "plot.infl.rma.uni", infU, slab.style = 3))
suppressWarnings(add("infl.slab3.utf8.min10", "plot.infl.rma.uni", infU, slab.style = 3, minlength = 10, plotinf = 1:2))

# ------------------------------------------------------------------------------------------------ supsmu (bit for bit)
set.seed(77)
SM <- list()
for (i in 1:60) {
  n <- sample(c(4:15, 20, 25, 37, 60, 150), 1)
  x <- if (i %% 2 == 0) round(runif(n), 1) else if (i %% 5 == 0) round(rnorm(n), 1) else rnorm(n)
  y <- x^2 + rnorm(n) * runif(1, 0.05, 1)
  bass <- if (i %% 3 == 0) sample(c(1, 4, 8, 10, 11), 1) else 0
  span <- if (i %% 7 == 0) runif(1, 0.05, 0.9) else "cv"
  wt <- if (i %% 4 == 0) runif(n, 0.2, 3) else rep(1, n)
  r <- supsmu(x, y, wt = wt, span = span, bass = bass)
  SM[[i]] <- list(x = hex(x), y = hex(y), wt = hex(wt), bass = bass, span = if (is.character(span)) span else hex(span),
                  rx = I(hex(r$x)), ry = I(hex(r$y)))
}
# the case of the independent check: n = 25, x rounded to one decimal, four tied values next to the largest x
x <- c(0.7, 0.1, 0.3, 1, 0.6, 0.3, 0.4, 0.7, 0.7, 0.7, 0.9, 0.5, 0.9, 0.6, 0.8, 0.1, 0.8, 0, 0.8, 0.9, 0.9, 0.5, 0.6, 0.7, 0.3)
set.seed(3); y <- x * (1 - x) * 4 + rnorm(25, 0, 0.3)
r <- supsmu(x, y)
SM[[61]] <- list(x = hex(x), y = hex(y), wt = hex(rep(1, 25)), bass = 0, span = "cv", rx = I(hex(r$x)), ry = I(hex(r$y)))

# ------------------------------------------------------------------------------------------------ plot.profile.rma
dat$arm <- rep(c("a", "b"), length.out = k)
resMV  <- rma.mv(yi, vi, random = ~ 1 | grp/id, data = dat)                       # two sigma^2
resMVf <- rma.mv(yi, vi, random = ~ 1 | grp/id, data = dat, sigma2 = c(0.05, NA)) # the first one fixed
resCS  <- rma.mv(yi, vi, random = ~ arm | grp, struct = "CS", data = dat)         # one tau^2 and one rho
PFS <- list()
prof <- function(name, fit, ...) {
  p <- suppressWarnings(profile(fit, progbar = FALSE, steps = 4, plot = FALSE, ...))
  lab <- function(q) list(xlab = conv(q$xlab), title = conv(q$title), vc = q$vc)
  PFS[[name]] <<- if (p$comps > 1) lapply(seq_len(p$comps), function(j) lab(p[[j]])) else list(lab(p))
  add(paste0("profile.", name), "plot.profile.rma", p)
  add(paste0("profile.", name, ".cline"), "plot.profile.rma", p, cline = TRUE, pch = 21)
}
prof("mv2", resMV)
prof("mv2.sigma2.2", resMV, sigma2 = 2)
prof("mv2.fixed", resMVf)
prof("cs", resCS)
FITS <- list(mv2 = list(sigma2 = resMV$sigma2, ll = c(logLik(resMV))), mv2.fixed = list(sigma2 = resMVf$sigma2, ll = c(logLik(resMVf))),
             cs = list(tau2 = resCS$tau2, rho = resCS$rho, ll = c(logLik(resCS))))

meta <- list(metafor = VERSION, R = R.version.string, locale = Sys.getlocale("LC_CTYPE"), platform = R.version$platform)
writeLines(toJSON(list(meta = meta, data = list(arm = dat$arm, slabU = slabU), abbr = AB, abbrwarn = ABWARN, supsmu = SM,
                       profiles = PFS, fits = FITS, cases = cases), auto_unbox = TRUE, digits = NA, null = "null"), OUT)
cat("wrote", OUT, "\n")
