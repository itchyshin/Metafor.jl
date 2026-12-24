.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))  # R 5.3-4 private library first
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(packageVersion("metafor") == "5.3.4")
# Golden text for print.rma.mv (metafor 5.3-4, print.rma.mv.r; Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later)
# and print.summary.rma for rma.mv fits (showfit = TRUE).  Simulated data only.
# Every case: a fit spec (same convention as planning/w5/make-w5-mv.R: column names + formulas as strings),
# optional robust() step, print arguments, R's printed lines, and the fitted quantities that the text is made of
# (so a port can check its renderer on R's own numbers, independent of optimiser agreement).
options(width = 80, show.signif.stars = TRUE)
out_file <- sub("\\.R$", ".json", sub("^make_", "", basename(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))))
out_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))

set.seed(20261128)
## ---------------------------------------------------------------- dataset "syn": 16 studies, 2-4 rows each
ns <- 16
nper <- sample(2:4, ns, replace = TRUE)
study <- rep(seq_len(ns), nper)
k <- length(study)
# outcome labels within a study (a study with 4 rows repeats one label)
outcome <- unlist(lapply(nper, function(n) c(sort(sample(c("A", "B", "C"), min(n, 3))), if (n > 3) sample(c("A", "B", "C"), n - 3))))
time <- unlist(lapply(nper, function(n) seq_len(n)))
district <- (study - 1) %/% 4 + 1
esid <- seq_len(k)
x <- round(rnorm(k), 3)
x2 <- round(runif(k), 3)
lon <- round(runif(ns, 0, 10), 3)[study]
lat <- round(runif(ns, 0, 10), 3)[study]
sp <- paste0("sp", sample(1:8, k, replace = TRUE))
u_study <- rnorm(ns, 0, 0.3)[study]
u_out <- c(A = 0.2, B = 0, C = -0.2)[outcome]
vi <- round(runif(k, 0.01, 0.08), 4)
yi <- round(0.3 + 0.15 * x + u_out + u_study + rnorm(k, 0, 0.15) + rnorm(k, 0, sqrt(vi)), 4)
syn <- data.frame(yi = yi, vi = vi, study = study, outcome = outcome, time = time, district = district,
                  esid = esid, x = x, x2 = x2, lon = lon, lat = lat, sp = sp, stringsAsFactors = FALSE)
# block-diagonal V (within-study sampling correlation 0.5)
Vblk <- vcalc(vi, cluster = study, obs = esid, rho = 0.5, data = syn)
Vblk <- round(Vblk, 8)
# a phylogeny-like correlation matrix for 8 species (simulated, positive definite)
set.seed(7)
B <- matrix(rnorm(64), 8); Cmat <- cov2cor(crossprod(B) + diag(8)); Cmat <- round(Cmat, 6)
dimnames(Cmat) <- list(paste0("sp", 1:8), paste0("sp", 1:8))

DS <- list(syn = list(cols = as.list(syn), mats = list(Vblk = Vblk, Cmat = Cmat),
                      mat_names = list(Cmat = rownames(Cmat))))   # JSON matrices lose dimnames
getd <- function(spec) as.data.frame(DS[[spec$data]]$cols, stringsAsFactors = FALSE)
nz <- function(v) as.numeric(sapply(v, function(z) if (is.null(z) || (is.list(z))) NA else z))
num <- function(x) if (is.null(x)) NULL else as.numeric(x)
mat <- function(m) if (is.null(m)) NULL else list(dim = dim(m), rownames = rownames(m), colnames = colnames(m), values = as.numeric(m))

fit_spec <- function(spec) {
  dat <- getd(spec); ds <- DS[[spec$data]]
  args <- list(data = dat, method = if (is.null(spec$method)) "REML" else spec$method)
  args$yi <- dat[[spec$yi]]
  args$V <- if (!is.null(spec$Vmat)) ds$mats[[spec$Vmat]] else dat[[spec$V]]
  if (!is.null(spec$mods)) args$mods <- as.formula(spec$mods)
  if (!is.null(spec$random))
    args$random <- if (length(spec$random) == 1) as.formula(spec$random[[1]]) else lapply(spec$random, as.formula)
  if (!is.null(spec$struct)) args$struct <- unlist(spec$struct)
  for (kk in c("test", "level", "intercept")) if (!is.null(spec[[kk]])) args[[kk]] <- spec[[kk]]
  if (!is.null(spec$dfs)) args$dfs <- if (is.character(spec$dfs)) spec$dfs else unlist(spec$dfs)
  if (!is.null(spec$btt)) args$btt <- unlist(spec$btt)
  for (kk in c("sigma2", "tau2", "rho", "gamma2", "phi")) if (!is.null(spec[[kk]])) args[[kk]] <- nz(spec[[kk]])
  if (!is.null(spec$R)) args$R <- lapply(spec$R, function(nm) ds$mats[[nm]])
  if (!is.null(spec$dist)) args$dist <- unlist(spec$dist)
  args$control <- if (is.null(spec$control)) list() else spec$control
  fit <- do.call(rma.mv, args)
  if (!is.null(spec$robust)) {
    fit <- robust(fit, cluster = dat[[spec$robust$cluster]], adjust = isTRUE(spec$robust$adjust))   # adjust absent = FALSE
  }
  fit
}

S <- function(random = NULL, ...) {
  s <- list(data = "syn", yi = "yi", V = "vi")
  if (!is.null(random)) s$random <- as.list(random)
  c(s, list(...))
}

do_print <- function(fit, pa) {
  args <- list(fit)
  if (!is.null(pa$digits)) args$digits <- pa$digits
  for (kk in c("showfit", "signif.stars", "signif.legend")) if (!is.null(pa[[kk]])) args[[kk]] <- pa[[kk]]
  if (!is.null(pa$num)) args$num <- pa$num
  if (!is.null(pa$legend)) args$legend <- if (identical(pa$legend, "NA")) NA else pa$legend
  if (isTRUE(pa$summary)) return(capture.output(print(if (is.null(pa$digits)) summary(fit) else summary(fit, digits = pa$digits))))
  capture.output(do.call(print, args))
}

summ <- function(f) {
  list(class = class(f), k = f$k, p = f$p, m = f$m, method = f$method, test = f$test, int.only = f$int.only,
       beta = num(f$beta), rownames = rownames(f$beta), se = num(f$se), zval = num(f$zval), pval = num(f$pval),
       ci.lb = num(f$ci.lb), ci.ub = num(f$ci.ub), ddf = num(f$ddf),
       sigma2 = num(f$sigma2), tau2 = num(f$tau2), rho = num(f$rho), gamma2 = num(f$gamma2), phi = num(f$phi),
       QE = num(f$QE), QEdf = num(f$QEdf), QEp = num(f$QEp), QM = num(f$QM), QMdf = num(f$QMdf), QMp = num(f$QMp), btt = num(f$btt),
       fit.stats = lapply(as.data.frame(f$fit.stats), num), struct = f$struct, withS = f$withS, withG = f$withG,
       withH = f$withH, withR = f$withR, Rfix = f$Rfix, vc.fix = lapply(f$vc.fix, function(z) if (is.null(z)) NULL else as.logical(z)),
       s.names = f$s.names, s.nlevels = num(f$s.nlevels), g.names = f$g.names, g.nlevels = num(f$g.nlevels),
       g.nlevels.f = num(f$g.nlevels.f), g.levels.f = f$g.levels.f, g.levels.k = num(f$g.levels.k),
       g.levels.comb.k = num(f$g.levels.comb.k), h.names = f$h.names, h.nlevels = num(f$h.nlevels),
       h.nlevels.f = num(f$h.nlevels.f), h.levels.f = f$h.levels.f, h.levels.k = num(f$h.levels.k),
       h.levels.comb.k = num(f$h.levels.comb.k), G = mat(f$G), H = mat(f$H),
       formulas = lapply(f$formulas, function(z) if (is.null(z)) NULL else paste(deparse(z), collapse = "")),
       robust = if (inherits(f, "robust.rma")) list(n = f$n, tcl = num(f$tcl), vbest = f$vbest, robumethod = f$robumethod) else NULL)
}

cases <- list()
add <- function(id, spec, pa = setNames(list(), character(0)), note = "") {
  w <- character(0)
  res <- tryCatch(withCallingHandlers(fit_spec(spec),
                  warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
                  error = function(e) e)
  if (inherits(res, "error")) {
    cat("ERROR", id, ":", conditionMessage(res), "\n")
    cases[[length(cases) + 1]] <<- list(id = id, spec = spec, print_args = pa, error = conditionMessage(res))
    return(invisible())
  }
  txt <- do_print(res, pa)
  cases[[length(cases) + 1]] <<- list(id = id, note = note, spec = spec, print_args = pa, warnings = as.list(w),
                                      text = txt, fit = summ(res))
  cat(sprintf("%-22s %3d lines\n", id, length(txt)))
}

ctl <- list(rel.tol = 1e-10)
## ---------------------------------------------------------------- sigma2 terms only
add("s1-int", S("~ 1 | study"))
add("s2-mods", S(c("~ 1 | study", "~ 1 | esid"), mods = "~ x"))
add("s2-nested-fit", S("~ 1 | district/study", mods = "~ x + x2"), list(showfit = TRUE), "nested factors, showfit")
add("s2-fixed", S(c("~ 1 | study", "~ 1 | esid"), sigma2 = list(NULL, 0.01)), setNames(list(), character(0)), "one sigma2 fixed")
add("s1-ML", S("~ 1 | study", method = "ML", mods = "~ x"), list(showfit = TRUE))
add("s1-R", S(c("~ 1 | sp", "~ 1 | study"), R = list(sp = "Cmat")), setNames(list(), character(0)), "R= given: column R")
add("s1-summary", S("~ 1 | study", mods = "~ x"), list(summary = TRUE), "print(summary(fit))")
## ---------------------------------------------------------------- no random effects (V only)
add("none-V", list(data = "syn", yi = "yi", Vmat = "Vblk"), setNames(list(), character(0)), "Variance Components: none")
add("none-V-mods", list(data = "syn", yi = "yi", Vmat = "Vblk", mods = "~ x"), list(showfit = TRUE))
## ---------------------------------------------------------------- G structures (~ inner | outer)
for (st in c("CS", "HCS", "UN", "DIAG", "ID"))
  add(paste0("G-", st), S("~ outcome | study", struct = st, control = ctl))
add("G-AR", S("~ time | study", struct = "AR", control = ctl))
add("G-HAR", S("~ time | study", struct = "HAR", control = ctl))
add("G-CAR", S("~ time | study", struct = "CAR", control = ctl))
add("G-UN-mods", S("~ outcome | study", struct = "UN", mods = "~ outcome - 1", control = ctl), setNames(list(), character(0)), "no intercept, QM over 3 coefs")
add("G-CS-rho-fixed", S("~ outcome | study", struct = "CS", rho = list(0.5)), setNames(list(), character(0)), "rho fixed")
add("G-HCS-tau2-fixed", S("~ outcome | study", struct = "HCS", tau2 = list(NULL, 0.05, NULL), control = ctl))
add("S-and-G", S(c("~ 1 | district", "~ outcome | study"), struct = "HCS", control = ctl))
add("G-SPEXP", S("~ lon + lat | district", struct = "SPEXP", control = ctl), setNames(list(), character(0)), "spatial: inner term")
add("G-SPGAU-long", S("~ lon + lat + x2 | district", struct = "SPGAU", control = ctl), setNames(list(), character(0)), "inner term > 15 chars")
add("G-GDIAG", S("~ x + x2 | study", struct = "GDIAG", control = ctl))
add("G-GEN", S("~ x | study", struct = "GEN", control = ctl))
## ---------------------------------------------------------------- G and H
add("GH-CS-AR", S(c("~ outcome | study", "~ time | district"), struct = c("CS", "AR"), control = ctl))
add("GH-UN-HCS", S(c("~ outcome | study", "~ outcome | district"), struct = c("UN", "HCS"), control = ctl))
add("GH-DIAG-UN", S(c("~ outcome | study", "~ outcome | district"), struct = c("DIAG", "UN"), control = ctl))
add("GH-ID-ID", S(c("~ outcome | study", "~ outcome | district"), struct = c("ID", "ID"), control = ctl))
## ---------------------------------------------------------------- t tests and print options
add("t-resid", S(c("~ 1 | study", "~ 1 | esid"), mods = "~ x + x2", test = "t"))
add("t-contain", S("~ 1 | district/study", mods = "~ x", test = "t", dfs = "contain"))
add("t-int", S("~ 1 | study", test = "t"))
add("opt-digits2", S(c("~ 1 | study", "~ 1 | esid"), mods = "~ x + x2"), list(digits = 2))
add("opt-nostars-num", S(c("~ 1 | study", "~ 1 | esid"), mods = "~ x + x2"), list(signif.stars = FALSE, num = TRUE))
add("opt-legend-only", S("~ 1 | study", mods = "~ x"), list(signif.stars = TRUE, signif.legend = FALSE))
add("opt-btt", S("~ 1 | study", mods = "~ x + x2", btt = list(2)), list(showfit = TRUE), "QM over one coefficient")
add("opt-int-digits", S("~ outcome | study", struct = "UN", control = ctl), list(digits = 3, signif.stars = FALSE))
## ---------------------------------------------------------------- robust()
add("rob-int", S("~ 1 | esid", robust = list(cluster = "study")), setNames(list(), character(0)), "unequal cluster sizes")
add("rob-mods", S(c("~ 1 | study", "~ 1 | esid"), mods = "~ x", robust = list(cluster = "study", adjust = TRUE)))
add("rob-legend-NA", S("~ 1 | esid", mods = "~ x", robust = list(cluster = "study")), list(legend = "NA"))
add("rob-legend-F", S("~ 1 | esid", mods = "~ x", robust = list(cluster = "study")), list(legend = FALSE, signif.stars = FALSE))
add("rob-equal", S("~ 1 | esid", robust = list(cluster = "district")), setNames(list(), character(0)), "equal cluster sizes")

res <- list(r_version = paste0("R ", R.version$major, ".", R.version$minor, "; metafor ", as.character(packageVersion("metafor"))),
            source = "metafor 5.3-4 print.rma.mv.r / print.summary.rma.r",
            tolerance = "text compared exactly; fitted numbers in 'fit' are R's (iterative ML/REML: rel.tol of the optimiser)",
            datasets = DS, cases = cases)
writeLines(toJSON(res, auto_unbox = TRUE, digits = NA, null = "null", na = "null", pretty = FALSE),
           file.path(out_dir, out_file))
cat("wrote", file.path(out_dir, out_file), "\n")
