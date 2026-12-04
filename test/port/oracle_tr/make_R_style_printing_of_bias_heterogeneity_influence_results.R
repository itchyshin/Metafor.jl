# SPDX-License-Identifier: GPL-2.0-only
# Oracle for the translation group "R-style printing of bias/heterogeneity/influence results":
# print.fsn, print.regtest, print.ranktest, print.tes, print.hc.rma.uni, print.hettest,
# print.vif.rma, print.infl.rma.uni (metafor 5.3-4, Viechtbauer).
# Simulated data only.  Each case records the inputs, the call and the exact console text
# paste(capture.output(print(res, <pargs>)), collapse = "\n").
# Run: Rscript make_R_style_printing_of_bias_heterogeneity_influence_results.R  (writes the JSON beside it)

.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages({ library(metafor); library(jsonlite) })
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)])))
out_file <- file.path(here, "R_style_printing_of_bias_heterogeneity_influence_results.json")

# ------------------------------------------------------------------------------------------- data
mkds <- function(seed, k, mu, tau, outlier = 0) {
   set.seed(seed)
   ni <- sample(20:200, k, replace = TRUE)
   vi <- round(4 / ni * runif(k, 0.8, 1.2), 6)
   x1 <- round(rnorm(k), 4)
   x2 <- round(runif(k, 0, 10), 4)
   g  <- rep(1:3, length.out = k)
   yi <- round(mu + 0.15 * x1 + 0.6 * sqrt(vi) + rnorm(k, 0, sqrt(vi + tau^2)), 6)
   yi[3] <- yi[3] + outlier
   list(yi = yi, vi = vi, ni = ni, x1 = x1, x2 = x2, g2 = as.numeric(g == 2), g3 = as.numeric(g == 3))
}
DS <- list(
   pos  = mkds(101, 14, 0.30, 0.15),
   neg  = within(mkds(101, 14, 0.30, 0.15), yi <- -yi),
   null = mkds(202, 10, 0.00, 0.00),
   k5   = mkds(303,  5, 0.40, 0.10),
   out  = mkds(404, 12, 0.25, 0.10, outlier = 1.6)
)

# ------------------------------------------------------------------------------------------- cases
# fit: NULL -> the function gets raw yi/vi (+ ni when raw_ni); else list(method, mods, test, scale)
cases <- list()
add <- function(id, fn, ds, fit = NULL, args = list(), pargs = list(), raw_ni = FALSE, seed = NULL)
   cases[[length(cases) + 1]] <<- list(id = id, fn = fn, ds = ds, fit = fit, args = args, pargs = pargs,
                                       raw_ni = raw_ni, seed = seed)
RE <- list(method = "REML")

# fsn
add("fsn-rosenthal", "fsn", "pos")
add("fsn-rosenthal-d2", "fsn", "pos", pargs = list(digits = 2))
add("fsn-binomial", "fsn", "pos", args = list(type = "Binomial"))
add("fsn-orwin", "fsn", "pos", args = list(type = "Orwin"))
add("fsn-orwin-target", "fsn", "pos", args = list(type = "Orwin", target = 0.1))
add("fsn-rosenberg", "fsn", "pos", args = list(type = "Rosenberg"))
add("fsn-rosenberg-neg", "fsn", "neg", args = list(type = "Rosenberg"))
add("fsn-general", "fsn", "pos", args = list(type = "General"))
add("fsn-general-neg", "fsn", "neg", args = list(type = "General"))
add("fsn-general-target", "fsn", "pos", args = list(type = "General", target = 0.15))
add("fsn-general-EE", "fsn", "pos", args = list(type = "General", method = "EE"))
add("fsn-general-null", "fsn", "null", args = list(type = "General"))
add("fsn-rosenthal-null", "fsn", "null")
add("fsn-fit", "fsn", "pos", fit = RE)

# regtest
add("reg-default", "regtest", "pos", fit = RE)
add("reg-d3", "regtest", "pos", fit = RE, pargs = list(digits = 3))
add("reg-neg", "regtest", "neg", fit = RE)
add("reg-EE", "regtest", "pos", fit = list(method = "EE"))
add("reg-knha", "regtest", "pos", fit = list(method = "REML", test = "knha"))
add("reg-vi", "regtest", "pos", fit = RE, args = list(predictor = "vi"))
add("reg-lm", "regtest", "pos", fit = RE, args = list(model = "lm"))
add("reg-mods", "regtest", "pos", fit = list(method = "REML", mods = "x1"))
add("reg-raw-ni", "regtest", "pos", args = list(predictor = "ni"), raw_ni = TRUE)
add("reg-raw-ninv", "regtest", "pos", args = list(predictor = "ninv"), raw_ni = TRUE)
add("reg-raw-sqrtni", "regtest", "pos", args = list(predictor = "sqrtni"), raw_ni = TRUE)
add("reg-raw-sqrtninv", "regtest", "pos", args = list(predictor = "sqrtninv"), raw_ni = TRUE)
add("reg-retfit", "regtest", "pos", fit = RE, args = list(ret.fit = TRUE))

# ranktest
add("rank-default", "ranktest", "pos", fit = RE)
add("rank-d2", "ranktest", "pos", fit = RE, pargs = list(digits = 2))
add("rank-null", "ranktest", "null")

# tes
add("tes-default", "tes", "pos", fit = RE)
add("tes-raw", "tes", "pos")
add("tes-chi2", "tes", "pos", args = list(test = "chi2"))
add("tes-binom", "tes", "pos", args = list(test = "binom"))
add("tes-exact", "tes", "pos", args = list(test = "exact"))
add("tes-k5", "tes", "k5")
add("tes-two", "tes", "pos", args = list(tes.alternative = "two.sided"))
add("tes-nolim", "tes", "pos", args = list(find.lim = FALSE))
add("tes-d3", "tes", "pos", pargs = list(digits = 3))

# hc
add("hc-default", "hc", "pos", fit = RE)
add("hc-d2", "hc", "pos", fit = RE, pargs = list(digits = 2))
add("hc-null", "hc", "null", fit = list(method = "DL"))

# hettest
add("het-score", "hettest", "pos", fit = RE, args = list(boot = FALSE), seed = 1)
add("het-all", "hettest", "pos", fit = RE,
    args = list(test = c("lrt", "wald", "score", "ksn", "ksx2", "adn", "adx2"), boot = FALSE), seed = 2)
add("het-ML", "hettest", "pos", args = list(method = "ML", test = c("lrt", "score"), boot = FALSE), seed = 3)
add("het-boot", "hettest", "pos", fit = RE, args = list(test = c("score", "ksn"), boot = 50), seed = 42)

# vif
MV <- c("x1", "x2", "g2", "g3")
add("vif-default", "vif", "pos", fit = list(method = "REML", mods = MV))
add("vif-d2", "vif", "pos", fit = list(method = "REML", mods = MV), pargs = list(digits = 2))
add("vif-table", "vif", "pos", fit = list(method = "REML", mods = MV), args = list(table = TRUE))
add("vif-table-knha", "vif", "pos", fit = list(method = "REML", mods = MV, test = "knha"), args = list(table = TRUE))
add("vif-table-num", "vif", "pos", fit = list(method = "REML", mods = MV), args = list(table = TRUE),
    pargs = list(num = TRUE))
add("vif-btt1", "vif", "pos", fit = list(method = "REML", mods = MV), args = list(btt = 2))
add("vif-btt2", "vif", "pos", fit = list(method = "REML", mods = MV), args = list(btt = 4:5))
add("vif-bttlist", "vif", "pos", fit = list(method = "REML", mods = MV), args = list(btt = list(2, 3, 4:5)))
add("vif-bttchar", "vif", "pos", fit = list(method = "REML", mods = MV), args = list(btt = list("x", "g")))
add("vif-ls", "vif", "pos", fit = list(method = "REML", mods = c("x1", "x2"), scale = c("x1", "x2")))

# influence
add("infl-p1", "influence", "out", fit = RE)
add("infl-p1-infonly", "influence", "out", fit = RE, pargs = list(infonly = TRUE))
add("infl-p1-d2", "influence", "out", fit = RE, pargs = list(digits = 2))
add("infl-p2", "influence", "out", fit = list(method = "REML", mods = "x1"))
add("infl-p2-infonly", "influence", "out", fit = list(method = "REML", mods = "x1"), pargs = list(infonly = TRUE))

# ------------------------------------------------------------------------------------------- run
mkfit <- function(d, f) {
   dat <- as.data.frame(d)
   a <- list(yi = dat$yi, vi = dat$vi, method = f$method, data = dat)
   if (!is.null(f$mods))  a$mods  <- reformulate(f$mods)
   if (!is.null(f$scale)) a$scale <- reformulate(f$scale)
   if (!is.null(f$test))  a$test  <- f$test
   do.call(rma, a)
}

out <- list()
for (cs in cases) {
   d <- DS[[cs$ds]]
   if (is.null(cs$fit)) {
      a <- c(list(d$yi, vi = d$vi), if (cs$raw_ni) list(ni = d$ni), cs$args)
   } else {
      a <- c(list(mkfit(d, cs$fit)), cs$args)
   }
   if (!is.null(cs$seed)) set.seed(cs$seed)
   res <- suppressWarnings(do.call(cs$fn, a))
   txt <- paste(capture.output(do.call(print, c(list(res), cs$pargs))), collapse = "\n")
   cs$text <- txt
   cs$class <- class(res)
   out[[length(out) + 1]] <- cs
}

meta <- list(r_version = R.version.string, metafor = as.character(packageVersion("metafor")),
             lib = .libPaths()[1], note = "text = paste(capture.output(print(res, pargs)), collapse='\\n')")
writeLines(toJSON(list(meta = meta, datasets = DS, cases = out), auto_unbox = TRUE, digits = NA, null = "null",
                  pretty = TRUE), out_file)
cat("wrote", length(out), "cases to", out_file, "\n")
