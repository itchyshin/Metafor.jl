# SPDX-License-Identifier: GPL-2.0-only
# Second oracle of test/port/runtests_sel_rorder.jl: confint() and profile() of selection models, R 4.6.0 + metafor 5.3-4 on
# macOS arm64 (see session.txt). Run in this directory after make_sel_rorder.R:  Rscript make_sel_rorder_ci.R
# Writes (doubles as C99 hex; NA stays "NA"):
#   ci.tsv        case, component, estimate, ci.lb, ci.ub (and the tau row for tau^2), lb.sign, ub.sign
#   profile.tsv   case, component, the grid of profile(): parameter value and log-likelihood
#   qchisq.tsv    qchisq(0.95, 1), the constant of the likelihood-ratio bound
suppressMessages(library(metafor))
rd <- function(set) { d <- read.table(sprintf("data-%s.tsv", set)); list(yi = as.numeric(d$V1), vi = as.numeric(d$V2)) }
hx <- function(x) paste(ifelse(is.na(x), "NA", sprintf("%a", x)), collapse = ",")
# the BCG data written with 15 significant digits (as a JSON file stores them): R's own upper bound of delta.1 of the beta model
# is 3.7695 on these numbers and 3.7182 on the unrounded ones
b <- rd("bcg"); writeLines(paste(sprintf("%a", as.numeric(sprintf("%.15g", b$yi))), sprintf("%a", as.numeric(sprintf("%.15g", b$vi))), sprintf("%a", 0), sep = "\t"), "data-bcg15.tsv")
CASES <- list(
  bcg_beta_less  = list(set = "bcg",  method = "ML",   args = list(type = "beta", alternative = "less")),
  bcg_logistic   = list(set = "bcg",  method = "REML", args = list(type = "logistic")),
  ex14_halfnorm  = list(set = "ex14", method = "REML", args = list(type = "halfnorm")),
  hack_halfnorm  = list(set = "hack", method = "REML", args = list(type = "halfnorm")),
  hack_negexp    = list(set = "hack", method = "REML", args = list(type = "negexp")),
  bcg_beta       = list(set = "bcg",  method = "ML",   args = list(type = "beta")),
  bcg15_beta     = list(set = "bcg15", method = "ML",  args = list(type = "beta"))
)
ci <- character(0); pr <- character(0)
for (n in names(CASES)) {
  s <- CASES[[n]]; d <- rd(s$set)
  f <- suppressWarnings(do.call(selmodel, c(list(rma(d$yi, d$vi, method = s$method)), s$args)))
  comps <- c(list(list(name = "tau2", a = list(tau2 = 1))), lapply(seq_along(f$delta), function(j) list(name = paste0("delta", j), a = list(delta = j))))
  for (cc in comps) {
    r <- suppressWarnings(do.call(confint, c(list(f), cc$a)))
    ci <- c(ci, sprintf("%s\t%s\t%s\t%s\t%s", n, cc$name, hx(c(t(r$random))), if (nzchar(r$lb.sign)) r$lb.sign else "-", if (nzchar(r$ub.sign)) r$ub.sign else "-"))
    p <- suppressWarnings(do.call(profile, c(list(f), cc$a, list(steps = 5, plot = FALSE, progbar = FALSE))))
    pr <- c(pr, sprintf("%s\t%s\t%s\t%s", n, cc$name, hx(p[[1]]), hx(p$ll)))
  }
}
writeLines(ci, "ci.tsv"); writeLines(pr, "profile.tsv"); writeLines(sprintf("%a", qchisq(0.95, 1)), "qchisq.tsv")
