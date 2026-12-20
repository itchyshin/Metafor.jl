# SPDX-License-Identifier: GPL-2.0-only
# Third oracle of test/port/runtests_sel_rorder.jl: a grid of selection-model fits, R 4.6.0 + metafor 5.3-4 on macOS arm64
# (see session.txt). Run in this directory after make_sel_rorder.R:  Rscript make_sel_rorder_grid.R
# Writes grid.tsv: data/method/type/alternative, then beta, tau2, delta, se, se.tau2, se.delta, ll (C99 hex; NA stays "NA";
# "ERR" when selmodel() stops), then the number of evaluations of .selmodel.ll.cont.
suppressMessages(library(metafor))
hx <- function(x) paste(ifelse(is.na(x), "NA", sprintf("%a", x)), collapse = ",")
types <- c("beta", "halfnorm", "negexp", "logistic", "power", "negexppow", "halfnorm1", "negexp1", "logistic1", "power1", "halfnorm2", "negexp2", "logistic2", "power2")
orig <- metafor:::.selmodel.ll.cont; N <- 0
assignInNamespace(".selmodel.ll.cont", function(par, ..., dofit = FALSE) { if (!dofit) N <<- N + 1; orig(par, ..., dofit = dofit) }, "metafor")
out <- character(0)
for (set in c("hack", "bcg")) { d <- read.table(sprintf("data-%s.tsv", set)); yi <- as.numeric(d$V1); vi <- as.numeric(d$V2)
  for (meth in c("ML", "FE")) { m <- rma(yi, vi, method = meth)
    for (ty in types) for (alt in c("greater", "less", "two.sided")) {
      N <- 0
      f <- tryCatch(suppressWarnings(selmodel(m, type = ty, alternative = alt)), error = function(e) NULL)
      id <- paste(set, meth, ty, alt, sep = "/")
      out <- c(out, if (is.null(f)) paste(id, "ERR", N, sep = "\t") else paste(id, hx(c(f$beta, f$tau2, f$delta, f$se, f$se.tau2, f$se.delta, f$ll)), N, sep = "\t"))
    } } }
writeLines(out, "grid.tsv")
