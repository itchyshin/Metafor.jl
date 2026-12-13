# SPDX-License-Identifier: GPL-2.0-only
# Oracle for runtests_j31_updfam.jl (lane jl-update-family-13dec, 13 Dec 2026): R 4.6.0, metafor 5.3-4.
# (1) x$call of a selection model fit: function name and argument names (fit_call record).
# (2) print(anova(uM, btt = list(2, 3)), digits = 2) (print.list.anova.rma, argsweep row print.list.anova.rma::digits).
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
es <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
yi <- as.numeric(es$yi); vi <- as.numeric(es$vi)
ablat <- dat.bcg$ablat; yrc <- dat.bcg$year - 1966
dat <- data.frame(yi = yi, vi = vi, ablat = ablat, yrc = yrc)
uML <- rma.uni(yi, vi, method = "ML")
sel <- selmodel(uML, type = "beta")
cl <- sel$call
uM <- rma.uni(yi, vi, mods = ~ ablat + yrc, method = "DL", data = dat)
a <- anova(uM, btt = list(2, 3))
out <- list(yi = yi, vi = vi, ablat = ablat, yrc = yrc,
            sel_fn = as.character(cl[[1]]), sel_args = sort(names(as.list(cl))[-1]), sel_beta = as.numeric(sel$beta),
            lanova_d2 = capture.output(print(a, digits = 2)),
            lanova_d0 = capture.output(print(a)))
writeLines(toJSON(out, digits = I(17), auto_unbox = FALSE), "oracle-j31-updfam.json")
