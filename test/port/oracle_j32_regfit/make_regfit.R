# Live R 4.6.0 / metafor 5.3-4: the slab and control elements of rma.uni fits and of the auxiliary fit of regtest().
suppressMessages({library(metafor); library(jsonlite)})
yi <- c(-0.889, -1.585, -1.348, -1.442, -0.218, -0.789, -1.620, 0.012, -0.469, -1.371, -0.339, 0.446, -0.017)
vi <- c(0.326, 0.195, 0.415, 0.020, 0.051, 0.007, 0.223, 0.004, 0.056, 0.073, 0.012, 0.533, 0.071)
yiNA <- yi; yiNA[c(2, 5)] <- NA
sl <- letters[1:13]
one <- function(res) list(slab = res$slab, slab_is_int = is.integer(res$slab), slab_null = res$slab.null, ids = res$ids,
                           control_names = names(res$control), control = unclass(res$control))
sw <- function(expr) suppressWarnings(expr)
out <- list(
  yi = yi, vi = vi, slab = sl,
  plain = one(sw(rma(yi, vi))),
  named = one(sw(rma(yi, vi, slab = sl))),
  na = one(sw(rma(yiNA, vi))),
  sub = one(sw(rma(yi, vi, subset = c(1, 2, 4:13)))),
  ctl = one(sw(rma(yi, vi, control = list(maxiter = 100, stepadj = 0.5)))),
  ctl_dl = one(sw(rma(yi, vi, method = "DL", control = list(verbose = FALSE)))),
  reg_vec = one(sw(regtest(yi, vi = vi, ret.fit = TRUE)$fit)),
  reg_fit = one(sw(regtest(rma(yi, vi), ret.fit = TRUE)$fit)),
  reg_named = one(sw(regtest(rma(yi, vi, slab = sl), ret.fit = TRUE)$fit)),
  reg_na = one(sw(regtest(rma(yiNA, vi), ret.fit = TRUE)$fit)))
write(toJSON(out, auto_unbox = TRUE, digits = NA, null = "null", na = "null"), "oracle-regfit.json")
