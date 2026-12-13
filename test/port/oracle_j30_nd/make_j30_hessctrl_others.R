# Oracle for part 6 of test/port/runtests_j30_numderiv.jl: control$hessianCtrl as numDeriv's method.args in rma.uni
# (location-scale), rma.mv (cvvc) and selmodel. dat.bcg, log risk ratios.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j30_hessctrl_others.R   (from this folder)
suppressMessages(library(metafor))
s17 <- function(v) sprintf("%.17g", v)
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
HC <- list(default = NULL, r4_d = list(r = 4, d = 0.01), r4_eps_zt = list(r = 4, eps = 0.05, zero.tol = 10))
out <- list(yi = s17(c(dat$yi)), vi = s17(c(dat$vi)), ablat = s17(dat$ablat), trial = dat$trial, cases = list())
for (h in names(HC)) {
  ctl <- if (is.null(HC[[h]])) list() else list(hessianCtrl = HC[[h]])
  ls1 <- rma(yi, vi, scale = ~ ablat, data = dat, control = ctl)
  ls2 <- try(rma(yi, vi, scale = ~ ablat, link = "identity", data = dat, control = ctl), silent = TRUE)
  mv <- rma.mv(yi, vi, random = ~ 1 | trial, data = dat, cvvc = TRUE, control = ctl)
  sel <- selmodel(rma(yi, vi, data = dat, method = "ML"), type = "beta", control = ctl)
  out$cases[[h]] <- list(hessianCtrl = if (is.null(HC[[h]])) NULL else lapply(HC[[h]], s17),
    ls_log_se_alpha = s17(ls1$se.alpha),
    ls_identity_se_alpha = if (inherits(ls2, "try-error")) as.character(ls2) else s17(ls2$se.alpha),
    mv_vvc = s17(c(mv$vvc)),
    sel_se = s17(c(sel$se)), sel_se_delta = s17(c(sel$se.delta)), sel_se_tau2 = s17(sel$se.tau2))
  cat(h, "ls", sprintf("%.10g", ls1$se.alpha), "| ls.id", if (inherits(ls2, "try-error")) "ERR" else sprintf("%.10g", ls2$se.alpha),
      "| mv", sprintf("%.10g", mv$vvc), "| sel", sprintf("%.10g", c(sel$se, sel$se.delta, sel$se.tau2)), "\n")
}
out$versions <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")), numDeriv = as.character(packageVersion("numDeriv")))
jsonlite::write_json(out, "oracle-j30-hessctrl-others.json", auto_unbox = TRUE, digits = NA, null = "null")
