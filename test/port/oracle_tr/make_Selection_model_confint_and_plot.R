# R oracle: confint.rma.uni.selmodel() and plot.rma.uni.selmodel() (metafor 5.3-4; R code (C) W. Viechtbauer,
# GPL-2.0-or-later).  Simulated data only (no bundled dataset rows).
# Run: Rscript make_Selection_model_confint_and_plot.R   (writes Selection_model_confint_and_plot.json beside it)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages({library(metafor); library(jsonlite)})
rver <- as.character(packageVersion("metafor"))
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))

# ---- simulated data with one-sided publication selection ----
set.seed(7301)
k <- 40
vi <- round(runif(k, 0.01, 0.2), 4)
yi <- round(rnorm(k, 0.2, sqrt(vi + 0.05)), 4)
pv <- pnorm(yi / sqrt(vi), lower.tail = FALSE)
keep <- pv < 0.025 | runif(k) < 0.5
yi <- yi[keep]; vi <- vi[keep]
dat <- data.frame(yi = yi, vi = vi)

res_ml <- rma(yi, vi, data = dat, method = "ML")
res_ee <- rma(yi, vi, data = dat, method = "EE")
fits <- list(
  beta     = selmodel(res_ml, type = "beta"),
  stepfun  = selmodel(res_ml, type = "stepfun", steps = c(0.025, 1)),
  halfnorm = selmodel(res_ml, type = "halfnorm"),
  negexp_ee = selmodel(res_ee, type = "negexp"),
  power_sei = selmodel(res_ml, type = "power", prec = "sei"),
  trunc    = selmodel(res_ml, type = "trunc")
)
fitsum <- lapply(fits, function(f) list(beta = c(f$beta), tau2 = f$tau2, delta = f$delta, ll = c(logLik(f)),
                                         se = c(f$se), vd = c(f$vd), ci_lb_delta = f$ci.lb.delta,
                                         ci_ub_delta = f$ci.ub.delta, precis = as.list(f$precis),
                                         pvals = f$pvals, delta_fix = f$delta.fix))

# ---- helpers ----
capture <- function(expr) {
  warns <- character(0)
  val <- withCallingHandlers(tryCatch(expr, error = function(e) structure(list(msg = conditionMessage(e)), class = "oerr")),
                             warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(val = val, warnings = warns)
}
mat2list <- function(m) if (is.null(m)) NULL else list(rows = rownames(m), cols = colnames(m), values = unname(c(t(m))))
ci2list <- function(ci) {
  one <- function(r) list(fixed = mat2list(r$fixed), random = mat2list(r$random), lb_sign = r$lb.sign,
                          ub_sign = r$ub.sign, ci_null = r$ci.null)
  if (inherits(ci, "list.confint.rma")) list(kind = "list", parts = lapply(ci[names(ci) != "digits"], one))
  else c(list(kind = "single"), one(ci))
}
run_ci <- function(expr) {
  t0 <- proc.time()[3]
  r <- capture(expr)
  out <- if (inherits(r$val, "oerr")) list(error = r$val$msg) else ci2list(r$val)
  out$warnings <- r$warnings
  out$seconds <- unname(proc.time()[3] - t0)
  out
}

# ---- confint cases (profile-likelihood CIs; R itself uses uniroot, tol = eps^0.25) ----
ci_cases <- list(
  halfnorm_all     = list(fit = "halfnorm", args = list()),
  stepfun_all      = list(fit = "stepfun", args = list()),
  stepfun_delta2_l90 = list(fit = "stepfun", args = list(delta = 2, level = 90)),
  halfnorm_tau2_fixed = list(fit = "halfnorm", args = list(tau2 = TRUE, fixed = TRUE)),
  halfnorm_fixed_exp = list(fit = "halfnorm", args = list(fixed = TRUE, transf = "exp")),
  beta_delta2      = list(fit = "beta", args = list(delta = 2)),
  negexp_ee_all    = list(fit = "negexp_ee", args = list()),
  halfnorm_tau2_xlim = list(fit = "halfnorm", args = list(tau2 = 1, xlim = c(0.01, 0.1))),
  stepfun_tau2_extint = list(fit = "stepfun", args = list(tau2 = 1, extint = TRUE)),
  halfnorm_delta_ctrl = list(fit = "halfnorm", args = list(delta = 1, control = list(vc.max = 2, eptries = 3))),
  # error / edge cases
  err_delta_fixed  = list(fit = "stepfun", args = list(delta = 1)),
  err_tau2_ee      = list(fit = "negexp_ee", args = list(tau2 = TRUE)),
  err_no_delta     = list(fit = "halfnorm", args = list(delta = 2)),
  err_delta_logical = list(fit = "halfnorm", args = list(delta = TRUE)),
  err_both         = list(fit = "halfnorm", args = list(tau2 = 1, delta = 1)),
  err_tau2_2       = list(fit = "halfnorm", args = list(tau2 = 2)),
  err_xlim_len     = list(fit = "halfnorm", args = list(tau2 = 1, xlim = 1)),
  err_vcmin        = list(fit = "halfnorm", args = list(tau2 = 1, xlim = c(0.1, 0.2)))
)
ci_out <- lapply(ci_cases, function(cc) {
  a <- cc$args
  if (identical(a$transf, "exp")) a$transf <- exp
  c(list(fit = cc$fit, args = cc$args), run_ci(do.call(confint, c(list(fits[[cc$fit]]), a))))
})

# ---- plot cases: record the graphics primitives metafor calls ----
rec <- list()
for (f in c("plot", "lines", "polygon", "rug"))
  suppressMessages(trace(f, tracer = bquote({rec[[length(rec) + 1]] <<- c(list(fn = .(f)), as.list(environment()), list(...))}),
                         print = FALSE, where = asNamespace("metafor")))
enc_rec <- function(r) lapply(r, function(e) e[!vapply(e, is.null, TRUE)])
pl_cases <- list(
  halfnorm      = list(fit = "halfnorm", args = list(n = 50)),
  stepfun       = list(fit = "stepfun", args = list(n = 30)),
  stepfun_wald  = list(fit = "stepfun", args = list(n = 30, ci = "wald")),
  halfnorm_wald_scale = list(fit = "halfnorm", args = list(n = 40, ci = "wald", scale = TRUE)),
  beta_xlim_scale = list(fit = "beta", args = list(n = 40, xlim = c(0.99, 0.01), scale = TRUE)),
  beta_prec_min = list(fit = "beta", args = list(n = 25, prec = "min")),
  power_sei_mean = list(fit = "power_sei", args = list(n = 30, prec = "mean")),
  power_sei_median_numprec = list(fit = "power_sei", args = list(n = 30, prec = 2)),
  halfnorm_num_prec_nospec = list(fit = "halfnorm", args = list(n = 20, prec = 3)),
  stepfun_boot  = list(fit = "stepfun", args = list(n = 15, ci = TRUE, reps = 200, seed = 1234)),
  halfnorm_boot = list(fit = "halfnorm", args = list(n = 12, ci = "boot", reps = 150, seed = 99)),
  stepfun_add_shade = list(fit = "stepfun", args = list(n = 10, ci = "wald", add = TRUE, shade = "red", lty = c("dashed", "dotdash"), lwd = c(3, 2))),
  halfnorm_ylim_norug = list(fit = "halfnorm", args = list(n = 10, ylim = c(1, 0.2), rug = FALSE, shade = FALSE, ci = "wald")),
  err_trunc     = list(fit = "trunc", args = list()),
  err_ci_type   = list(fit = "halfnorm", args = list(ci = "foo")),
  err_xlim_range = list(fit = "halfnorm", args = list(xlim = c(-0.1, 0.5))),
  err_xlim_len  = list(fit = "halfnorm", args = list(xlim = 0.5)),
  err_prec      = list(fit = "halfnorm", args = list(prec = "foo")),
  err_ylim_len  = list(fit = "halfnorm", args = list(ylim = 1)),
  err_wald_two_delta = list(fit = "beta", args = list(ci = "wald"))
)
pdf(NULL)
pl_out <- lapply(pl_cases, function(cc) {
  rec <<- list()
  plot.new()
  r <- capture(do.call(plot, c(list(fits[[cc$fit]]), cc$args)))
  out <- list(fit = cc$fit, args = cc$args, warnings = r$warnings)
  if (inherits(r$val, "oerr")) return(c(out, list(error = r$val$msg)))
  out$sav <- as.list(r$val)
  out$trace <- enc_rec(rec)
  if (!is.null(cc$args$seed)) {   # the bootstrap draws R used (RNG-specific; ports test the CI code given these draws)
    f <- fits[[cc$fit]]
    set.seed(cc$args$seed)
    vd <- f$vd; na <- is.na(diag(vd)); vd[na, ] <- 0; vd[, na] <- 0
    dsim <- metafor:::.mvrnorm(cc$args$reps, mu = f$delta, Sigma = vd)
    for (j in seq_len(ncol(dsim))) dsim[, j] <- pmin(pmax(dsim[, j], f$delta.min[j]), f$delta.max[j])
    out$dsim <- list(nrow = nrow(dsim), ncol = ncol(dsim), values = c(dsim))   # column-major
  }
  out
})
invisible(dev.off())

out <- list(meta = list(function_names = c("confint.rma.uni.selmodel", "plot.rma.uni.selmodel"),
                        metafor_version = rver, R_version = R.version.string,
                        tolerance = "1e-8 relative for closed-form values (plot, Wald/fixed CIs); profile CI bounds come from uniroot (tol = eps^0.25 ~ 1.2e-4) over refitted selection models (BFGS), compare at 1e-4 absolute",
                        note = "lb.sign/ub.sign are '<'/'>' when the bound is the search-interval end; dsim is column-major"),
            data = as.list(dat), fits = fitsum, confint = ci_out, plot = pl_out)
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, na = "string", null = "null"),
           file.path(here, "Selection_model_confint_and_plot.json"))
cat("done\n")
