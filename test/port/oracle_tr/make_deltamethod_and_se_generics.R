# SPDX-License-Identifier: GPL-2.0-only
# R oracle for the translation group "deltamethod and se generics": deltamethod(), coef.deltamethod(),
# vcov.deltamethod(), print.deltamethod(), se(), se.default(), se.rma() of metafor 5.3-4 (Viechtbauer).
# Simulated data only.  Writes deltamethod_and_se_generics.json next to this script.
#
# IMPORTANT: deltamethod() needs the 'calculus' package for its derivatives, and 'calculus' is not installed
# here (installs are not allowed for this job).  The oracle therefore runs metafor's own deltamethod() body
# with every 'calculus::<fn>' call redirected to a shim that returns the EXACT derivatives, obtained by
# symbolic differentiation with base R's D() of an expression list attached to each test function
# (attribute "sym").  Everything else (argument checks, vcov handling, the order-1/2/3 variance formulas,
# test statistics, CIs, printing) is metafor's unmodified code.  The goldens are therefore the exact
# delta-method values; calculus itself (and the ports) use finite differences, so they agree to the
# accuracy of the finite-difference stencil, not to the last bit.
#
# Run: Rscript make_deltamethod_and_se_generics.R   (from this directory)

.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages(library(metafor))
library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80, show.signif.stars = TRUE)

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))

# ---------------------------------------------------------------- calculus shim (exact symbolic derivatives)
.sym_eval <- function(e, f, var) {
   sym <- attr(f, "sym")
   env <- as.list(setNames(as.numeric(unname(var)), sym$vars))
   as.numeric(eval(e, env))
}
.shim_derivative <- function(f, var, order = 1, accuracy = 4, drop = TRUE, ...) {
   sym <- attr(f, "sym")
   if (is.null(sym)) stop("shim: test function has no 'sym' attribute")
   q <- length(sym$exprs); p <- length(sym$vars)
   if (length(order) == 1L && order == 1) {
      out <- matrix(NA_real_, q, p)
      for (i in seq_len(q)) for (j in seq_len(p)) out[i, j] <- .sym_eval(D(sym$exprs[[i]], sym$vars[j]), f, var)
      return(out)
   }
   out <- numeric(q)
   for (i in seq_len(q)) {
      e <- sym$exprs[[i]]
      for (j in seq_len(p)) for (r in seq_len(order[j])) e <- D(e, sym$vars[j])
      out[i] <- .sym_eval(e, f, var)
   }
   out
}
.shim_hessian <- function(f, var, accuracy = 4, drop = TRUE, ...) {
   sym <- attr(f, "sym")
   q <- length(sym$exprs); p <- length(sym$vars)
   out <- array(NA_real_, dim = c(q, p, p))
   for (i in seq_len(q)) for (j in seq_len(p)) for (k in seq_len(p))
      out[i, j, k] <- .sym_eval(D(D(sym$exprs[[i]], sym$vars[j]), sym$vars[k]), f, var)
   out
}
.redirect <- function(e) {
   if (is.call(e)) {
      if (identical(e[[1]], as.name("::")) && identical(e[[2]], as.name("calculus")))
         return(as.name(paste0(".shim_", as.character(e[[3]]))))
      if (identical(e[[1]], as.name("requireNamespace")) && identical(e[[2]], "calculus"))
         return(TRUE)
      for (i in seq_along(e)) if (!is.null(e[[i]])) e[[i]] <- .redirect(e[[i]])
   }
   e
}
shimenv <- new.env(parent = asNamespace("metafor"))
shimenv$.shim_derivative <- .shim_derivative
shimenv$.shim_hessian <- .shim_hessian
deltamethod <- metafor:::deltamethod
body(deltamethod) <- .redirect(body(deltamethod))
environment(deltamethod) <- shimenv
stopifnot(!any(grepl("calculus::", deparse(body(deltamethod)), fixed = TRUE)))
# JLFIX12: when 'calculus' is installed, R's own deltamethod() (with calculus' finite differences) is used instead of
# the shim, so the goldens are R's real output
real_calculus <- requireNamespace("calculus", quietly = TRUE)
if (real_calculus) deltamethod <- metafor::deltamethod

sym <- function(f, vars, exprs) { attr(f, "sym") <- list(vars = vars, exprs = exprs); f }

# ---------------------------------------------------------------- simulated data
set.seed(20261128)
k <- 14
mod1 <- round(rnorm(k), 3)
mod2 <- round(runif(k, -1, 1), 3)
vi <- round(runif(k, 0.02, 0.2), 4)
yi <- round(0.3 + 0.4 * mod1 - 0.25 * mod2 + rnorm(k, 0, sqrt(vi + 0.05)), 4)
study <- rep(1:7, each = 2)
dat <- data.frame(yi = yi, vi = vi, mod1 = mod1, mod2 = mod2, study = study)
ai <- c(12, 5, 20, 8, 15, 3, 9, 11); n1 <- c(60, 40, 90, 50, 70, 30, 45, 55)
ci <- c(18, 9, 24, 10, 22, 7, 14, 13); n2 <- c(58, 42, 88, 52, 71, 29, 47, 53)
tab <- data.frame(ai = ai, bi = n1 - ai, ci = ci, di = n2 - ci)

fits <- list(
   uni_mods = rma(yi, vi, mods = ~ mod1 + mod2, data = dat, method = "REML"),
   uni_int  = rma(yi, vi, data = dat, method = "REML", digits = 3),
   uni_fe   = rma(yi, vi, mods = ~ mod1, data = dat, method = "FE", level = 90),
   ls       = rma(yi, vi, mods = ~ mod1, scale = ~ mod2, data = dat, method = "REML"),
   mh       = rma.mh(ai = ai, bi = bi, ci = ci, di = di, data = tab),
   peto     = rma.peto(ai = ai, bi = bi, ci = ci, di = di, data = tab),
   mv       = rma.mv(yi, vi, mods = ~ mod1, random = ~ 1 | study, data = dat, method = "REML")
)

# ---------------------------------------------------------------- deltamethod cases
V2 <- matrix(c(0.04, 0.012, 0.012, 0.09), 2, 2)
V3 <- matrix(c(0.05, 0.01, -0.004, 0.01, 0.03, 0.006, -0.004, 0.006, 0.08), 3, 3)

F <- list(
   lin2   = sym(function(b0, b1) b0 + 1.5 * b1, c("b0", "b1"), list(quote(b0 + 1.5 * b1))),
   ratio2 = sym(function(a, b) c(a / b, a * b), c("a", "b"), list(quote(a / b), quote(a * b))),
   poly2  = sym(function(a, b) c(a^2 * b, a + b^3), c("a", "b"), list(quote(a^2 * b), quote(a + b^3))),
   vec3   = sym(function(x) c(ea = exp(x[1]), sq = exp(x[2]) + x[3]^2, pr = x[1] * x[2] * x[3]),
                c("x1", "x2", "x3"), list(quote(exp(x1)), quote(exp(x2) + x3^2), quote(x1 * x2 * x3))),
   exp1   = sym(function(x) exp(x), "x1", list(quote(exp(x1)))),
   mods3  = sym(function(b0, b1, b2) b1 / b2, c("b0", "b1", "b2"), list(quote(b1 / b2))),
   mods3v = sym(function(x) c(x[1] + x[2], x[2] - x[3]), c("x1", "x2", "x3"), list(quote(x1 + x2), quote(x2 - x3))),
   beta2  = sym(function(x) c(sum = x[1] + x[2], ex = exp(x[1] + 0.5 * x[2])), c("x1", "x2"),
                list(quote(x1 + x2), quote(exp(x1 + 0.5 * x2)))),
   mv2    = sym(function(int, slope) c(int + slope, int / slope), c("int", "slope"),
                list(quote(int + slope), quote(int / slope)))
)

cases <- list(
   list(id = "v_lin2_o1",      x = c(0.5, -0.3), vcov = V2, fun = "lin2",   order = 1),
   list(id = "v_ratio2_o1",    x = c(0.8, 1.6),  vcov = V2, fun = "ratio2", order = 1, H0 = c(0, 1)),
   list(id = "v_ratio2_o2",    x = c(0.8, 1.6),  vcov = V2, fun = "ratio2", order = 2, H0 = c(0, 1)),
   list(id = "v_ratio2_o3",    x = c(0.8, 1.6),  vcov = V2, fun = "ratio2", order = 3, H0 = c(0, 1)),
   list(id = "v_poly2_o3",     x = c(0.7, -0.4), vcov = V2, fun = "poly2",  order = 3, level = 90),
   list(id = "v_vec3_o1",      x = c(0.2, -0.1, 0.4), vcov = V3, fun = "vec3", order = 1),
   list(id = "v_vec3_o2",      x = c(0.2, -0.1, 0.4), vcov = V3, fun = "vec3", order = 2, digits = 3),
   list(id = "v_vec3_o3",      x = c(0.2, -0.1, 0.4), vcov = V3, fun = "vec3", order = 3, level = 0.99),
   list(id = "v_diagvec",      x = c(0.8, 1.6),  vcov = c(0.04, 0.09), fun = "ratio2", order = 1),
   list(id = "v_rowvcov",      x = c(0.8, 1.6),  vcov = matrix(c(0.04, 0.09), 1, 2), fun = "ratio2", order = 2),
   list(id = "v_scalar",       x = 0.35, vcov = matrix(0.02, 1, 1), fun = "exp1", order = 1, level = 90, digits = 2),
   list(id = "v_scalar_o3",    x = 0.35, vcov = 0.02, fun = "exp1", order = 3, H0 = 1),
   list(id = "v_named_coef",   x = c(a = 0.8, b = 1.6), vcov = matrix(c(0.04, 0.012, 0.012, 0.09), 2, 2,
        dimnames = list(c("a", "b"), c("a", "b"))), fun = "ratio2", order = 1),
   list(id = "m_uni_mods_o1",  model = "uni_mods", fun = "mods3",  order = 1),
   list(id = "m_uni_mods_o2",  model = "uni_mods", fun = "mods3",  order = 2),
   list(id = "m_uni_mods_vec", model = "uni_mods", fun = "mods3v", order = 3, H0 = c(0.1, -0.2)),
   list(id = "m_uni_int",      model = "uni_int",  fun = "exp1",   order = 1),
   list(id = "m_uni_int_dig",  model = "uni_int",  fun = "exp1",   order = 2, digits = c(est = 2, ci = 5), level = 99),
   list(id = "m_uni_fe",       model = "uni_fe",   fun = "beta2",  order = 1),
   list(id = "m_ls",           model = "ls",       fun = "beta2",  order = 2),
   list(id = "m_ls_vcovwarn",  model = "ls",       fun = "beta2",  order = 1, vcov = V2),
   list(id = "m_mh",           model = "mh",       fun = "exp1",   order = 1),
   list(id = "m_peto",         model = "peto",     fun = "exp1",   order = 2),
   list(id = "m_mv",           model = "mv",       fun = "mv2",    order = 1)
)

run_case <- function(cs) {
   a <- list(fun = F[[cs$fun]], order = cs$order)
   if (!is.null(cs$model)) a$x <- fits[[cs$model]] else a$x <- cs$x
   if (!is.null(cs$vcov)) a$vcov <- cs$vcov
   for (nm in c("level", "H0", "digits")) if (!is.null(cs[[nm]])) a[[nm]] <- cs[[nm]]
   warn <- character(0)
   res <- withCallingHandlers(do.call(deltamethod, a),
                              warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
   txt <- paste(capture.output(print(res)), collapse = "\n")
   txt_nostars <- paste(capture.output(print(res, signif.stars = FALSE)), collapse = "\n")
   txt_dig <- paste(capture.output(print(res, digits = 2)), collapse = "\n")
   cf <- coef(res)
   list(id = cs$id,
        coef = unname(cf), coef_names = if (is.null(names(cf))) NULL else names(cf),
        rownames = rownames(res$tab),
        se = res$tab$se, zval = res$tab$zval, pval = res$tab$pval, ci_lb = res$tab$ci.lb, ci_ub = res$tab$ci.ub,
        vcov = unname(vcov(res)), vcov_dimnames = rownames(vcov(res)),
        level = res$level, digits = as.list(res$digits), test = res$test,
        se_default = unname(se(res)), se_default_names = names(se(res)),
        warnings = warn, print = txt, print_nostars = txt_nostars, print_digits2 = txt_dig)
}

# inputs written to JSON for the ports (function ids are mapped to native functions in the tests)
cases_in <- lapply(cases, function(cs) {
   out <- cs
   if (!is.null(cs$vcov)) out$vcov <- list(value = unname(as.vector(cs$vcov)),
                                           dim = if (is.matrix(cs$vcov)) dim(cs$vcov) else NULL)
   if (!is.null(cs$x) && !is.null(names(cs$x))) out$x_names <- names(cs$x)
   if (!is.null(cs$x)) out$x <- unname(cs$x)
   if (!is.null(cs$digits)) out$digits <- as.list(cs$digits)
   out
})

dm <- lapply(cases, run_case)
names(dm) <- vapply(cases, `[[`, "", "id")

# ---------------------------------------------------------------- error cases
errmsg <- function(expr) tryCatch({ force(expr); NA_character_ }, error = function(e) conditionMessage(e))
nonvec <- sym(function(a, b) list(a, b), c("a", "b"), list(quote(a), quote(b)))
errors <- list(
   fun_not_function = errmsg(deltamethod(c(0.8, 1.6), V2, fun = "a")),
   order_4          = errmsg(deltamethod(c(0.8, 1.6), V2, fun = F$ratio2, order = 4)),
   vector_no_vcov   = errmsg(deltamethod(c(0.8, 1.6), fun = F$ratio2)),
   vcov_list        = errmsg(deltamethod(c(0.8, 1.6), list(V2), fun = F$ratio2)),
   vcov_nonsquare   = errmsg(deltamethod(c(0.8, 1.6), matrix(1:6 / 10, 2, 3), fun = F$ratio2)),
   vcov_asymmetric  = errmsg(deltamethod(c(0.8, 1.6), matrix(c(0.04, 0.012, 0.02, 0.09), 2, 2), fun = F$ratio2)),
   coef_vcov_len    = errmsg(deltamethod(c(0.8, 1.6, 2), V2, fun = F$ratio2)),
   nargs_mismatch   = errmsg(deltamethod(c(0.2, -0.1, 0.4), V3, fun = F$ratio2)),
   not_atomic       = errmsg(deltamethod(c(0.8, 1.6), V2, fun = nonvec)),
   H0_length        = errmsg(deltamethod(c(0.8, 1.6), V2, fun = F$ratio2, H0 = c(0, 1, 2))),
   level_range      = errmsg(deltamethod(c(0.8, 1.6), V2, fun = F$ratio2, level = 150)),
   coef_wrong_class = errmsg(metafor:::coef.deltamethod(list(a = 1))),
   vcov_wrong_class = errmsg(metafor:::vcov.deltamethod(list(a = 1))),
   se_rma_wrong     = errmsg(metafor:::se.rma(list(a = 1))),
   se_default_fail  = errmsg(se(list(a = 1)))
)
# isSymmetric tolerance edge: asymmetry below 100*eps (relative) is accepted
Vnear <- V2; Vnear[1, 2] <- Vnear[1, 2] * (1 + 1e-15)
near <- deltamethod(c(0.8, 1.6), Vnear, fun = F$ratio2)
near_out <- list(vcov_in = as.vector(Vnear), se = near$tab$se)

# ---------------------------------------------------------------- se() cases
se_out <- list()
for (nm in names(fits)) {
   s <- se(fits[[nm]])
   se_out[[nm]] <- if (is.list(s)) lapply(s, function(v) list(value = unname(v), names = names(v))) else
      list(value = unname(s), names = names(s))
}
se_out$ls_beta  <- list(value = unname(se(fits$ls, type = "beta")),  names = names(se(fits$ls, type = "beta")))
se_out$ls_alpha <- list(value = unname(se(fits$ls, type = "alpha")), names = names(se(fits$ls, type = "alpha")))
se_out$uni_type_alpha <- list(value = unname(se(fits$uni_mods, type = "alpha")), names = names(se(fits$uni_mods, type = "alpha")))

# selection model (beta and delta standard errors)
sel <- selmodel(rma(yi, vi, data = dat, method = "ML"), type = "stepfun", steps = c(0.05, 1))
sel2 <- selmodel(rma(yi, vi, data = dat, method = "ML"), type = "stepfun", steps = c(0.025, 0.1, 1))
for (nm in c("sel", "sel2")) {
   s <- se(get(nm))
   se_out[[nm]] <- lapply(s, function(v) list(value = unname(v), names = names(v)))
   se_out[[paste0(nm, "_delta")]] <- list(value = unname(se(get(nm), type = "delta")), names = names(se(get(nm), type = "delta")))
}

fit_info <- lapply(fits, function(f) list(beta = unname(as.vector(f$beta)), names = rownames(f$beta),
                                          vb = unname(as.vector(f$vb)), level = f$level, digits = as.list(f$digits)))

out <- list(
   meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string,
               note = if (real_calculus) paste("deltamethod derivatives from R's calculus", as.character(packageVersion("calculus")),
                                               "(JLFIX12 regeneration)") else
                      paste("deltamethod derivatives from an exact symbolic shim (calculus not installed);",
                            "see header of make_deltamethod_and_se_generics.R"),
               generator = "make_deltamethod_and_se_generics.R"),
   inputs = list(dat = dat, tab = tab, V2 = unname(as.vector(V2)), V3 = unname(as.vector(V3)), cases = cases_in,
                 sel = list(list(steps = c(0.05, 1)), list(steps = c(0.025, 0.1, 1)))),
   outputs = list(deltamethod = dm, errors = errors, near_symmetric = near_out, se = se_out, fits = fit_info)
)
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, null = "null", na = "null", pretty = FALSE),
           file.path(here, "deltamethod_and_se_generics.json"))
cat("wrote", file.path(here, "deltamethod_and_se_generics.json"), "\n")
