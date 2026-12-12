# J27 oracle (12 Dec 2026): update() on rma.ls and selmodel fits. R 5.3-4, run with R_LIBS_SITE= R_LIBS=<Rlib-5.3-4>.
suppressMessages(library(metafor))
D <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
Fls <- rma(yi, vi, mods = ~ ablat, scale = ~ year, data = D)
u <- update(Fls, ~ . + year)
o <- list(ls = list(ll = as.numeric(logLik(u)), formula = paste(deparse(formula(u)), collapse = ""),
                    k = u$k, p = u$p, call = paste(deparse(u$call), collapse = "")))
hk <- data.frame(yi = as.numeric(dat.hackshaw1998$yi), vi = as.numeric(dat.hackshaw1998$vi))
r <- rma(yi, vi, data = hk); s <- selmodel(r, type = "halfnorm"); v <- update(s, type = "negexp")
o$sel <- list(class = as.list(class(v)), beta = as.numeric(v$beta), tau2 = v$tau2, delta = v$delta, ll = as.numeric(logLik(v)),
              call_halfnorm = paste(deparse(s$call), collapse = ""), formula_is_null = is.null(formula(s)))
out <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "update_selmodel_oracle.jl")
f <- function(x) format(x, digits = 17)
writeLines(c("# written by make_update_selmodel.R (R 5.3-4); do not edit",
  sprintf("const O_LS = (ll = %s, formula = \"%s\", k = %d, p = %d)", f(o$ls$ll), o$ls$formula, o$ls$k, o$ls$p),
  sprintf("const O_SEL = (beta = %s, tau2 = %s, delta = %s, ll = %s)", f(o$sel$beta), f(o$sel$tau2), f(o$sel$delta), f(o$sel$ll))), out)
