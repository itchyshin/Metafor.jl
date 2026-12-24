# Live-R oracle for runtests_j32_mv_fe_ranef.jl (14 Dec 2026): ranef() of an FE rma.mv fit is NULL in R 5.3-4 (ranef.rma.mv: `out <- NULL`, filled only
# inside the loop over the random-effects terms). Run: R_LIBS_SITE= R_LIBS=<Rlib-5.3-4> Rscript make_j32_mv_fe_ranef.R oracle-j32.json
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
b <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
d <- data.frame(yi = as.numeric(b$yi), vi = as.numeric(b$vi), ablat = as.numeric(b$ablat), trial = b$trial)
d$yi[3] <- NA
isn <- function(expr) { r <- try(expr, silent = TRUE); if (inherits(r, "try-error")) list(error = conditionMessage(attr(r, "condition"))) else list(is_null = is.null(r), class = class(r)) }
fe  <- rma.mv(yi, vi, data = d, method = "FE")
fem <- rma.mv(yi, vi, mods = ~ ablat, data = d, method = "FE")
re  <- rma.mv(yi, vi, random = ~ 1 | trial, data = d, method = "REML")
res <- list(
  data = list(yi = d$yi, vi = d$vi, ablat = d$ablat, trial = d$trial),
  cases = list(
    list(id = "fe",            args = list(),                         out = isn(ranef(fe))),
    list(id = "fe-mods",       args = list(),                         out = isn(ranef(fem))),
    list(id = "fe-level90",    args = list(level = 90),               out = isn(ranef(fe, level = 90))),
    list(id = "fe-digits",     args = list(digits = 3),               out = isn(ranef(fe, digits = 3))),
    list(id = "fe-transf",     args = list(transf = "exp"),           out = isn(ranef(fe, transf = exp))),
    list(id = "fe-expand",     args = list(expand = TRUE),            out = isn(ranef(fe, expand = TRUE))),
    list(id = "fe-na.exclude", args = list(na_action = "na.exclude"), out = {op <- options(na.action = "na.exclude"); on.exit(options(op)); isn(ranef(fe))}),
    list(id = "re-control",    args = list(),                         out = isn(ranef(re)))
  ))
write(toJSON(res, digits = NA, auto_unbox = TRUE, na = "null", null = "null"), commandArgs(TRUE)[1])
