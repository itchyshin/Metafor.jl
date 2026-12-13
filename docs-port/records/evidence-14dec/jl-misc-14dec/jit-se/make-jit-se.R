# R1 test (agreed jitter) for the rma.ls standard errors that differ between port and R (se_rma/LS_1 and se_rma/LS_1-type-alpha of lane jl-lastnames; se, se_rma Sls, Sls-alpha, Sls-delta of lane jl-matrix-helpers).
# relative 1e-12 U(-1,1) on every non-integer input (yi, vi, ablat; counts, years and the group labels are untouched), seeds 1..20, seed 0 = oracle.
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
source("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-misc-14dec/run/predict-confint/jit_lib.R")
J <- 0
src <- readLines("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-misc-14dec/run/lastnames/make-jl-lastnames.R")
Jl <- grep("^J <- ", src, value = TRUE); if (length(Jl)) eval(parse(text = Jl[1]))
b <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
DL <- data.frame(trial = b$trial, year = b$year, ablat = b$ablat, alloc = as.character(b$alloc), tpos = b$tpos, tneg = b$tneg, cpos = b$cpos, cneg = b$cneg, yi = as.numeric(b$yi), vi = as.numeric(b$vi), stringsAsFactors = FALSE)
DL$yi[1] <- DL$yi[1] + J
DM <- data.frame(trial = b$trial, year = b$year, ablat = b$ablat, alloc = b$alloc, tpos = b$tpos, tneg = b$tneg, cpos = b$cpos, cneg = b$cneg, yi = as.numeric(b$yi), vi = as.numeric(b$vi))
out <- list()
for (s in 0:20) {
  set.seed(s); Dl <- if (s == 0) DL else jit_obj(DL, 1e-12); Dm <- if (s == 0) DM else jit_obj(DM, 1e-12)
  f1 <- suppressWarnings(rma(yi, vi, mods = ~ ablat, scale = ~ ablat, data = Dl))
  f2 <- suppressWarnings(rma(yi, vi, mods = ~ ablat, scale = ~ alloc, data = Dm))
  out[[as.character(s)]] <- list(LS_1 = list(se_alpha = as.numeric(metafor:::se.rma(f1, type = "alpha")), se_default = unlist(metafor:::se.rma(f1))),
                                 Sls = list(se_alpha = as.numeric(metafor:::se.rma(f2, type = "alpha")), se_default = unlist(metafor:::se.rma(f2)), se_beta = as.numeric(metafor:::se.rma(f2, type = "beta"))))
}
writeLines(toJSON(out, auto_unbox = TRUE, digits = I(17), na = "string"), "jit-se.json")
