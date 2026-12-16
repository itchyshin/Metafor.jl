# JC (16 Dec 2026): R-noise (jitter) protocol, cooks.distance of u_bcg_mod2-058 (bcg, REML, mods = ablat + year).
# Same method as jl-setaside-R2-13dec/R/03-jitter-infl.R: relative 1e-12 * U(-1,1) on every NON-INTEGER input element (yi, vi),
# independent per element, set.seed(s), s = 1..20; seed 0 = no jitter and must reproduce the lane oracle.
# usage: Rscript jitter-cooks-uni.R <seed>  -> ../out/rjit-<seed>.tsv   (columns: seed key idx value)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths())); suppressMessages({library(metafor); library(metadat)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
s <- as.integer(commandArgs(TRUE)[1]); here <- "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/julia-jc-16dec"
b <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
bcg <- data.frame(yi = as.numeric(b$yi), vi = as.numeric(b$vi), ablat = as.numeric(dat.bcg$ablat), year = as.numeric(dat.bcg$year))
jit <- function(d, nms) { for (nm in nms) { x <- d[[nm]]; ni <- x != round(x); u <- runif(length(x), -1, 1); x[ni] <- x[ni] * (1 + 1e-12 * u[ni]); d[[nm]] <- x }; d }
if (s > 0) { set.seed(s); bcg <- jit(bcg, c("yi", "vi")) }
x <- rma(yi, vi, mods = ~ ablat + year, data = bcg, method = "REML")
v <- as.numeric(cooks.distance(x))
write.table(data.frame(seed = s, key = "cooks", idx = seq_along(v), value = sprintf("%.17g", v)), file.path(here, "out", sprintf("rjit-%d.tsv", s)), sep = "\t", quote = FALSE, row.names = FALSE)
