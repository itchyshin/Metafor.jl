# Oracle for runtests_mv_rorder.jl: R 4.6.0 + metafor 5.3-4 on macOS arm64 with vecLib BLAS (R's libRblas.dylib -> libRblas.vecLib.dylib)
# and R's own libRlapack. Writes every fitted number as C99 hex (%a), so the Julia test can compare bit for bit.
# Run: R_LIBS_SITE= R_LIBS=<lib with metafor 5.3-4> Rscript make_mv_rorder.R mv_rorder_data.tsv mv_rorder_oracle.tsv
suppressMessages(library(metafor))
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
a <- commandArgs(TRUE)
dat <- read.delim(a[1], stringsAsFactors = FALSE)
bk <- read.delim(sub("mv_rorder_data", "berkey", a[1]), header = FALSE, stringsAsFactors = FALSE)
names(bk) <- c("trial", "author", "year", "outcome", "yi", "vi")
Vb <- as.matrix(read.delim(sub("mv_rorder_data", "V_berkey", a[1]), header = FALSE))
dimnames(Vb) <- NULL
hx <- function(x) paste(sprintf("%a", as.numeric(x)), collapse = ",")
out <- character()
put <- function(id, res) {
  if (inherits(res, "try-error")) { out <<- c(out, paste(id, "ERR", "", sep = "\t")); return(invisible()) }
  for (nm in c("beta", "sigma2", "tau2", "rho", "gamma2", "phi")) {
    v <- res[[nm]]; if (!is.null(v)) out <<- c(out, paste(id, nm, hx(v), sep = "\t"))
  }
  out <<- c(out, paste(id, "se", hx(res$se), sep = "\t"), paste(id, "vb", hx(res$vb), sep = "\t"),
            paste(id, "ll", hx(as.numeric(logLik(res))), sep = "\t"))
}
run <- function(id, expr) put(id, try(suppressWarnings(expr), silent = TRUE))
for (st in c("UN", "CS", "HCS", "DIAG", "ID", "HAR", "AR"))
  run(paste0("berkey_", st), rma.mv(yi, Vb, mods = ~ outcome + year, random = ~ outcome | trial, struct = st, data = bk))
run("sim_AR",   rma.mv(yi, vi, mods = ~ x1, random = ~ outf | study, struct = "AR", data = dat))
run("sim_HAR",  rma.mv(yi, vi, mods = ~ x1, random = ~ outf | study, struct = "HAR", data = dat))
run("sim_UN",   rma.mv(yi, vi, mods = ~ x1, random = ~ outf | study, struct = "UN", data = dat))
run("sim_UN_nochol", rma.mv(yi, vi, mods = ~ x1, random = ~ outf | study, struct = "UN", data = dat, control = list(cholesky = FALSE)))
run("sim_CAR",  rma.mv(yi, vi, mods = ~ x1, random = ~ outn | study, struct = "CAR", data = dat))
run("sim_GEN",  rma.mv(yi, vi, mods = ~ x1, random = ~ x1 | study, struct = "GEN", data = dat))
run("sim_GDIAG", rma.mv(yi, vi, mods = ~ x1, random = ~ x1 | study, struct = "GDIAG", data = dat))
run("sim_SPEXP", rma.mv(yi, vi, mods = ~ x1, random = ~ lon + lat | const, struct = "SPEXP", data = dat))
run("sim_SPGAU", rma.mv(yi, vi, mods = ~ x1, random = ~ lon + lat | const, struct = "SPGAU", data = dat))
run("sim_SPSPH", rma.mv(yi, vi, mods = ~ x1, random = ~ lon + lat | const, struct = "SPSPH", data = dat))
run("sim_W",    rma.mv(yi, vi, W = w, mods = ~ x1, random = ~ outf | study, struct = "DIAG", data = dat))
run("sim_nearpd", rma.mv(yi, vi, mods = ~ x1, random = ~ outf | study, struct = "UN", data = dat, control = list(nearpd = TRUE)))
run("sim_S2",   rma.mv(yi, vi, mods = ~ x1, random = list(~ 1 | study, ~ 1 | esid), data = dat))
res <- rma.mv(yi, vi, mods = ~ x1, random = list(~ 1 | study, ~ 1 | esid), data = dat)
d <- dfbetas(res); cd <- cooks.distance(res)
out <- c(out, paste("sim_S2", "dfbetas", hx(as.matrix(d)), sep = "\t"), paste("sim_S2", "cooks", hx(cd), sep = "\t"))
writeLines(out, a[2])
