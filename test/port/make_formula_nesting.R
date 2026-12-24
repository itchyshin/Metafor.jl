# Oracle for runtests_formula_nesting.jl: metafor 5.3-4, dat.bcg (RR), g = rep(c("u","v","w"), length.out = 13).
# Run: Rscript make_formula_nesting.R   (writes oracle_formula_nesting/formula_nesting.json; no data rows stored)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages({library(metafor); library(jsonlite)})
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
dat$g <- factor(rep(c("u","v","w"), length.out=nrow(dat)))
dat$yc <- dat$year - 1950
fs <- c("~ alloc/ablat","~ alloc*ablat - alloc","~ ablat + alloc:ablat","~ alloc:ablat + ablat","~ g/alloc","~ alloc*g",
        "~ g + alloc + ablat:g:alloc","~ ablat/alloc","~ yc*alloc - ablat","~ alloc:g + ablat","~ 0 + alloc/ablat","~ (alloc + g)/ablat")
out <- list()
for (f in fs) {
  r <- suppressWarnings(rma(yi, vi, mods=as.formula(f), data=dat, method="REML"))
  out[[f]] <- list(names=rownames(r$beta), beta=c(r$beta), ll=as.numeric(logLik(r)))
}
dir.create("oracle_formula_nesting", showWarnings=FALSE)
write(toJSON(out, digits=NA, auto_unbox=TRUE), "oracle_formula_nesting/formula_nesting.json")
