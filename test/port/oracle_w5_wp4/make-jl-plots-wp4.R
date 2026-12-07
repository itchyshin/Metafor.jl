# Supplementary R oracle for the plots record of the Julia port: PARITY-PLAN.md WP4 (4 December 2026). REAL R, metafor 5.3.4.
# Run (this folder): ORACLE_LIB=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make-jl-plots-wp4.R
# Same recorder (trace-lib.R), same data, same fits and same comparison rule and tolerances as make-jl-plots.R; the cases are
# the differences from R that the coverage tests of 4 December had recorded as @test_broken, and their siblings (forest refline = NA, NA label,
# predtail, clim; funnel type / legend; labbe legend) plus the seeded qqnorm envelope. Written to oracle-jl-plots-wp4.json,
# which run-jl-plots.jl merges with oracle-jl-plots.json. The 236 cases of oracle-jl-plots.json are not touched.
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages({library(metafor); library(metadat); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
source("trace-lib.R"); E <- mk_env()
numv <- function(x) unname(as.numeric(x))

## data and fits: copied from make-jl-plots.R (bcg only)
b <- dat.bcg
DS <- list()
DS$bcg <- list(ai=numv(b$tpos), bi=numv(b$tneg), ci=numv(b$cpos), di=numv(b$cneg), ablat=numv(b$ablat), year=numv(b$year),
               alloc=as.character(b$alloc), slab=paste0("T", b$trial))
DS$bcg$ni <- DS$bcg$ai + DS$bcg$bi + DS$bcg$ci + DS$bcg$di
e <- escalc("RR", ai=ai, bi=bi, ci=ci, di=di, data=DS$bcg); DS$bcg$yi <- numv(e$yi); DS$bcg$vi <- numv(e$vi)
bd <- as.data.frame(DS$bcg, stringsAsFactors=FALSE)
CT <- list(threshold=1e-12, maxiter=1000)
uD  <- rma(yi, vi, data=bd, method="DL", slab=slab, measure="RR")
uR  <- rma(yi, vi, data=bd, method="REML", slab=slab, control=CT, measure="RR")
uM  <- rma(yi, vi, mods=~ablat, data=bd, method="DL", slab=slab, measure="RR")
cRR <- rma(ai=ai, bi=bi, ci=ci, di=di, data=bd, measure="RR", method="DL", slab=slab)
YI <- DS$bcg$yi; VI <- DS$bcg$vi; SLAB <- DS$bcg$slab
SNA <- c(NA, paste("S", 2:13))

cases <- list()
add <- function(.id, .fname, .tol, ...) {
  cat("case", .id, "\n")
  r <- tryCatch(run_traced(E, .fname, ...), error=function(e) list(error=conditionMessage(e)))
  if (is.null(r$error)) r$ret <- conv(if (is.data.frame(r$ret)) as.list(r$ret) else r$ret) else cat("  ERROR:", r$error, "\n")
  r$fname <- .fname; r$tol <- .tol
  cases[[.id]] <<- r
}
F <- "forest.rma"; FDf <- "forest.default"; G <- "funnel.rma"; Lb <- "labbe.rma"; Rg <- "regplot.rma"; Q <- "qqnorm.rma.uni"
CF <- function(fit, ...) { cu <- cumul(fit); E$forest.cumul.rma(cu, ...) }
CFn <- "cumf"; assign("cumf", CF, envir=E)

## refline = NA: no reference line (is.numeric(NA) is FALSE)
add("wp4.forest.refline.NA", F, "A", uD, refline=NA)
add("wp4.forest.default.refline.NA", FDf, "A", YI, vi=VI, slab=SLAB, refline=NA)
add("wp4.cumf.refline.NA", CFn, "A", uD, refline=NA)
## an NA study label is drawn as "NA"
add("wp4.forest.slab.NA", F, "A", uD, slab=SNA)
add("wp4.forest.default.slab.NA", FDf, "A", YI, vi=VI, slab=SNA)
## forest.default with an NA outcome (element 3): the row is dropped
add("wp4.forest.default.NA.yi", FDf, "A", replace(YI, 3, NA), vi=VI, slab=SLAB)
## the same in funnel, funnel.default and regplot (labels drawn with label = "all")
add("wp4.funnel.slab.NA", G, "A", uD, slab=SNA, label="all")
add("wp4.funnel.default.slab.NA", "funnel.default", "A", YI, vi=VI, slab=SNA, label="all")
add("wp4.regplot.slab.NA", Rg, "A", uM, mod="ablat", slab=SNA, label="all")
## predstyle = "dist" with predtail
add("wp4.forest.dist.tail.upper", F, "B", uR, addpred=TRUE, predstyle="dist", predtail="upper")
add("wp4.forest.dist.tail.lower", F, "B", uR, addpred=TRUE, predstyle="dist", predtail="lower")
add("wp4.forest.dist.tail.lt0", F, "B", uR, addpred=TRUE, predstyle="dist", predtail="<0")
add("wp4.forest.dist.tail.gt", F, "B", uR, addpred=TRUE, predstyle="dist", predtail=">-0.5")
add("wp4.forest.dist.tail.num", F, "B", uR, addpred=TRUE, predstyle="dist", predtail=-1)
add("wp4.forest.dist.tail.transf", F, "B", uR, addpred=TRUE, predstyle="dist", predtail="upper", transf=exp)
## clim (the older name of olim)
add("wp4.forest.clim", F, "A", uD, clim=c(-2, 1))
add("wp4.forest.clim.olim", F, "A", uD, clim=c(-2, 1), olim=c(-1, 0))
add("wp4.forest.default.clim", FDf, "A", YI, vi=VI, slab=SLAB, clim=c(-2, 1))
add("wp4.cumf.clim", CFn, "A", uD, clim=c(-1.2, -0.4))
add("wp4.forest.err.clim.len", F, "A", uD, clim=c(1, 2, 3))
add("wp4.forest.err.clim.na", F, "A", uD, clim=c(NA, 1))
## the cumulative forest plot checks olim as forest.rma does
add("wp4.cumf.err.olim.len", CFn, "A", uD, olim=c(1, 2, 3))
add("wp4.cumf.err.olim.na", CFn, "A", uD, olim=c(NA, 1))
## funnel: type and legend position are checked
add("wp4.funnel.err.type", G, "A", uM, type="oops")
add("wp4.funnel.err.legend", G, "A", uD, legend="oops")
add("wp4.funnel.legend.partial", G, "A", uD, legend="topl")
add("wp4.funnel.legend.top", G, "A", uD, legend="top")
## labbe legend
add("wp4.labbe.pi.legend", Lb, "A", cRR, pi=TRUE, ci=TRUE, legend=TRUE)
add("wp4.labbe.legend.partial", Lb, "A", cRR, legend="bottomr")
add("wp4.labbe.err.legend", Lb, "A", cRR, legend="oops")
## regplot legend position
add("wp4.regplot.err.legend", Rg, "A", uM, mod="ablat", legend="oops")
## qqnorm with the simulated envelope, seeded on both sides (R: set.seed(seed) inside qqnorm.rma.uni)
add("wp4.qqnorm.labelout.seed", Q, "A", uD, label="out", seed=1234)
add("wp4.qqnorm.envelope.seed", Q, "A", uD, seed=42)
add("wp4.qqnorm.envelope.mods.seed", Q, "A", uM, seed=7, bonferroni=TRUE, reps=500)

## R fault, recorded for the report only (not a case of the record): labbe with lty of length 3 gives a legend with a fifth, NA entry
rf <- tryCatch(run_traced(E, Lb, cRR, pi=TRUE, ci=TRUE, legend=TRUE, lty=c("solid", "dashed", "dotted")), error=function(e) list(error=conditionMessage(e)))
rfault <- list(labbe.lty3.legend=list(trace=rf$trace, fname=Lb))

write_json(list(meta=list(R=R.version.string, metafor="5.3.4", note="supplement to oracle-jl-plots.json (WP4); same recorder and rule"),
                data=list(bcg=DS$bcg), cases=cases, rfault=rfault), "oracle-jl-plots-wp4.json", auto_unbox=TRUE, digits=NA, na="string", pretty=FALSE, null="null")
cat("done", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors\n")
