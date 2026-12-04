# JLGAP4-ls: real-R oracle (metafor 5.3-4) for selmodel() with optim methods CG, L-BFGS-B, Brent and with the
# Hessian packages pracma and calculus. Simulated data only (seeds 7301 to 7306, not used before).
# Run: Rscript make_selmodel_optim_hess.R   (writes selmodel_optim_hess.json)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
library(jsonlite)
sim <- function(seed, k, mu, tau, sel) {
  set.seed(seed)
  vi <- runif(k*3, 0.01, 0.12); yi <- rnorm(k*3, mu, sqrt(tau^2 + vi))
  p <- pnorm(yi/sqrt(vi), lower.tail=FALSE)
  keep <- runif(k*3) < ifelse(p < 0.05, 1, sel)
  idx <- which(keep)[seq_len(k)]
  list(yi=yi[idx], vi=vi[idx])
}
D <- list(d1=sim(7301, 30, 0.25, 0.30, 0.5), d2=sim(7302, 36, 0.10, 0.35, 0.4), d3=sim(7303, 28, 0.35, 0.28, 0.6),
          d4=sim(7304, 40, 0.20, 0.32, 0.45), d5=sim(7305, 34, 0.15, 0.30, 0.55), d6=sim(7306, 44, 0.30, 0.38, 0.5))
cases <- list()
add <- function(id, d, type, steps=NULL, control=list(), method="ML") cases[[length(cases)+1]] <<- list(id=id, d=d, type=type, steps=steps, control=control, method=method)
SF <- c(0.05, 0.5, 1)
add("d2/halfnorm/CG", "d2", "halfnorm", control=list(optimizer="optim", optmethod="CG", maxit=3000))
add("d3/halfnorm/CG-type2", "d3", "halfnorm", control=list(optmethod="CG", type=2, maxit=3000))
add("d4/negexp/CG", "d4", "negexp", control=list(optimizer="CG", maxit=3000))
add("d5/halfnorm/CG-type3", "d5", "halfnorm", control=list(optmethod="CG", type=3, maxit=3000))
add("d6/negexp/CG-reltol", "d6", "negexp", control=list(optmethod="CG", reltol=1e-10, maxit=4000))
add("d4/stepfun/CG", "d4", "stepfun", steps=SF, control=list(optmethod="CG", maxit=3000))
add("d3/beta/CG-default", "d3", "beta", control=list(optmethod="CG"))
add("d5/logistic/CG-maxit", "d5", "logistic", control=list(optmethod="CG", maxit=15))
add("d2/halfnorm/LBFGSB", "d2", "halfnorm", control=list(optimizer="optim", optmethod="L-BFGS-B"))
add("d3/halfnorm/LBFGSB-factr", "d3", "halfnorm", control=list(optmethod="L-BFGS-B", factr=1e3, pgtol=1e-8))
add("d4/logistic/LBFGSB", "d4", "logistic", control=list(optimizer="L-BFGS-B"))
add("d5/beta/LBFGSB-ndeps", "d5", "beta", control=list(optmethod="L-BFGS-B", lmm=3, ndeps=1e-4))
add("d6/negexp/LBFGSB", "d6", "negexp", control=list(optmethod="L-BFGS-B"))
add("d2/stepfun/LBFGSB", "d2", "stepfun", steps=SF, control=list(optmethod="L-BFGS-B"))
add("d4/negexp/LBFGSB-maxit", "d4", "negexp", control=list(optmethod="L-BFGS-B", maxit=4))
add("d2/halfnorm/Brent", "d2", "halfnorm", control=list(optmethod="Brent"))
add("d2/negexp/pracma", "d2", "negexp", control=list(hesspack="pracma"))
add("d4/logistic/pracma-h", "d4", "logistic", control=list(hesspack="pracma", hessianCtrl=list(h=1e-3)))
add("d5/halfnorm/pracma", "d5", "halfnorm", control=list(hesspack="pracma"))
add("d3/beta/pracma", "d3", "beta", control=list(hesspack="pracma"))
add("d6/stepfun/pracma", "d6", "stepfun", steps=SF, control=list(hesspack="pracma"))
add("d2/halfnorm/pracma-htransf", "d2", "halfnorm", control=list(hesspack="pracma", htransf=TRUE))
add("d2/halfnorm/calculus", "d2", "halfnorm", control=list(hesspack="calculus"))
add("d4/negexp/calculus-acc2", "d4", "negexp", control=list(hesspack="calculus", hessianCtrl=list(accuracy=2)))
add("d5/logistic/calculus-acc6", "d5", "logistic", control=list(hesspack="calculus", hessianCtrl=list(accuracy=6)))
add("d3/stepfun/calculus", "d3", "stepfun", steps=SF, control=list(hesspack="calculus"))
add("d6/beta/calculus-stepsize", "d6", "beta", control=list(hesspack="calculus", hessianCtrl=list(stepsize=1e-3)))
add("d4/halfnorm/calculus-htransf", "d4", "halfnorm", control=list(hesspack="calculus", htransf=TRUE))
add("d5/beta/LBFGSB-calculus", "d5", "beta", control=list(optmethod="L-BFGS-B", hesspack="calculus"), method="REML")
add("d4/stepfun/CG-pracma", "d4", "stepfun", steps=SF, control=list(optmethod="CG", hesspack="pracma", maxit=3000), method="REML")
add("d2/halfnorm/hesspack-partial", "d2", "halfnorm", control=list(hesspack="prac"))
num <- function(v) { v <- as.numeric(v); lapply(v, function(z) if (is.na(z)) "NA" else if (is.infinite(z)) (if (z>0) "Inf" else "-Inf") else z) }
out <- list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor"))), data=D, cases=list())
for (cs in cases) {
  d <- D[[cs$d]]
  res0 <- suppressWarnings(rma(d$yi, d$vi, method=cs$method))
  w <- character(); 
  args <- list(res0, type=cs$type, control=cs$control)
  if (!is.null(cs$steps)) args$steps <- cs$steps
  r <- withCallingHandlers(try(do.call(selmodel, args), silent=TRUE), warning=function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  e <- list(id=cs$id, warnings=as.list(w))
  if (inherits(r, "try-error")) e$error <- conditionMessage(attr(r, "condition")) else {
    e$beta <- num(r$beta); e$se <- num(r$se); e$tau2 <- num(r$tau2); e$se.tau2 <- num(r$se.tau2)
    e$delta <- num(r$delta); e$se.delta <- num(r$se.delta); e$ll <- num(r$ll); e$LRT <- num(r$LRT); e$LRTp <- num(r$LRTp)
    e$hessian <- num(r$hessian); e$vb <- num(r$vb); e$vd <- num(r$vd)
  }
  out$cases[[length(out$cases)+1]] <- e
}
out$caseargs <- lapply(cases, function(cs) list(id=cs$id, d=cs$d, type=cs$type, steps=cs$steps, control=cs$control, method=cs$method))
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "selmodel_optim_hess.json")
cat("done", length(out$cases), "\n")
