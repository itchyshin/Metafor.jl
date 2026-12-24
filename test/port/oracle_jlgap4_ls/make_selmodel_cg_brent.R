# JLGAP4-ls (second round): real-R oracle (metafor 5.3-4) for
#  (a) Brent and unknown optim control names (lower, upper, foo, names of other methods) in selmodel(), six new simulated data sets (seeds 7421 to 7426);
#  (b) R's own sensitivity ("noise") of the seven path-sensitive conjugate-gradient cases of selmodel_optim_hess.json: the data
#      are refitted three times with yi * (1 + 1e-13 z); the largest relative change of each reported quantity is stored.
# Run (the noise part is slow, so it is split over processes and merged):
#   Rscript make_selmodel_cg_brent.R cases                 -> part_cases.json
#   Rscript make_selmodel_cg_brent.R noise "<case id>"     -> part_noise_<n>.json   (one process per id)
#   python3 merge_selmodel_cg_brent.py                     -> selmodel_cg_brent.json
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
library(jsonlite)
sim <- function(seed, k, mu, tau, sel) {
  set.seed(seed); vi <- runif(k*3, 0.01, 0.12); yi <- rnorm(k*3, mu, sqrt(tau^2 + vi))
  p <- pnorm(yi/sqrt(vi), lower.tail=FALSE); keep <- runif(k*3) < ifelse(p < 0.05, 1, sel)
  idx <- which(keep)[seq_len(k)]; list(yi=yi[idx], vi=vi[idx]) }
D <- list(d7=sim(7421, 32, 0.22, 0.30, 0.5), d8=sim(7422, 38, 0.12, 0.34, 0.4), d9=sim(7423, 29, 0.32, 0.27, 0.6),
          d10=sim(7424, 41, 0.18, 0.31, 0.45), d11=sim(7425, 35, 0.16, 0.30, 0.55), d12=sim(7426, 43, 0.28, 0.36, 0.5))
# data set of the conjugate-gradient start-value cases below (same recipe as a verifier's e3: five decimals)
sim5 <- function(seed, k, mu, tau, sel) { set.seed(seed)
  vi <- runif(k*3, 0.015, 0.14); yi <- rnorm(k*3, mu, sqrt(tau^2 + vi)); p <- pnorm(yi/sqrt(vi), lower.tail=FALSE)
  keep <- runif(k*3) < ifelse(p < 0.05, 1, sel); idx <- which(keep)[seq_len(k)]; list(yi=round(yi[idx],5), vi=round(vi[idx],5)) }
D$d13 <- sim5(7413, 27, 0.30, 0.25, 0.6)
SF <- c(0.05, 0.5, 1)
cases <- list(); add <- function(id, d, type, steps=NULL, control=list(), method="ML") cases[[length(cases)+1]] <<- list(id=id, d=d, type=type, steps=steps, control=control, method=method)
add("b1/Brent/lower-upper", "d7", "halfnorm", control=list(optmethod="Brent", lower=0, upper=2))
add("b2/Brent/shorthand-lower-upper", "d8", "negexp", control=list(optimizer="Brent", lower=-1, upper=5))
add("b3/Brent/upper-only", "d9", "logistic", control=list(optmethod="Brent", upper=3))
add("b4/Brent/lower-only-REML", "d10", "power", control=list(optmethod="Brent", lower=0), method="REML")
add("b5/Brent/stepfun-bounds", "d11", "stepfun", steps=SF, control=list(optmethod="Brent", lower=c(0), upper=1))
add("b6/Brent/no-bounds", "d12", "beta", control=list(optmethod="Brent"))
add("u1/LBFGSB/unknown-names", "d7", "negexp", control=list(optmethod="L-BFGS-B", foo=1, bar=2))
add("u2/BFGS/upper-ignored", "d8", "halfnorm", control=list(optmethod="BFGS", upper=3, lower=-3))
add("u3/NM/upper-ignored", "d9", "halfnorm", control=list(optmethod="Nelder-Mead", upper=2, maxit=3000))
add("u4/BFGS/other-method-names", "d10", "halfnorm", control=list(optmethod="BFGS", type=2, lmm=3, factr=1e5, pgtol=1e-3))
add("u5/CG/lmm-ignored", "d11", "negexp", control=list(optmethod="CG", lmm=3, factr=1e2, maxit=3000))
add("u7/LBFGSB/unknown-names-d12", "d12", "negexp", control=list(optmethod="L-BFGS-B", foo=1, bar=2))
add("u8/BFGS/unknown-name-d11", "d11", "negexp", control=list(optmethod="BFGS", zzz=TRUE))
# optim CG is chaotic in the last bits of the start values: the port's start values differ from R's by a few units in the
# last place (R's own value is beta 0x1.d14c6b97b37d3p-2, log(tau2 + 0.001) -0x1.3a817620d707cp+1); with the port's start
# values given explicitly, R stops here too (convergence = 1), as the port does with its own start values
add("c9/CG-REML-reltol1e-10-port-start", "d13", "halfnorm", control=list(optmethod="CG", reltol=1e-10, maxit=4000, beta.init=0x1.d14c6b97b37d6p-2, tau2.init=0x1.5adece80faa44p-4+1e-3), method="REML")
add("c12/CG-maxit6000-port-start", "d13", "halfnorm", control=list(optmethod="CG", maxit=6000, beta.init=0x1.d14c6b97b37d6p-2, tau2.init=0x1.5adece80faa44p-4+1e-3))
add("u6/LBFGSB/type-ignored", "d12", "halfnorm", control=list(optmethod="L-BFGS-B", type=3, upper=9))
# (third round) nlminb with control names it does not know: R's own warning ("unrecognized control element(s) named ... ignored"),
# plural when the control list has more than one element, whatever the number of unknown names
add("n1/nlminb/foo", "d7", "halfnorm", control=list(optimizer="nlminb", foo=1))
add("n2/nlminb/foo-bar", "d8", "negexp", control=list(optimizer="nlminb", foo=1, bar=2))
add("n3/nlminb/lower-upper", "d9", "logistic", control=list(optimizer="nlminb", lower=0, upper=2))
add("n4/nlminb/foo-iter.max-REML", "d10", "power", control=list(optimizer="nlminb", foo=1, iter.max=200), method="REML")
add("n5/nlminb/foo-stepfun", "d11", "stepfun", steps=SF, control=list(optimizer="nlminb", foo=1))
add("n6/nlminb/lower-beta", "d12", "beta", control=list(optimizer="nlminb", lower=0))
add("n7/nlminb/zzz-eval.max", "d9", "halfnorm", control=list(optimizer="nlminb", zzz=TRUE, eval.max=500))
add("n8/nlminb/foo-negexppow-ML", "d10", "negexppow", control=list(optimizer="nlminb", foo=1))
add("n9/nlminb/known-names-only", "d7", "negexp", control=list(optimizer="nlminb", iter.max=300, rel.tol=1e-9))
add("n10/nlminb/partial-name-and-foo", "d8", "power", control=list(optimizer="nlminb", iter=300, foo=1, abs.tol=0))
num <- function(v) { v <- as.numeric(v); lapply(v, function(z) if (is.na(z)) "NA" else if (is.infinite(z)) (if (z>0) "Inf" else "-Inf") else z) }
QN <- c("beta","se","tau2","se.tau2","delta","se.delta","ll","LRT","LRTp","hessian","vb","vd")
fitone <- function(d, cs, ...) { res0 <- suppressWarnings(rma(d$yi, d$vi, method=cs$method)); w <- character()
  args <- list(res0, type=cs$type, control=cs$control); if (!is.null(cs$steps)) args$steps <- cs$steps
  r <- withCallingHandlers(try(do.call(selmodel, args), silent=TRUE), warning=function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  list(r=r, w=w) }
getq <- function(r) list(beta=r$beta, se=r$se, tau2=r$tau2, se.tau2=r$se.tau2, delta=r$delta, se.delta=r$se.delta, ll=r$ll, LRT=r$LRT, LRTp=r$LRTp, hessian=c(r$hessian), vb=c(r$vb), vd=c(r$vd))
ARGS <- commandArgs(TRUE); MODE <- ARGS[1]
out <- list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor"))), data=D, cases=list(), noise=list())
if (MODE == "cases") for (cs in cases) { x <- fitone(D[[cs$d]], cs); r <- x$r; e <- list(id=cs$id, warnings=as.list(x$w))
  if (inherits(r, "try-error")) e$error <- conditionMessage(attr(r, "condition")) else { q <- getq(r); for (n in QN) e[[n]] <- num(q[[n]]) }
  out$cases[[length(out$cases)+1]] <- e }
if (MODE == "cases") out$caseargs <- lapply(cases, function(cs) list(id=cs$id, d=cs$d, type=cs$type, steps=cs$steps, control=cs$control, method=cs$method))
# (b) noise of the CG floor cases
H <- jsonlite::fromJSON("selmodel_optim_hess.json", simplifyVector=FALSE)
ids <- if (MODE == "noise") ARGS[2] else character(0)
for (id in ids) {
  mine <- Filter(function(z) z$id == id, cases)
  if (length(mine) > 0) { cs <- mine[[1]]; d <- D[[cs$d]] } else {
    a <- Filter(function(z) z$id == id, H$caseargs)[[1]]
    cs <- list(id=id, d=a$d, type=a$type, steps=if (is.null(a$steps)) NULL else unlist(a$steps), control=a$control, method=a$method)
    d <- H$data[[cs$d]]; d <- list(yi=as.numeric(unlist(d$yi)), vi=as.numeric(unlist(d$vi))) }
  base <- getq(fitone(d, cs)$r); nz <- setNames(rep(0, length(QN)), QN); nerr <- 0; cnt <- list()
  for (s in 1:3) { set.seed(5000 + s); dd <- d; dd$yi <- d$yi * (1 + 1e-13 * rnorm(length(d$yi)))
    y <- fitone(dd, cs)$r
    if (inherits(y, "try-error")) { nerr <- nerr + 1; next }
    q <- getq(y); for (n in QN) { b <- base[[n]]; p <- q[[n]]; v <- max(abs(p - b) / pmax(abs(b), 1e-3), na.rm=TRUE); nz[n] <- max(nz[n], v) } }
  out$noise[[id]] <- list(noise=as.list(nz), nerr=nerr) }
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), if (MODE == "cases") "part_cases.json" else paste0("part_noise_", gsub("[^A-Za-z0-9]", "_", ARGS[2]), ".json"))
cat("done\n")
