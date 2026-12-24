# Oracle: optim(method="Nelder-Mead") / optimHess / optimize on several objectives, R 4.6.0 (feeds tetrachoric.jl's nmmin port).
# Run: Rscript make_cov_nm_oracle.R   (writes oracle-cov-nm.json)
suppressMessages(library(jsonlite))
F <- list(
 rosen = function(x) 100*(x[2]-x[1]^2)^2+(1-x[1])^2,
 beale = function(x) (1.5-x[1]+x[1]*x[2])^2+(2.25-x[1]+x[1]*x[2]^2)^2+(2.625-x[1]+x[1]*x[2]^3)^2,
 himmel = function(x) (x[1]^2+x[2]-11)^2+(x[1]+x[2]^2-7)^2,
 sphere4 = function(x) sum((x-c(1,2,3,4))^2),
 powell = function(x) (x[1]+10*x[2])^2+5*(x[3]-x[4])^2+(x[2]-2*x[3])^4+10*(x[1]-x[4])^4,
 absv = function(x) abs(x[1]-1)+abs(x[2]+2)+0.1*x[1]^2,
 nanfn = function(x) if (x[1] > 0.5 || x[2] < -3) NaN else sum((x-c(0.4,-1))^2),
 steep = function(x) exp(5*x[1])+x[2]^2+exp(-5*x[1]),
 flat = function(x) round(sum(x^2), 2),
 zeroS = function(x) sum((x-c(0.3,-0.2))^2),
 negll = function(x) -sum(dnorm(c(1.2,0.8,2.1,1.7,0.4), x[1], exp(x[2]), log=TRUE))
)
S <- list(rosen=list(c(-1.2,1),c(2,-3),c(0,0)), beale=list(c(1,1),c(0,0)), himmel=list(c(0,0),c(-3,3),c(5,5)),
  sphere4=list(rep(0,4),c(10,-10,5,0)), powell=list(c(3,-1,0,1)), absv=list(c(3,3),c(0,0)), nanfn=list(c(0,0),c(0.45,-1)),
  steep=list(c(1,1),c(-0.5,2)), flat=list(c(1,1)), zeroS=list(c(0,0)), negll=list(c(0,0),c(3,2)))
out <- list()
for (fn in names(S)) for (p0 in S[[fn]]) for (o in list(list(), list(maxit=30), list(reltol=1e-12), list(abstol=0.5), list(maxit=500, reltol=1e-3))) {
  r <- tryCatch(suppressWarnings(do.call(optim, c(list(p0, F[[fn]], method="Nelder-Mead", hessian=FALSE), list(control=o)))), error=function(e) NULL)
  rec <- list(kind="nm", fn=fn, par0=p0, ctl=o)
  if (is.null(r)) rec$err <- TRUE else { rec$par <- r$par; rec$value <- r$value; rec$counts <- unname(r$counts[1]); rec$conv <- r$convergence }
  out[[length(out)+1]] <- rec
}
# optimHess at fixed points
for (fn in c("rosen","himmel","sphere4","negll")) for (p0 in S[[fn]]) {
  h <- optimHess(p0, F[[fn]])
  out[[length(out)+1]] <- list(kind="hess", fn=fn, par0=p0, hess=h)
}
# optimize
O <- list(quad=function(x) (x-1/3)^2, cosx=function(x) cos(x), cubic=function(x) x^3-x, nanf=function(x) if (x > 1) NaN else (x-0.5)^2, abs=function(x) abs(x-0.2), flat=function(x) round(x^2, 3))
for (nm in names(O)) for (iv in list(c(0,1), c(-2,3), c(0.1,0.9))) {
  r <- optimize(O[[nm]], interval=iv)
  out[[length(out)+1]] <- list(kind="opt", fn=nm, lo=iv[1], hi=iv[2], x=r$minimum, v=r$objective)
}
write_json(out, "oracle-cov-nm.json", digits=NA, auto_unbox=TRUE, na="string")
cat(length(out), "records\n")
