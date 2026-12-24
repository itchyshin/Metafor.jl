# Oracle: optim(method="L-BFGS-B") and nlminb() (no bounds) on 12 objectives with option variants, R 4.6.0.
# Run:  Rscript make_cov_optim_oracle.R   (writes oracle-cov-optim.json)
suppressMessages(library(jsonlite))
F <- list(
 rosen = function(x) 100*(x[2]-x[1]^2)^2+(1-x[1])^2,
 quad3 = function(x) sum((x-c(1,-2,3))^2*c(1,5,0.3))+x[1]*x[2],
 booth = function(x) (x[1]+2*x[2]-7)^2+(2*x[1]+x[2]-5)^2,
 beale = function(x) (1.5-x[1]+x[1]*x[2])^2+(2.25-x[1]+x[1]*x[2]^2)^2+(2.625-x[1]+x[1]*x[2]^3)^2,
 expo  = function(x) exp(x[1])-2*x[1]+x[2]^2*(1+x[1]^2),
 powell = function(x) (x[1]+10*x[2])^2+5*(x[3]-x[4])^2+(x[2]-2*x[3])^4+10*(x[1]-x[4])^4,
 wood = function(x) 100*(x[1]^2-x[2])^2+(x[1]-1)^2+(x[3]-1)^2+90*(x[3]^2-x[4])^2+10.1*((x[2]-1)^2+(x[4]-1)^2)+19.8*(x[2]-1)*(x[4]-1),
 sphere10 = function(x) sum((x-seq_along(x)/10)^2),
 chain6 = function(x) sum(100*(x[-1]-x[-length(x)]^2)^2+(1-x[-length(x)])^2),
 one = function(x) (x[1]-3)^4+x[1]^2,
 himmel = function(x) (x[1]^2+x[2]-11)^2+(x[1]+x[2]^2-7)^2,
 absv = function(x) abs(x[1]-1)+abs(x[2]+2)+0.1*x[1]^2,
 negll = function(x) -sum(dnorm(c(1.2,0.8,2.1,1.7,0.4), x[1], exp(x[2]), log=TRUE)),
 nanfn = function(x) if (x[1] > 0.5) NaN else sum(x^2)
)
S <- list(rosen=list(c(-1.2,1),c(2,-3)), quad3=list(c(0,0,0)), booth=list(c(0,0),c(10,-10)), beale=list(c(1,1),c(0,0)),
  expo=list(c(0.5,0.5)), powell=list(c(3,-1,0,1)), wood=list(c(-3,-1,-3,-1)), sphere10=list(rep(0,10)), chain6=list(rep(-1,6)),
  one=list(1,-5), himmel=list(c(0,0),c(-3,3)), absv=list(c(3,3)), negll=list(c(0,0)))
out <- list()
addL <- function(fn, p0, ...) { a <- list(...); r <- tryCatch(do.call(optim, c(list(p0, F[[fn]], method="L-BFGS-B"), a[names(a) != "ctl"], list(control=a$ctl))), error=function(e) list(err=conditionMessage(e)))
  rec <- list(alg="lb", fn=fn, par0=p0, opts=a)
  if (!is.null(r$err)) rec$err <- r$err else { rec$par <- r$par; rec$value <- r$value; rec$counts <- unname(r$counts); rec$conv <- r$convergence; rec$message <- r$message }
  out[[length(out)+1]] <<- rec }
for (fn in names(S)) for (p0 in S[[fn]]) { addL(fn, p0); addL(fn, p0, ctl=list(lmm=2)); addL(fn, p0, ctl=list(lmm=12, factr=1e3)); addL(fn, p0, ctl=list(maxit=3)); addL(fn, p0, ctl=list(factr=1e12, pgtol=1e-2)); addL(fn, p0, ctl=list(ndeps=1e-5)); addL(fn, p0, ctl=list(parscale=rep(5,length(p0)))); addL(fn, p0, ctl=list(fnscale=2)) }
addL("rosen", c(-1.2,1), lower=c(-2,-2), upper=c(0.5,2)); addL("rosen", c(-1.2,1), lower=c(-2,0.1), upper=c(2,0.8)); addL("rosen", c(-1.2,1), lower=-0.5)
addL("rosen", c(-1.2,1), upper=0.7); addL("quad3", c(0,0,0), lower=c(0,-1,0), upper=c(0.5,Inf,2)); addL("sphere10", rep(0,10), lower=0.2, upper=0.9)
addL("beale", c(1,1), lower=c(0,0), upper=c(2,0.4)); addL("himmel", c(0,0), lower=c(0,0), upper=c(5,5)); addL("one", 1, lower=2.5, upper=10); addL("one", 20, lower=-1, upper=5)
addL("booth", c(0,0), lower=c(-1,-1), upper=c(1,1), ctl=list(lmm=1)); addL("wood", c(-3,-1,-3,-1), lower=-5, upper=c(2,2,2,2)); addL("negll", c(0,0), lower=c(-5,-3), upper=c(5,3))
addL("negll", c(0,0), lower=c(0,0), upper=c(1,1), ctl=list(ndeps=c(1e-3,1e-4), parscale=c(1,2)))
addL("rosen", c(-3,4), lower=c(-1,-1), upper=c(1,1))   # start outside the box
addL("nanfn", c(1,1)); addL("nanfn", c(0,0))
addL("rosen", c(-1.2,1), lower=c(-2,-2,-2)); addL("rosen", c(-1.2,1), ctl=list(ndeps=c(1,2,3)))
addL("rosen", c(-1.2,1), ctl=list(lmm=0))
addN <- function(fn, p0, ...) { a <- list(...); r <- tryCatch(do.call(nlminb, c(list(p0, F[[fn]]), a)), error=function(e) list(err=conditionMessage(e)), warning=function(w) list(err=paste("W:", conditionMessage(w))))
  rec <- list(alg="nb", fn=fn, par0=p0, opts=a)
  if (!is.null(r$err)) rec$err <- r$err else { rec$par <- r$par; rec$objective <- r$objective; rec$iterations <- r$iterations; rec$evaluations <- unname(r$evaluations); rec$conv <- r$convergence; rec$message <- r$message }
  out[[length(out)+1]] <<- rec }
for (fn in names(S)) if (fn != "nanfn") for (p0 in S[[fn]]) { addN(fn, p0); addN(fn, p0, control=list(iter.max=4)); addN(fn, p0, control=list(eval.max=8)); addN(fn, p0, control=list(rel.tol=1e-4, x.tol=1e-3)); addN(fn, p0, control=list(abs.tol=1e-2)); addN(fn, p0, scale=2); addN(fn, p0, scale=rep(c(1,10),length.out=length(p0))); addN(fn, p0, control=list(step.min=0.5, step.max=0.5)); addN(fn, p0, control=list(xf.tol=1e-3, sing.tol=1e-3)) }
addN("rosen", c(-1.2,1), control=list(zzz=1)); addN("rosen", c(-1.2,1), control=list(iter.max=-1)); addN("nanfn", c(1,1)); addN("nanfn", c(0.4,0.4))
addN("rosen", c(-1.2,1), control=list(trace=0, abs.tol=0, rel.tol=1e-15, x.tol=1e-15))
write_json(out, "oracle-cov-optim.json", auto_unbox=TRUE, digits=NA, null="null"); cat(length(out), "cases\n")
