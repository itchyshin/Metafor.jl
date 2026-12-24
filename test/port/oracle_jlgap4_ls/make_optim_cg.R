# JLGAP4-ls: R's optim(method = "CG") (numerical gradient) on smooth test functions, for the port of cgmin().
# Run: Rscript make_optim_cg.R   (writes optim_cg.json)
library(jsonlite)
fs <- list(
  rosen  = function(x) 100*(x[2]-x[1]^2)^2 + (1-x[1])^2,
  beale  = function(x) (1.5-x[1]+x[1]*x[2])^2 + (2.25-x[1]+x[1]*x[2]^2)^2 + (2.625-x[1]+x[1]*x[2]^3)^2,
  booth  = function(x) (x[1]+2*x[2]-7)^2 + (2*x[1]+x[2]-5)^2,
  himmel = function(x) (x[1]^2+x[2]-11)^2 + (x[1]+x[2]^2-7)^2,
  quart3 = function(x) sum((x - c(1,2,3))^4) + sum((x - c(1,2,3))^2),
  poly3  = function(x) x[1]^2 + x[1]^4/12 + (x[2]-x[1])^2 + 0.5*x[3]^2 + (x[3]-x[2])^2 + 0.1*x[1]*x[3]^3 + 0.2*x[2]^4,
  expq   = function(x) exp(x[1]) + exp(-x[1]) + (x[2]-x[1])^2 + 0.5*x[3]^2 + (x[3]-x[2])^2)
starts <- list(rosen=list(c(-1.2,1), c(2,2)), beale=list(c(1,1), c(3,0.2)), booth=list(c(0,0), c(5,-4)),
               himmel=list(c(0,0), c(-3,3)), quart3=list(c(0,0,0), c(3,-1,5)), expq=list(c(1,1,1), c(-2,1,0.5)), poly3=list(c(1,1,1), c(-2,1,0.5), c(3,-3,2)))
out <- list()
for (nm in names(fs)) for (s in starts[[nm]]) for (type in 1:3) for (mx in c(100, 5000)) {
  r <- try(optim(s, fs[[nm]], method="CG", control=list(type=type, maxit=mx)), silent=TRUE)
  out[[length(out)+1]] <- list(fn=nm, start=s, type=type, maxit=mx,
      par=as.numeric(r$par), value=r$value, counts=as.integer(r$counts), convergence=r$convergence)
}
write(toJSON(out, auto_unbox=TRUE, digits=NA), "optim_cg.json")
cat(length(out), "cases\n")
