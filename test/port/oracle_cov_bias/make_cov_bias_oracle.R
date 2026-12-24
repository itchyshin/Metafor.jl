# Oracle: integrate() on infinite ranges (QUADPACK qagi) and uniroot(extendInt=) on awkward integrands/functions, R 4.6.0.
# Run: Rscript make_cov_bias_oracle.R   (writes oracle-cov-bias.json)
suppressMessages(library(jsonlite))
I <- list(
 gauss = function(x) exp(-x^2/2),
 cauchy = function(x) 1/(1+x^2),
 expo = function(x) exp(-x),
 sing = function(x) x^-0.9*exp(-x),
 sing2 = function(x) 1/sqrt(x)*exp(-x),
 osc = function(x) sin(x)/x,
 osc2 = function(x) sin(5*x)*exp(-0.1*abs(x)),
 slow = function(x) 1/(1+abs(x))^1.05,
 div = function(x) 1/(1+abs(x)),
 spike = function(x) exp(-1000*(x-1.3)^2) + exp(-x^2),
 steps = function(x) ifelse(floor(x) %% 2 == 0, 1, 0.5)*exp(-abs(x)/3),
 heavy = function(x) 1/(1+abs(x))^3,
 nasty = function(x) abs(sin(30*x))/(1+x^2),
 lognorm = function(x) dnorm(log(x))/x
)
rg <- list(list("-Inf","Inf"), list(0,"Inf"), list("-Inf",0), list(1.5,"Inf"), list("-Inf",-2))
out <- list()
for (nm in names(I)) for (g in rg) {
  lo <- as.numeric(g[[1]]); up <- as.numeric(g[[2]])
  for (o in list(list(), list(rel=1e-10, abs=1e-10), list(sub=5))) {
    rel <- if (!is.null(o$rel)) o$rel else .Machine$double.eps^0.25
    ab <- if (!is.null(o$abs)) o$abs else rel
    sub <- if (!is.null(o$sub)) o$sub else 100L
    r <- tryCatch(suppressWarnings(integrate(Vectorize(I[[nm]]), lo, up, rel.tol=rel, abs.tol=ab, subdivisions=sub, stop.on.error=FALSE)), error=function(e) NULL)
    if (is.null(r)) next
    out[[length(out)+1]] <- list(kind="int", fn=nm, lo=g[[1]], up=g[[2]], rel=rel, abs=ab, sub=sub, value=r$value, err=r$abs.error, ier=match(r$message, c("OK","maximum number of subdivisions reached","roundoff error was detected","extremely bad integrand behaviour","roundoff error is detected in the extrapolation table","the integral is probably divergent","the input is invalid"))-1)
  }
}
U <- list(lin = function(x) x - 5, cub = function(x) x^3 - 2*x - 5, ex = function(x) exp(x) - 100, nanl = function(x) if (x < -3) NaN else x^2 - 4*x + 1, big = function(x) 1e5*(x-50), dn = function(x) -(x - 20), inf1 = function(x) if (x > 30) Inf else x - 25)
for (nm in names(U)) for (iv in list(c(0,1), c(-1,1), c(2,3), c(0,0.5))) for (ex in c("no","yes","downX","upX")) {
  r <- tryCatch(suppressWarnings(uniroot(U[[nm]], iv, extendInt=ex, tol=1e-9)), error=function(e) NULL)
  rec <- list(kind="root", fn=nm, lo=iv[1], up=iv[2], ext=ex)
  if (is.null(r)) rec$err <- TRUE else rec$root <- r$root
  out[[length(out)+1]] <- rec
}
write_json(out, "oracle-cov-bias.json", digits=NA, auto_unbox=TRUE, na="string")
cat(length(out), "records\n")
