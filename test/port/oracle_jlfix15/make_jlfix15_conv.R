# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4, R 4.6.0, estmeansd 1.0.1, metaBLUE 1.0.0) for JLFIX15 item 1:
#   conv.fivenum(method = "qe" / "bc" / "mln" / "blue"), values, warnings and errors; and the inner results of
#   estmeansd (qe.fit SS values and parameters, set.qe.fit.control starting values, bc/mln location/scale/shape)
# bc and mln draw random numbers (rnorm); every such call is made with seed= (conv.fivenum's own set.seed()).
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix15_conv.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
stopifnot(as.character(packageVersion("estmeansd")) == "1.0.1", as.character(packageVersion("metaBLUE")) == "1.0.0")
num <- function(v) lapply(as.numeric(unlist(v)), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
recw <- function(expr, f = function(r) list()) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") },
                                     message=function(m) invokeRestart("muffleMessage")),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
cf <- function(d) list(mean=num(d$mean), sd=num(d$sd), tval=num(attr(d$mean, "tval")), crit=num(attr(d$mean, "crit")),
                       sig=lapply(attr(d$mean, "sig"), function(z) if (is.na(z)) NULL else z),
                       dist=lapply(attr(d$mean, "dist"), function(z) if (is.na(z)) NULL else z))
out <- list(version=as.character(packageVersion("metafor")), arch=R.version$arch)

# rows: min, q1, median, q3, max, n
R <- list(
   A=c(1, 3, 5, 8, 15, 40),          # S3
   B=c(2, NA, 6, NA, 20, 25),        # S1
   C=c(NA, 10, 12, 15, NA, 60),      # S2
   D=c(-5, -1, 0.5, 2, 6, 30),       # S3 with negative values
   E=c(NA, 1, 2, 6, NA, 100),        # S2, skewed
   F=c(3, NA, 4, NA, 9, 7),          # S1, small n
   G=c(10, 20, 25, 32, 60, 500),     # S3, large n
   H=c(NA, 4, 5, 6, NA, 20),         # S2, symmetric
   I=c(1, 2, 3, 4, 5, 4),            # n < 5: excluded
   J=c(0, 2, 3, 5, 9, 50),           # S3 with a zero minimum
   K=c(0.2, NA, 0.5, NA, 0.9, 12),   # S1 inside (0, 1) (qe: beta can win)
   L=c(NA, 0.3, 0.45, 0.62, NA, 80), # S2 inside (0, 1)
   M=c(5, 5, 6, 8, 12, 30),          # S3 with tied quantiles
   N=c(1, 2, 3, 4, 5, NA),           # n missing
   P=c(NA, -10, -1, 0, NA, 50))      # S2, negative values, skewed
out$rows <- lapply(R, num)
call1 <- function(r, method, seed=NULL, test=TRUE, dist="norm") {
   a <- list(min=r[1], q1=r[2], median=r[3], q3=r[4], max=r[5], n=r[6], method=method, test=test, dist=dist)
   if (!is.null(seed)) a$seed <- seed
   do.call(conv.fivenum, a)
}
cases <- list()
add <- function(id, rows, method, seed=NULL, test=TRUE, dist="norm") {
   M <- do.call(rbind, R[rows])
   expr <- quote({
      a <- list(min=M[,1], q1=M[,2], median=M[,3], q3=M[,4], max=M[,5], n=M[,6], method=method, test=test, dist=dist)
      if (!is.null(seed)) a$seed <- seed
      do.call(conv.fivenum, a)
   })
   cases[[id]] <<- c(list(rows=rows, method=method, seed=seed, test=test, distarg=dist), recw(eval(expr), cf))
}
for (m in c("blue", "qe")) for (r in names(R)) add(paste0(m, ".", r), r, m)
for (m in c("bc", "mln")) for (r in names(R)) add(paste0(m, ".", r), r, m, seed=as.integer(match(r, names(R)) + 100))
add("blue.all", setdiff(names(R), "N"), "blue")
add("qe.all", names(R), "qe")
add("qe.all.notest", names(R), "qe", test=FALSE)
pos <- c("A", "B", "C", "E", "F", "G", "H", "I", "K", "L", "M")
add("bc.multi", pos, "bc", seed=7L)
add("mln.multi", pos, "mln", seed=11L)
add("bc.multi2", c("G", "A", "C"), "bc", seed=2024L)
add("mln.multi2", c("G", "A", "C"), "mln", seed=99L)
add("bc.neg", c("A", "D"), "bc", seed=1L)          # error: non-positive values (row 2)
add("mln.zero", c("J"), "mln", seed=1L)            # error: non-positive values (row 1)
add("blue.lnorm", c("A", "B"), "blue", dist="lnorm")  # warning: switching to luo/wan/shi
add("qe.mixed", c("A"), c("qe", "luo/wan/shi"))       # error: same method needed
add("blue.mixed", c("A"), c("blue", "wan"))           # error
add("qe.partial", c("A", "C"), "q")                   # partial method name -> qe
add("bc.partial", c("A"), "b", seed=5L)               # "b" -> first match "bc"
add("qe.carry", c("P", "E", "A"), "qe")                # a skipped negative row leaves test=TRUE for the next rows
add("qe.carry.notest", c("P", "E", "A"), "qe", test=FALSE)
add("luo.qe", c("A"), c("luo/wan/shi", "qe"), test=FALSE)    # R: object 'tmp' not found (sd step reads tmp)
add("luo.blue", c("A"), c("luo/wan/shi", "blue"), test=FALSE)
out$cases <- cases

# inner results (estmeansd), on rows with valid input
inner <- list()
for (r in c("A", "B", "C", "D", "E", "F", "G", "H", "J", "K", "L", "M")) {
   v <- R[[r]]; a <- list(n=v[6])
   if (!is.na(v[1])) a$min.val <- v[1]; if (!is.na(v[2])) a$q1.val <- v[2]; a$med.val <- v[3]
   if (!is.na(v[4])) a$q3.val <- v[4]; if (!is.na(v[5])) a$max.val <- v[5]
   inner[[r]] <- list(qe=recw(do.call(estmeansd::qe.mean.sd, a), function(x) list(values=num(x$values), sel=x$selected.dist,
                         norm=num(x$fitted.dists$norm.par), lnorm=num(x$fitted.dists$lnorm.par), gamma=num(x$fitted.dists$gamma.par),
                         weibull=num(x$fitted.dists$weibull.par), beta=num(x$fitted.dists$beta.par),
                         means=num(sapply(names(x$values), function(d) x[[paste0(d, ".est.mean")]])),
                         sds=num(sapply(names(x$values), function(d) x[[paste0(d, ".est.sd")]])))))
   sc <- if (!anyNA(v[1:5])) "S3" else if (!is.na(v[2])) "S2" else "S1"   # (get.scenario() with NULL arguments says S3)
   q <- switch(sc, S1=c(a$min.val, a$med.val, a$max.val), S2=c(a$q1.val, a$med.val, a$q3.val), S3=c(a$min.val, a$q1.val, a$med.val, a$q3.val, a$max.val))
   inner[[r]]$con <- recw(estmeansd:::set.qe.fit.control(q, v[6], sc, FALSE), function(x) list(weibull.shape.start=num(x$weibull.shape.start),
                         weibull.scale.start=num(x$weibull.scale.start), lnorm.mu.start=num(x$lnorm.mu.start), lnorm.sigma.start=num(x$lnorm.sigma.start)))
   if (all(q > 0)) {
      set.seed(1); inner[[r]]$bc <- recw(do.call(estmeansd::bc.mean.sd, a), function(x) list(location=num(x$location), scale=num(x$scale), shape=num(x$shape), mean=num(x$est.mean), sd=num(x$est.sd)))
      set.seed(1); inner[[r]]$mln <- recw(do.call(estmeansd::mln.mean.sd, a), function(x) list(location=num(x$location), scale=num(x$scale), shape=num(x$shape), mean=num(x$est.mean), sd=num(x$est.sd)))
   }
   inner[[r]]$blue <- recw(metaBLUE::BLUE_s(q, v[6], sc), function(x) list(muhat=num(x$muhat), sigmahat=num(x$sigmahat)))
}
out$inner <- inner
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix15-conv.json")
