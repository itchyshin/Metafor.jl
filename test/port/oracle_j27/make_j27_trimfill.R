# Oracle for test/port/runtests_j27_trimfill.jl (R 4.6 / metafor 5.3-4): trimfill() on rma.uni fits, numbers and elements.
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
e <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, slab=paste(author, year))
yA <- c(0.1,0.15,0.3,0.4,0.45,0.6,0.7,0.8,0.9,1.0,1.1,1.3); vA <- c(0.01,0.012,0.02,0.03,0.035,0.05,0.06,0.07,0.09,0.1,0.12,0.15)
yT <- c(0.1,0.1,0.3,0.4,0.4,0.6,0.7,0.8,0.9,1.0,1.1,1.1); vT <- c(0.01,0.01,0.02,0.03,0.03,0.05,0.06,0.07,0.09,0.1,0.12,0.12)
D <- list(bcg=list(yi=as.numeric(e$yi), vi=as.numeric(e$vi)), asym=list(yi=yA, vi=vA), ties=list(yi=yT, vi=vT))
cases <- list()
add <- function(id, d, fit_args=list(), tf_args=list()) cases[[id]] <<- list(d=d, fit=fit_args, tf=tf_args)
for (d in names(D)) for (m in c("FE","DL","HS","HE","SJ","PM","ML","REML","EB","GENQ")) {
  if (m == "GENQ") next
  add(paste(d, m, sep="/"), d, list(method=m))
}
for (d in names(D)) for (est in c("L0","R0","Q0")) for (side in c("left","right")) add(paste(d, "DL", est, side, sep="/"), d, list(method="DL"), list(estimator=est, side=side))
for (d in names(D)) { add(paste(d,"knha",sep="/"), d, list(method="REML", test="knha")); add(paste(d,"t",sep="/"), d, list(method="DL", test="t"))
  add(paste(d,"level90",sep="/"), d, list(method="REML", level=90)); add(paste(d,"ilim",sep="/"), d, list(method="DL"), list(ilim=c(0.2,1.0)))
  add(paste(d,"weighted0",sep="/"), d, list(method="DL", weighted=FALSE)); add(paste(d,"maxiter",sep="/"), d, list(method="DL"), list(maxiter=5)) }
out <- list(D=D, cases=list())
getel <- function(t) {
  keys <- c("k0","se.k0","side","k0.est","k.all","p.k0","k","k.f","beta","se","zval","pval","ci.lb","ci.ub","tau2","se.tau2","I2","H2","QE","QEp","yi","vi","fill","ids","slab","slab.null","b","weights","method","test","level","weighted")
  r <- list(); for (k in keys) { v <- t[[k]]; if (is.matrix(v)) v <- as.numeric(v); if (!is.null(v)) { if (is.numeric(v)) v <- as.numeric(v); if (is.factor(v)) v <- as.character(v); if (inherits(v,"integer")) v <- as.numeric(v); r[[k]] <- v } }
  r$nms_has_R <- names(t); r }
for (id in names(cases)) {
  cs <- cases[[id]]; dd <- D[[cs$d]]
  res <- tryCatch({ x <- do.call(rma, c(list(yi=dd$yi, vi=dd$vi), cs$fit)); t <- do.call(trimfill, c(list(x), cs$tf)); getel(t) }, error=function(err) list(error=conditionMessage(err)))
  out$cases[[id]] <- c(list(d=cs$d, fit=cs$fit, tf=cs$tf), res)
}
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", na="string"), "oracle-j27-trimfill.json")
cat(length(out$cases), "cases;", sum(sapply(out$cases, function(z) !is.null(z$error))), "errors\n")
