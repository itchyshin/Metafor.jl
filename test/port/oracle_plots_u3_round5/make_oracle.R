args <- commandArgs(TRUE); casef <- args[1]; outf <- args[2]
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "trace_lib.R"))
E <- mk_env()
J <- jsonlite::fromJSON(casef, simplifyVector=FALSE)
D <- J$data; num <- function(v) as.numeric(unlist(v))
dat <- data.frame(ai=num(D$ai), bi=num(D$bi), ci=num(D$ci), di=num(D$di), yi=num(D$yi), vi=num(D$vi), ablat=num(D$ablat), year=num(D$year), stringsAsFactors=FALSE)
slab <- unlist(D$slab)
sup <- function(x) suppressWarnings(suppressMessages(x))
M <- list()
M$D <- sup(rma(yi, vi, data=dat, method="DL", slab=slab, measure="RR"))
M$F <- sup(rma(yi, vi, data=dat, method="FE", slab=slab, measure="RR"))
M$R <- sup(rma(yi, vi, data=dat, method="REML", slab=slab, measure="RR"))
M$M <- sup(rma(yi, vi, mods=~ablat, data=dat, method="DL", slab=slab, measure="RR"))
M$MF <- sup(rma(yi, vi, mods=~ablat, data=dat, method="FE", slab=slab, measure="RR"))
M$M2 <- sup(rma(yi, vi, mods=~ablat+year, data=dat, method="DL", slab=slab, measure="RR"))
M$T <- sup(rma(measure="RR", ai=ai, bi=bi, ci=ci, di=di, data=dat, method="DL", slab=slab))
M$H <- sup(rma.mh(measure="OR", ai=ai, bi=bi, ci=ci, di=di, data=dat, slab=slab))
M$TFD <- sup(trimfill(M$D)); M$TFF <- sup(trimfill(M$F))
hx <- function(x) ifelse(is.nan(x) | is.na(x), "NA", ifelse(is.infinite(x), ifelse(x > 0, "Inf", "-Inf"), sprintf("h:%a", x)))
flat <- function(v) {
  if (is.null(v)) return("NULL")
  if (is.list(v)) { if (length(v) == 0) return(character(0)); return(unlist(lapply(v, flat))) }
  if (is.character(v)) return(ifelse(is.na(v) | v %in% c("NA","NaN"), "NA", paste0("s:", v)))
  if (is.logical(v)) return(hx(as.numeric(v)))
  if (is.numeric(v)) return(hx(v))
  paste0("s:", paste(deparse(v), collapse=""))
}
KEYS <- c("x","y","x0","y0","x1","y1","xleft","ybottom","xright","ytop","a","b","h","v","at","side","mat","xlim","ylim","usr","col","border","bg","lty","pch","lwd","adj","pos","font","labels","text","legend")
thin <- function(t) if (length(t) > 300) c(paste0("LEN:", length(t)), t[seq(1, length(t), by=211)], tail(t, 3)) else t
enc <- function(tr) lapply(tr, function(r) { a <- r$args[intersect(names(r$args), KEYS)]; a <- lapply(a, function(z) thin(flat(z)))
  o <- list(fn=r$fn, a=a); if (!is.null(r$usr)) o$usr <- thin(flat(r$usr)); o })
conv_arg <- function(v) {
  if (is.list(v) && !is.null(names(v))) {
    if (!is.null(v[["@f"]])) return(switch(v[["@f"]], exp=exp, x2=function(x) x*2))
    if (!is.null(v[["@cols"]])) return(do.call(cbind, lapply(v[["@cols"]], num)))
  }
  if (is.list(v)) { u <- unlist(v); return(if (is.integer(u)) as.numeric(u) else u) }
  if (is.integer(v)) return(as.numeric(v))
  v
}
fixnames <- function(a) { names(a) <- gsub("_", ".", names(a)); a }
out <- file(outf, "w")
for (cs in J$cases) {
  options(na.action="na.omit"); set.seed(1)
  a <- fixnames(lapply(cs$args, conv_arg)); fn <- cs$fn; m <- cs$model
  E$.trace <- list()
  pdf(NULL)
  r <- tryCatch({
    withCallingHandlers({
      switch(fn,
        forest = do.call(E$forest.rma, c(list(M[[m]]), a)),
        forest_default = do.call(E$forest.default, c(list(dat$yi, dat$vi), a)),
        forest_cumul = do.call(E$forest.cumul.rma, c(list(sup(cumul(M[[m]]))), a)),
        funnel = do.call(E$funnel.rma, c(list(M[[m]]), a)),
        radial = do.call(E$radial.rma, c(list(M[[m]]), a)),
        labbe = do.call(E$labbe.rma, c(list(M[[m]]), a)),
        baujat = do.call(E$baujat.rma, c(list(M[[m]]), a)),
        qqnorm = do.call(if (m == "H") E$qqnorm.rma.mh else E$qqnorm.rma.uni, c(list(M[[m]]), a)),
        regplot = do.call(E$regplot.rma, c(list(M[[m]]), a)),
        llplot = do.call(E$llplot, c(list(measure="GEN", yi=dat$yi, vi=dat$vi), a[setdiff(names(a), "measure")])),
        addpoly = { fa <- fixnames(lapply(cs$args$forest, conv_arg)); pa <- fixnames(lapply(cs$args$poly, conv_arg))
                    do.call(E$forest.rma, c(list(M[[m]]), fa)); do.call(E$addpoly.rma, c(list(M[[cs$args$polymodel]]), pa)) })
    }, warning=function(w) invokeRestart("muffleWarning"), message=function(w) invokeRestart("muffleMessage"))
    list(ok=TRUE, tr=E$.trace)
  }, error=function(e) list(ok=FALSE, err=conditionMessage(e)))
  while (dev.cur() > 1) dev.off()
  line <- if (r$ok) list(id=cs$id, ok=TRUE, trace=enc(r$tr)) else list(id=cs$id, ok=FALSE, err=r$err)
  writeLines(jsonlite::toJSON(line, auto_unbox=TRUE, null="null", digits=NA), out)
}
close(out)
