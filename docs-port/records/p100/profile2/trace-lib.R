# Trace harness of lane jl-w2-plot-data-thin (6 Dec 2026). Copy of ../jl-lastnames/trace-lib.R (the W3 harness) with TWO changes, both made before any run:
#  (1) an R expression / call / name value (plotmath labels) is written as list(.expr = <deparse text>) so that the comparison can tell it from a plain string;
#  (2) a traced primitive whose first argument is an object with a metafor S3 method of that primitive inside the traced environment (plot.<class>, points.<class>,
#      qqnorm.<class>, lines.<class>) calls that traced method and is not itself recorded. Without this, plot.rma.uni(qqplot = TRUE) -> qqnorm(x) and
#      plot(<profile part>) would leave the traced environment through R's S3 registry and their graphics calls would be lost.
# Everything else is unchanged: metafor's own plot functions are re-run in real R 5.3.4 with every graphics primitive recorded.
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(x) if (is.null(x)) NULL else unname(as.numeric(x))
conv <- function(v) {
  if (is.null(v)) return(NULL)
  if (is.function(v)) return("<function>")
  if (is.expression(v) || is.call(v) || is.name(v)) return(list(.expr = paste(deparse(v), collapse="")))
  if (is.list(v) && !is.data.frame(v)) return(lapply(v, conv))
  if (is.data.frame(v)) return(lapply(as.list(v), conv))
  if (inherits(v,"noquote")) v <- unclass(v)
  if (is.factor(v)) return(as.character(v))
  if (is.numeric(v)) return(ifelse(is.finite(v), v, NA_real_) |> unname() |> as.list() |> lapply(function(z) if (is.na(z)) { NULL } else z) |> (function(l) if (any(sapply(l, is.null))) as.list(unname(v)) |> lapply(function(z) if (is.nan(z)) "NaN" else if (is.na(z)) "NA" else if (z == Inf) "Inf" else if (z == -Inf) "-Inf" else z) else unlist(l))())
  if (is.logical(v)) return(unname(v))
  if (is.character(v)) return(unname(v))
  paste(deparse(v), collapse="")
}
FORM <- list(plot=c("x","y"), points=c("x","y"), lines=c("x","y"), segments=c("x0","y0","x1","y1"),
  text=c("x","y","labels"), polygon=c("x","y"), axis=c("side","at","labels"), abline=c("a","b"),
  arrows=c("x0","y0","x1","y1"), rect=c("xleft","ybottom","xright","ytop"), mtext=c("text","side","line"),
  title=c("main","sub","xlab","ylab"), legend=c("x","y","legend"), rug=c("x"), box=character(0), grid=c("nx","ny"),
  contour=c("x","y","z"), image=c("x","y","z"), hist=c("x"), curve=c("expr","from","to"), symbols=c("x","y"),
  layout=c("mat"), qqline=c("y"), qqnorm=c("y"), lowess=c("x","y"), density=c("x"))
mk_env <- function() {
  ns <- asNamespace("metafor"); E <- new.env(parent=parent.env(ns)); E$.trace <- list()
  for (nm in ls(ns, all.names=TRUE)) { o <- get(nm, envir=ns); if (is.function(o)) environment(o) <- E; assign(nm, o, envir=E) }
  for (fn in names(FORM)) local({ fn <- fn; fm <- FORM[[fn]]
    orig <- tryCatch(get(fn, envir=asNamespace("graphics")), error=function(e) get(fn, envir=asNamespace("stats")))
    E[[fn]] <- function(...) {
      if (fn %in% c("plot", "points", "qqnorm", "lines") && ...length() > 0 && is.object(..1) && !is.factor(..1)) {     # change (2)
        for (cl in class(..1)) { m <- paste0(fn, ".", cl); if (exists(m, envir=E, inherits=FALSE)) return(get(m, envir=E)(...)) }
      }
      a <- list(...); nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
      free <- setdiff(fm, nm); j <- 1
      for (i in seq_along(a)) if (nm[i] == "" && j <= length(free)) { nm[i] <- free[j]; j <- j + 1 }
      names(a) <- nm
      rec <- list(fn=fn, args=lapply(a, conv))
      rv <- orig(...)
      if (fn == "plot") rec$usr <- num(par("usr"))
      if (fn %in% c("hist","density")) rec$ret <- list(breaks=conv(rv$breaks), counts=conv(rv$counts), density=conv(rv$density), x=conv(if (fn=="density") rv$x else NULL), y=conv(if (fn=="density") rv$y else NULL), bw=conv(rv$bw))
      E$.trace[[length(E$.trace) + 1]] <- rec
      invisible(rv)
    }
    environment(E[[fn]]) <- environment()  # keeps orig, fm, fn, E via parent chain below
  })
  E
}
# run f (a function name inside the traced env) with args; returns list(ret=, trace=, usr=)
run_traced <- function(E, fname, ...) {
  E$.trace <- list(); pdf(NULL); on.exit(dev.off())
  f <- if (is.function(fname)) fname else get(fname, envir=E)
  ret <- f(...)
  list(ret=ret, trace=E$.trace, usr=num(par("usr")))
}
