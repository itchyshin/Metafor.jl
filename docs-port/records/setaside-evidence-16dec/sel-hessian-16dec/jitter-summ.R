# SPDX-License-Identifier: GPL-2.0-only
# R oracle of lane jl-w2-summary-sel-matreg-objects (6 Dec 2026): fit and summary objects, stored calls, confint of rma.mv and selmodel fits, and the
# matreg summary / confint / predict objects, component by component. REAL R, metafor 5.3-4. Design: SPEC.md, TOLERANCE.md, cases.R, keys.R.
# Run (this folder):  R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make-jl-w2-summary-sel-matreg-objects.R          -> oracle-*.json
#                     R_LIBS=... Rscript make-jl-w2-summary-sel-matreg-objects.R noise                                       -> oracle-jitter.json
# (jitter: +1e-12 on the first yi AND on ai[1] / x1i[1] of every data set that has them; +1e-12 on [1,2] and [2,1] of the matreg R matrices)
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80)
NOISE <- FALSE
source("make-spec.R")     # cases.R, keys.R, specout()
encn <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) "NA" else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
quietly <- function(expr) suppressWarnings(suppressMessages(expr))

## ---- fits: a call with symbols, evaluated in an environment holding DATA and its columns
FNAME <- c(uni = "rma.uni", ls = "rma.uni", mv = "rma.mv", mh = "rma.mh", peto = "rma.peto", glmm = "rma.glmm")
lang <- function(nm, v) {
  if (is.character(v) && length(v) == 1 && startsWith(v, "col:")) return(as.name(substring(v, 5)))
  if (identical(v, "DATA")) return(as.name("DATA"))
  if (nm %in% c("mods", "scale", "random")) return(if (length(v) == 1) str2lang(v) else as.call(c(list(as.name("list")), lapply(v, str2lang))))
  v
}
mkfit <- function(s, DS, FITS) {
  if (s$cls == "sel") {
    b <- FITS[[s$base]]; if (inherits(b, "error")) stop(b)
    e <- new.env(parent = globalenv()); assign(s$base, b, e)
    cl <- as.call(c(list(as.name("selmodel"), as.name(s$base)), s$a))
    return(eval(cl, e))
  }
  d <- DS[[s$ds]]; e <- new.env(parent = globalenv()); assign("DATA", d, e); for (n in names(d)) assign(n, d[[n]], e)
  meas <- s$a$measure
  pos <- switch(s$cls, uni = , ls = list(yi = quote(yi), vi = quote(vi)), mv = list(yi = quote(yi), V = quote(vi)),
                if (!is.null(meas) && meas %in% c("IRR", "IRD")) list(x1i = quote(x1i), t1i = quote(t1i), x2i = quote(x2i), t2i = quote(t2i)) else
                  list(ai = quote(ai), bi = quote(bi), ci = quote(ci), di = quote(di)))
  a <- s$a; for (n in names(a)) a[[n]] <- lang(n, a[[n]])
  eval(as.call(c(list(as.name(FNAME[[s$cls]])), pos, a)), e)
}
buildfits <- function(DS) { FITS <- list(); for (n in names(F)) FITS[[n]] <- tryCatch(quietly(mkfit(F[[n]], DS, FITS)), error = function(e) e); FITS }
mfit <- function(spec, MATS) {
  a <- list(R = MATS[[spec$R]])
  a$y <- if (is.character(spec$y) && grepl("~", spec$y)) as.formula(spec$y) else spec$y
  if (!is.null(spec$x)) a$x <- unlist(spec$x)
  if (!is.null(spec$n)) a$n <- spec$n
  if (!is.null(spec$V)) a$V <- MATS[[spec$V]]
  for (k in c("cov", "ztor", "nearpd", "level")) if (!is.null(spec[[k]])) a[[k]] <- spec[[k]]
  if (isTRUE(spec$means)) a$means <- MEANS
  do.call(matreg, a)
}
buildmfits <- function(MATS) lapply(MSPECS, function(s) tryCatch(quietly(mfit(s, MATS)), error = function(e) e))

## ---- canonical call text (SPEC.md)
fmtnum <- function(z) if (is.na(z)) "NA" else sprintf("%.15g", z)
canval <- function(v) {
  if (is.name(v)) return(as.character(v))
  if (is.call(v) && identical(v[[1]], as.name("~"))) return(gsub("[[:space:]]", "", paste(deparse(v, width.cutoff = 500L), collapse = "")))
  if (is.call(v) && identical(v[[1]], as.name("list"))) return(paste0("list(", paste(vapply(as.list(v)[-1], canval, ""), collapse = ","), ")"))
  if (is.call(v)) v <- eval(v, baseenv())
  if (is.null(v)) return("NULL")
  one <- function(z) if (is.character(z)) paste0("\"", z, "\"") else if (is.logical(z)) (if (is.na(z)) "NA" else if (z) "TRUE" else "FALSE") else fmtnum(z)
  if (length(v) == 1) one(v) else paste0("c(", paste(vapply(v, one, ""), collapse = ", "), ")")
}
cancall <- function(cl, sorted = FALSE) {
  a <- as.list(cl)[-1]; nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
  parts <- paste0(nm, " = ", vapply(a, canval, ""))
  if (sorted) parts <- parts[order(nm, method = "radix")]
  paste0(paste(deparse(cl[[1]]), collapse = ""), "(", paste(parts, collapse = ", "), ")")
}

## ---- components
pick <- function(o, keys) { o <- unclass(o); out <- list()
  for (k in keys) { v <- o[[k]]
    if (is.null(v)) next
    if (is.data.frame(v) || is.matrix(v)) out[[k]] <- encn(as.numeric(as.matrix(v))) else if (is.numeric(v) || is.logical(v)) out[[k]] <- encn(as.numeric(v)) }
  out }
cipart <- function(o) { o <- unclass(o)
  list(fixed = if (is.null(o$fixed)) NULL else encn(as.numeric(o$fixed)), random = if (is.null(o$random)) NULL else encn(as.numeric(o$random)),
       fixed_names = if (is.null(o$fixed)) NULL else as.list(rownames(o$fixed)), random_names = if (is.null(o$random)) NULL else as.list(rownames(o$random)),
       lb_sign = o$lb.sign, ub_sign = o$ub.sign, ci_null = o$ci.null) }
ciobj <- function(obj) {
  if (inherits(obj, "list.confint.rma")) { els <- Filter(function(z) is.list(z) && inherits(z, "confint.rma"), unclass(obj)); list(cls = "list.confint.rma", parts = unname(lapply(els, cipart))) }
  else list(cls = class(obj)[1], parts = list(cipart(obj)))
}
tomat <- function(v) do.call(rbind, lapply(v, function(r) as.numeric(unlist(r))))

runcase <- function(c, FITS, MFITS) {
  stage <- "fit"
  r <- tryCatch(quietly({
    fn <- c$fn; a <- c$args
    x <- if (fn %in% c("msum", "mci", "mpred")) MFITS[[c$fit]] else FITS[[c$fit]]
    if (inherits(x, "error")) stop(x)
    stage <- "call"
    if (fn == "rma") list(cls = as.list(class(x)), nums = pick(x, c(KEYS_REQ, KEYS_OPT)))
    else if (fn == "summary") { s <- summary(x); list(cls = as.list(class(s)), nums = pick(s, c(KEYS_REQ, KEYS_OPT))) }
    else if (fn == "call") list(call = cancall(x$call), call_sorted = cancall(x$call, TRUE), deparsed = paste(deparse(x$call, width.cutoff = 500L), collapse = " "))
    else if (fn %in% c("cmv", "csel")) ciobj(do.call(confint, c(list(x), a)))
    else if (fn == "msum") { s <- do.call(summary, c(list(x), a)); u <- unclass(s); nums <- pick(s, c(MKEYS_REQ, MKEYS_OPT))
      for (cn in names(u$tab)) nums[[paste0("tab.", cn)]] <- encn(u$tab[[cn]])
      if (!is.null(u$F)) nums$F1 <- encn(u$F[1])
      list(cls = as.list(class(s)), nums = nums, rownames = as.list(rownames(u$tab)), digits = as.list(unname(as.numeric(u$digits))), digits_names = as.list(names(u$digits))) }
    else if (fn == "mci") { o <- do.call(confint, c(list(x), a)); u <- unclass(o)
      list(cls = as.list(class(o)), nums = list(tab = encn(as.numeric(u$tab))), rownames = as.list(rownames(u$tab))) }
    else if (fn == "mpred") { if (!is.null(a$newmods)) a$newmods <- tomat(a$newmods); o <- do.call(predict, c(list(x), a)); u <- unclass(o)
      list(cls = as.list(class(o)), nums = pick(o, c(PKEYS_REQ, PKEYS_OPT)), slab = as.list(as.character(u$slab))) }
    else stop("unknown fn")
  }), error = function(e) e)
  if (inherits(r, "error")) list(error = conditionMessage(r), error_stage = stage) else list(value = r)
}

## ---- JITTER BLOCK (lane JD, 16 Dec 2026): agreed protocol, relative 1e-12 U(-1,1) on every non-integer input of the five failing cases
.A <- commandArgs(TRUE); SEED <- as.integer(.A[1]); REL <- as.numeric(.A[2]); OUTF <- .A[3]
jit <- function(x) x * (1 + REL * runif(length(x), -1, 1))
WANT <- c("summary/S_ex14_hn", "summary/S_hn_less", "summary/S_negexp", "summary/S_k3_hn", "summary/S_step4")
CASES <- CASES[names(CASES) %in% WANT]
F <- F[names(F) %in% c('U_hack','E_ex14','E_k3','S_ex14_hn','S_hn_less','S_negexp','S_k3_hn','S_step4')]; MSPECS <- list()
if (SEED > 0) { set.seed(SEED)
  for (ds in c("hack", "k3", "ex14")) { DS[[ds]] <- jit(DS[[ds]]); DS[[ds]] <- jit(DS[[ds]]) } }   # x, id, ai.. are integers
t0 <- proc.time()[["elapsed"]]
FITS <- buildfits(DS); MFITS <- buildmfits(MATS)
for (n in names(FITS)) if (inherits(FITS[[n]], "error")) cat("fit", n, "FAILED in R:", conditionMessage(FITS[[n]]), "\n")
for (n in names(MFITS)) if (inherits(MFITS[[n]], "error")) cat("matreg fit", n, "FAILED in R:", conditionMessage(MFITS[[n]]), "\n")
cat("fits built, seconds:", round(proc.time()[["elapsed"]] - t0), "\n")
cases <- lapply(unname(CASES), function(c) { s <- proc.time()[["elapsed"]]; r <- runcase(c, FITS, MFITS)
  el <- proc.time()[["elapsed"]] - s; if (el > 30) cat("slow case", c$id, round(el), "s\n"); c(c, r, list(seconds = el)) })
out <- c(list(meta = list(R = R.version.string, metafor = as.character(packageVersion("metafor")), date = as.character(Sys.Date()), jitter = NOISE)),
         specout(DS, MATS),
         list(fit_errors = lapply(Filter(function(z) inherits(z, "error"), c(FITS, MFITS)), conditionMessage), cases = cases))
writeLines(toJSON(out, auto_unbox = TRUE, digits = I(17), null = "null", na = "null"), OUTF)
cat("cases:", length(cases), " R errors:", sum(sapply(cases, function(c) !is.null(c$error))), " seconds:", round(proc.time()[["elapsed"]] - t0), "\n")
print(table(sapply(cases, `[[`, "fn"), sapply(cases, function(c) if (is.null(c$error)) "value" else paste0("error-", c$error_stage))))
