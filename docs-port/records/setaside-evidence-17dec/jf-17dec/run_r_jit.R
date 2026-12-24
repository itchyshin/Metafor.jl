# SPDX-License-Identifier: GPL-2.0-only
# R oracle for the lane jl-update-simulate-allclasses: runs every case of spec.json with real R and metafor 5.3-4.
#   R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript run_r.R                 -> out-r.json
#   JITTER=1 R_LIBS=... Rscript run_r.R                                              -> out-r-jitter.json   (1e-12 added to the first yi / count of each data set)
# Rules: TOLERANCE.md (written before the first run).
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
# JF 17 Dec 2026: R1 jitter copy of run_r.R (new file; run_r.R unchanged). SEED (1..20) and REL (1e-12) from the environment: every
# non-integer numeric column of every data set is multiplied by (1 + REL * runif(n, -1, 1)); seed 0 = no change (reproduces out-r.json).
# IDS: file with the case ids to run (one per line); OUT: output file.
JITTER <- FALSE
SEED <- as.integer(Sys.getenv("SEED")); REL <- as.numeric(Sys.getenv("REL")); IDS <- readLines(Sys.getenv("IDS")); OUTF <- Sys.getenv("OUT")
spec <- fromJSON("spec.json", simplifyVector = FALSE)
tov <- function(v) if (is.list(v)) unlist(lapply(v, function(z) if (is.null(z)) NA else z)) else v
E <- new.env()
for (nm in names(spec$datasets)) {
  cols <- spec$datasets[[nm]]$cols
  d <- as.data.frame(lapply(cols, tov), stringsAsFactors = FALSE)
  if (SEED > 0) {
    set.seed(SEED + 1000L * match(nm, names(spec$datasets)))
    for (cn in names(d)) if (is.numeric(d[[cn]]) && any(d[[cn]] != round(d[[cn]]), na.rm = TRUE)) d[[cn]] <- d[[cn]] * (1 + REL * runif(length(d[[cn]]), -1, 1))
  }
  assign(paste0("d_", nm), d, envir = E)
}
FITS <- setNames(spec$fits, sapply(spec$fits, `[[`, "name"))
rv <- function(v) { v <- tov(v); if (is.character(v) && length(v) == 1 && startsWith(v, "~")) v else paste(deparse(v, control = c("keepNA", "digits17")), collapse = "") }
argtxt <- function(a) if (length(a) == 0) character(0) else mapply(function(n, v) paste0(n, " = ", rv(v)), names(a), a)
fitcode <- function(f) {
  fnr <- if (f$fn %in% c("rma.uni", "rma.ls")) "rma" else f$fn
  cols <- f$cols; pos <- character(0)
  if (f$fn %in% c("rma.uni", "rma.ls")) { pos <- c(cols$yi, cols$vi); cols$yi <- NULL; cols$vi <- NULL }
  if (f$fn == "rma.mv") { pos <- c(cols$yi, cols$V); cols$yi <- NULL; cols$V <- NULL }
  named <- if (length(cols)) mapply(function(n, v) paste0(n, " = ", v), names(cols), cols) else character(0)
  sprintf("%s(%s)", fnr, paste(c(pos, named, argtxt(f$args), paste0("data = d_", f$ds)), collapse = ", "))
}
updcode <- function(u, evaluate) {
  cols <- u$cols; named <- if (length(cols)) mapply(function(n, v) paste0(n, " = ", v), names(cols), cols) else character(0)
  fo <- if (!is.null(u$formula)) u$formula else character(0)
  sprintf("update(fit, %s)", paste(c(fo, named, argtxt(u$args), if (!u$evaluate) "evaluate = FALSE"), collapse = ", "))
}
setna <- function(a) options(na.action = a)
errmsg <- function(e) conditionMessage(e)
n_ <- function(x) list(k = "n", v = I(as.numeric(x)))
s_ <- function(x) list(k = "s", v = I(as.character(x)))
FLD <- c("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "tau2", "sigma2", "rho", "QE", "QEp", "QM", "QMp", "I2", "H2", "k", "k.f", "p", "CO", "COp", "MH", "MHp", "BD", "BDp",
         "TA", "TAp", "QE.Wld", "QEp.Wld", "QE.LRT", "QEp.LRT", "alpha", "se.alpha", "QS", "QSp")
summ <- function(x) {
  it <- list(class = s_(class(x)))
  for (f in FLD) { v <- x[[f]]; if (!is.null(v) && (is.numeric(v) || is.logical(v))) it[[paste0("r.", f)]] <- n_(v) }
  if (is.matrix(x$X)) { it[["X.dim"]] <- n_(dim(x$X)); it[["X"]] <- n_(x$X) }
  it[["slab"]] <- s_(as.character(x$slab))
  fo <- tryCatch(formula(x), error = function(e) e)
  fm <- if (inherits(fo, "error")) paste("ERROR:", conditionMessage(fo)) else if (is.null(fo)) "NULL" else paste(deparse(fo), collapse = "")
  it[["formula"]] <- s_(fm)
  it
}
callitems <- function(cl) {
  it <- list()
  for (a in setdiff(names(cl)[-1], "data")) {
    v <- cl[[a]]
    key <- paste0("call.arg.", a)
    if (is.name(v)) it[[key]] <- s_(paste0("col:", as.character(v)))
    else if (is.call(v) && identical(v[[1]], as.name("~"))) it[[key]] <- s_(paste(deparse(v), collapse = ""))
    else { z <- eval(v, E); it[[key]] <- if (is.character(z)) s_(z) else n_(z) }
  }
  it
}
mmitems <- function(M, asdf) {
  if (is.null(M)) return(list(isnull = n_(1)))
  if (is.data.frame(M)) { nm <- names(M); vals <- unlist(lapply(M, as.numeric)); d <- c(nrow(M), ncol(M)) } else { nm <- colnames(M); vals <- as.numeric(M); d <- dim(M) }
  # amendment before the first port run (logged in REPORT.md): the port's model_matrix() returns a bare Matrix without dimnames, so the column names are an item only for asdf = TRUE
  it <- list(dim = n_(d), X = n_(vals)); if (isTRUE(asdf)) it$colnames <- s_(if (is.null(nm)) character(0) else nm); it
}
runcase <- function(cs) {
  out <- list(id = cs$id, error = NULL, items = list())
  tryCatch(suppressWarnings(suppressMessages({
    setna("na.omit")
    if (cs$op == "rng") {
      set.seed(tov(cs$seed)); out$items$x <- n_(rnorm(cs$n))
    } else {
      fit <- FITS_BUILT[[cs$fit]]
      if (inherits(fit, "error")) stop(conditionMessage(fit))
      assign("fit", fit, envir = E)
      if (cs$op == "mm") {
        setna(cs$na); M <- model.matrix(fit, asdf = isTRUE(cs$asdf)); setna("na.omit")
        if (inherits(fit, "rma.ls")) {
          for (nm in names(M)) for (kk in names(mmitems(M[[nm]], cs$asdf))) out$items[[paste0(nm, ".", kk)]] <- mmitems(M[[nm]], cs$asdf)[[kk]]
        } else out$items <- mmitems(M, cs$asdf)
      } else if (cs$op == "fm") {
        f <- formula(fit, type = cs$type)
        out$items$formula <- s_(if (is.null(f)) "NULL" else paste(deparse(f), collapse = ""))
      } else if (cs$op == "upd") {
        setna(cs$na)
        res <- eval(parse(text = updcode(cs$upd, cs$upd$evaluate)), E)
        setna("na.omit")
        out$items <- if (isTRUE(cs$upd$evaluate)) summ(res) else callitems(res)
      } else if (cs$op == "sim") {
        setna(cs$na)
        set.seed(if (is.null(cs$preseed)) 1 else cs$preseed)
        a <- list(fit, nsim = cs$nsim)
        if (!is.null(cs$seed)) a$seed <- cs$seed
        if (!is.null(cs$olim)) a$olim <- tov(cs$olim)
        if (isTRUE(cs$withvb)) a$withvb <- TRUE
        r <- do.call(simulate, a)
        post <- rnorm(2); setna("na.omit")
        out$items <- list(dim = n_(dim(r)), rownames = s_(rownames(r)), colnames = s_(colnames(r)), values = n_(unlist(lapply(r, as.numeric))))
        if (!is.null(cs$seed)) out$items$seed <- n_(as.numeric(attr(r, "seed")))
        out$items$post <- n_(post)
      }
    }
  })), error = function(e) { out$error <<- errmsg(e); out$items <<- list() })
  setna("na.omit")
  out
}
## fits, built once
FITS_BUILT <- list()
for (nm in names(FITS)) {
  f <- FITS[[nm]]
  setna(if (is.null(f$fitna)) "na.omit" else f$fitna)
  FITS_BUILT[[nm]] <- tryCatch(suppressWarnings(suppressMessages(eval(parse(text = fitcode(f)), E))), error = function(e) structure(list(message = conditionMessage(e)), class = c("error", "condition")))
  setna("na.omit")
  cat(sprintf("%-16s %s  %s\n", nm, if (inherits(FITS_BUILT[[nm]], "error")) paste("FAILED:", conditionMessage(FITS_BUILT[[nm]])) else "ok", fitcode(f)))
}
t0 <- proc.time()[3]
spec$cases <- Filter(function(cs) cs$id %in% IDS, spec$cases)
res <- lapply(spec$cases, runcase)
cat(sprintf("%d cases, %d R errors, %.0f s\n", length(res), sum(sapply(res, function(r) !is.null(r$error))), proc.time()[3] - t0))
out <- list(meta = list(R = R.version.string, metafor = as.character(packageVersion("metafor")), jitter = JITTER), fits = lapply(FITS_BUILT, function(f) if (inherits(f, "error")) list(error = conditionMessage(f)) else list(ok = TRUE, class = class(f))),
            codes = lapply(FITS, fitcode), cases = res)
writeLines(toJSON(out, auto_unbox = TRUE, digits = I(17), na = "string", null = "null"), OUTF)
