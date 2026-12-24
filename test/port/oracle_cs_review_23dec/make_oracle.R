suppressMessages({library(metafor); library(clubSandwich); library(jsonlite)})
args <- commandArgs(TRUE); seed <- args[1]
spec <- fromJSON(sprintf("spec_%s.json", seed), simplifyVector = FALSE)
g <- function(x) { x <- as.numeric(x); ifelse(is.na(x), NA_character_, sprintf("%.17g", x)) }
gl <- function(x) as.list(g(x))
mat <- function(m) list(dim = dim(m), data = gl(m))
flat <- function(r) {
  out <- list()
  for (nm in names(r)) {
    v <- r[[nm]]
    if (is.null(v) || is.function(v)) next
    if (is.data.frame(v)) { out[[nm]] <- list(chr = as.list(as.character(v[[1]]))); next }
    if (is.matrix(v) && is.numeric(v)) { out[[nm]] <- mat(v); next }
    if (is.numeric(v) || is.logical(v)) { out[[nm]] <- list(num = gl(v)); next }
    if (is.character(v)) { out[[nm]] <- list(chr = as.list(v)); next }
    if (is.list(v)) { out[[nm]] <- list(sub = flat(v)); next }
  }
  out
}
tomat <- function(a) if (is.list(a) && length(a) > 0 && is.list(a[[1]])) do.call(rbind, lapply(a, unlist)) else if (is.list(a)) unlist(a) else a
conv <- function(args) {
  out <- list()
  for (nm in names(args)) {
    a <- args[[nm]]
    if (nm == "btt" && is.list(a)) { out[[nm]] <- if (is.list(a[[1]])) lapply(a, unlist) else unlist(a); next }
    if (is.list(a)) a <- tomat(a)
    if (nm == "transf") a <- get(a)
    out[[nm]] <- a
  }
  out
}
trap <- function(expr) { ws <- character(); r <- withCallingHandlers(tryCatch(expr, error = function(e) e), warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") }); list(r = r, w = ws) }
fitres <- list(); results <- list()
for (f in spec$fits) {
  d <- as.data.frame(lapply(f$data, unlist)); d$cl2 <- ceiling(d$cl / 2)
  s <- f$spec
  mods <- if (is.null(s$mods)) NULL else as.formula(s$mods)
  wt <- if (s$w) d$w else NULL
  t0 <- trap({
    if (s$kind == "uni") {
      if (is.null(wt)) rma(yi, vi, mods = mods, data = d, tau2 = s$tau2) else rma(yi, vi, mods = mods, data = d, tau2 = s$tau2, weights = w)
    } else {
      rnd <- if (s$nested) ~ 1 | cl / esid else ~ 1 | cl
      sg <- if (s$nested) unlist(s$sigma2) else unlist(s$sigma2)[1]
      if (is.null(wt)) rma.mv(yi, vi, mods = mods, random = rnd, data = d, sigma2 = sg) else rma.mv(yi, vi, mods = mods, random = rnd, data = d, sigma2 = sg, W = w)
    }
  })
  res <- t0$r
  rec <- list(id = f$id)
  if (inherits(res, "error")) { rec$fit_error <- conditionMessage(res); fitres[[as.character(f$id)]] <- rec; next }
  rec$parms <- res$parms
  rob <- f$rob; clv <- if (isTRUE(rob$cluster_other)) d$cl2 else d$cl; rob$cluster_other <- NULL
  t1 <- trap(do.call(robust, c(list(res, cluster = clv, clubSandwich = TRUE), rob)))
  rec$rob_warnings <- as.list(t1$w)
  if (inherits(t1$r, "error")) rec$robust_error <- conditionMessage(t1$r)
  else { rb <- t1$r; rec$beta <- gl(rb$beta); rec$ddf <- gl(rb$ddf); rec$QM <- g(rb$QM); rec$QMp <- g(rb$QMp)
    rec$k <- rb$k }
  fitres[[as.character(f$id)]] <- rec
  if (!inherits(t1$r, "error")) {
    rb <- t1$r
    for (c in spec$cases) if (c$fit == f$id) {
      a <- conv(c$args)
      before <- rb$beta
      t2 <- trap(if (c$fun == "anova") do.call(anova, c(list(rb), a)) else do.call(predict, c(list(rb), a)))
      cr <- list(warnings = as.list(t2$w))
      if (inherits(t2$r, "error")) cr$error <- conditionMessage(t2$r)
      else {
        r <- t2$r
        cr$result <- if (inherits(r, "list.anova.rma")) lapply(r, function(z) list(sub = flat(z))) else flat(r)
        cr$print <- as.list(capture.output(print(r)))
      }
      results[[c$id]] <- cr
    }
  }
}
write_json(list(fits = fitres, results = results), sprintf("oracle_%s.json", seed), auto_unbox = TRUE, null = "null", na = "null", digits = NA)
cat("done", length(results), "\n")
