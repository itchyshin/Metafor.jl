# Oracle for anova() and predict() of robust(..., clubSandwich = TRUE) fits (metafor 5.3-4, clubSandwich 0.6.1).
# R recomputes the tests and degrees of freedom at every call: anova.rma.r (btt: clubSandwich::Wald_test with constrain_zero(btt);
# X: linear_contrast() per row plus Wald_test(constraints = X)) and predict.rma.r (linear_contrast() per row of X.new).
# Run (from this directory):
#   R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 R_LIBS_USER=... Rscript make_oracle.R
# Writes cases.tsv (one line per case) and oracle.tsv (17 significant digits,
# "NA" for NA, "s:" in front of text), used by test/port/runtests_cs_anova_predict.jl.
suppressMessages({library(metafor); library(clubSandwich)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4", as.character(packageVersion("clubSandwich")) == "0.6.1")
args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else "."
JIT <- if (length(args) >= 2) as.numeric(args[2]) else 0   # relative jitter on yi (used by the sensitivity runs only)
JPAT <- if (length(args) >= 3) as.numeric(args[3]) else 1   # which jitter pattern: yi * (1 + JIT * sin(JPAT * i + JPAT - 1))
jit <- function(n) 1 + JIT * sin(JPAT * seq_len(n) + JPAT - 1)
set.seed(20261223)

fmt <- function(v) {
  if (is.null(v)) return("NULL")
  if (length(v) == 0) return("")
  if (is.character(v) && length(v) == 1 && is.na(v)) return("NA")
  if (is.character(v)) return(paste0("s:", gsub("\n", "\\\\n", gsub("\t", " ", v))))
  if (is.logical(v)) v <- as.numeric(v)
  ifelse(is.na(v), "NA", ifelse(is.infinite(v), ifelse(v > 0, "Inf", "-Inf"), sprintf("%.17g", v)))
}
con <- file(file.path(outdir, "oracle.tsv"), "w")
emit <- function(id, field, v) cat(id, field, paste(fmt(if (is.matrix(v)) c(v) else v), collapse = "\t"), "\n", sep = "\t", file = con)

# ------------------------------------------------------------------ data and models
dat.b <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
dat.b$yi <- dat.b$yi * jit(nrow(dat.b))
dat.b$dec <- dat.b$year %/% 10
kon <- dat.konstantopoulos2011
kon$yi <- kon$yi * jit(nrow(kon))
kon$yearc <- kon$year - mean(kon$year)
kon$yearna <- kon$yearc; kon$yearna[c(3, 10)] <- NA
asn <- dat.assink2016
asn$yi <- asn$yi * jit(nrow(asn))
bk <- dat.berkey1998
bk$yi <- bk$yi * jit(nrow(bk))
Vbk <- bldiag(lapply(split(bk[, c("v1i", "v2i")], bk$trial), as.matrix))

models <- list(
  bcg_mv      = list(fit = quote(rma.mv(yi, vi, mods = ~ ablat + year, random = ~ 1 | trial, data = dat.b)), cl = list(trial = dat.b$trial, dec = dat.b$dec), p = 3, mods = 2),
  bcg_mv_int  = list(fit = quote(rma.mv(yi, vi, random = ~ 1 | trial, data = dat.b)), cl = list(trial = dat.b$trial, dec = dat.b$dec), p = 1, mods = 0),
  bcg_uni     = list(fit = quote(rma(yi, vi, mods = ~ ablat + year, data = dat.b)), cl = list(trial = dat.b$trial, dec = dat.b$dec), p = 3, mods = 2),
  bcg_uni_a   = list(fit = quote(rma(yi, vi, mods = ~ ablat, data = dat.b)), cl = list(alloc = dat.b$alloc, dec = dat.b$dec), p = 2, mods = 1),
  bcg_uni_fe  = list(fit = quote(rma(yi, vi, mods = ~ ablat, data = dat.b, method = "FE")), cl = list(dec = dat.b$dec), p = 2, mods = 1),
  bcg_uni_unw = list(fit = quote(rma(yi, vi, mods = ~ ablat + year, data = dat.b, weighted = FALSE)), cl = list(dec = dat.b$dec), p = 3, mods = 2),
  bcg_uni_kn  = list(fit = quote(rma(yi, vi, mods = ~ ablat, data = dat.b, test = "knha")), cl = list(dec = dat.b$dec), p = 2, mods = 1),
  bcg_uni_w   = list(fit = quote(rma(yi, vi, mods = ~ ablat, data = dat.b, weights = 1 / vi)), cl = list(dec = dat.b$dec), p = 2, mods = 1),
  bcg_uni_int = list(fit = quote(rma(yi, vi, data = dat.b)), cl = list(dec = dat.b$dec), p = 1, mods = 0),
  kon_mv      = list(fit = quote(rma.mv(yi, vi, random = ~ 1 | district / school, data = kon)), cl = list(district = kon$district), p = 1, mods = 0),
  kon_mv_mod  = list(fit = quote(rma.mv(yi, vi, mods = ~ yearc, random = ~ 1 | district / school, data = kon)), cl = list(district = kon$district), p = 2, mods = 1),
  kon_mv_W    = list(fit = quote(rma.mv(yi, vi, mods = ~ yearc, W = 1 / vi, random = ~ 1 | district / school, data = kon)), cl = list(district = kon$district), p = 2, mods = 1),
  kon_mv_na   = list(fit = quote(rma.mv(yi, vi, mods = ~ yearna, random = ~ 1 | district / school, data = kon)), cl = list(district = kon$district), p = 2, mods = 1),
  kon_uni     = list(fit = quote(rma(yi, vi, mods = ~ yearc, data = kon)), cl = list(district = kon$district), p = 2, mods = 1),
  asn_mv      = list(fit = quote(rma.mv(yi, vi, mods = ~ deltype, random = ~ 1 | study / esid, data = asn)), cl = list(study = asn$study), p = 3, mods = 2),
  asn_mv_yr   = list(fit = quote(rma.mv(yi, vi, mods = ~ year, random = ~ 1 | study / esid, data = asn)), cl = list(study = asn$study), p = 2, mods = 1),
  bk_mv       = list(fit = quote(rma.mv(yi, Vbk, mods = ~ outcome - 1, random = ~ outcome | trial, struct = "UN", data = bk)), cl = list(trial = bk$trial), p = 2, mods = 2)
)
# new moderator values (without the intercept unless the model has none)
newm <- list(bcg_mv = "10,1970|50,1940|33,1950", bcg_mv_int = NULL, bcg_uni = "10,1970|50,1940|33,1950", bcg_uni_a = "10,30,50", bcg_uni_fe = "10,30,50",
             bcg_uni_unw = "10,1970|50,1940", bcg_uni_kn = "10,30,50", bcg_uni_w = "10,30,50", bcg_uni_int = NULL, kon_mv = NULL,
             kon_mv_mod = "-10,0,20", kon_mv_W = "-10,0,20", kon_mv_na = "-10,0,20", kon_uni = "-10,0,20",
             asn_mv = "0,0|1,0|0,1", asn_mv_yr = "-3,0,3", bk_mv = "1,0|0,1|0.5,0.5")
fits <- list()
for (m in names(models)) fits[[m]] <- suppressWarnings(eval(models[[m]]$fit))

# ------------------------------------------------------------------ robust() configurations
cfgs <- list(
  R1 = list(),
  R2 = list(vcov = "CR0", coef_test = "z", wald_test = "chi-sq"),
  R3 = list(vcov = "CR1", coef_test = "naive-t", wald_test = "Naive-F"),
  R4 = list(vcov = "CR1p", coef_test = "naive-tp", wald_test = "Naive-Fp"),
  R5 = list(vcov = "CR1S", coef_test = "Satterthwaite", wald_test = "HTA"),
  R6 = list(vcov = "CR2", coef_test = "Satterthwaite", conf_test = "z", wald_test = "HTB"),
  R7 = list(vcov = "CR3", coef_test = "Satterthwaite", wald_test = "EDF"),
  R8 = list(vcov = "CR2", coef_test = "saddlepoint", wald_test = "EDT")
)
ostr <- function(o) if (length(o) == 0) "" else paste(names(o), unlist(o), sep = "=", collapse = ";")

# ------------------------------------------------------------------ calls
pv <- function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])
pm <- function(s) { r <- strsplit(strsplit(s, "|", fixed = TRUE)[[1]], ",", fixed = TRUE); if (length(r) == 1 && length(r[[1]]) > 0 && !grepl("|", s, fixed = TRUE)) pv(s) else do.call(rbind, lapply(r, as.numeric)) }
parse_args <- function(s) { if (s == "") return(list()); kv <- strsplit(strsplit(s, ";", fixed = TRUE)[[1]], "=", fixed = TRUE); setNames(lapply(kv, `[`, 2), sapply(kv, `[`, 1)) }

# the call is evaluated as anova(x, ...) / predict(x, ...) with x a symbol (do.call() would put the whole fit into match.call())
call_in <- function(fn, ar) {
  ev <- new.env(parent = globalenv()); ev$x <- ar[[1]]
  rest <- ar[-1]
  for (nm in names(rest)) assign(paste0("arg_", nm), rest[[nm]], envir = ev)
  syms <- setNames(lapply(names(rest), function(nm) as.name(paste0("arg_", nm))), names(rest))
  eval(as.call(c(list(as.name(fn), quote(x)), syms)), ev)
}
do_call <- function(x, call, a) {
  if (call == "anova") {
    ar <- list(x)
    if (!is.null(a[["btt"]])) ar$btt <- pv(a[["btt"]])
    if (!is.null(a[["bttlist"]])) ar$btt <- lapply(strsplit(a[["bttlist"]], "|", fixed = TRUE)[[1]], pv)
    if (!is.null(a[["bttname"]])) ar$btt <- a[["bttname"]]
    if (!is.null(a[["X"]])) ar$X <- pm(a[["X"]])
    if (!is.null(a[["rhs"]])) ar$rhs <- pv(a[["rhs"]])
    if (!is.null(a[["adjust"]])) ar$adjust <- if (a[["adjust"]] %in% c("TRUE", "FALSE")) as.logical(a[["adjust"]]) else a[["adjust"]]
    return(call_in("anova", ar))
  }
  ar <- list(x)
  if (!is.null(a[["newmods"]])) ar$newmods <- pm(a[["newmods"]])
  if (!is.null(a[["intercept"]])) ar$intercept <- as.logical(a[["intercept"]])
  if (!is.null(a[["addx"]])) ar$addx <- as.logical(a[["addx"]])
  if (!is.null(a[["level"]])) ar$level <- as.numeric(a[["level"]])
  if (!is.null(a[["adjust"]])) ar$adjust <- as.logical(a[["adjust"]])
  if (!is.null(a[["transf"]])) ar$transf <- get(a[["transf"]])
  if (!is.null(a[["vcov"]])) ar$vcov <- as.logical(a[["vcov"]])
  if (!is.null(a[["predtype"]])) ar$predtype <- a[["predtype"]]
  if (!is.null(a[["newvi"]])) ar$newvi <- pv(a[["newvi"]])
  if (!is.null(a[["hetvar"]])) ar$hetvar <- pv(a[["hetvar"]])
  if (!is.null(a[["prob"]])) ar$prob <- a[["prob"]]
  call_in("predict", ar)
}

extract <- function(res, call) {
  out <- list()
  one <- function(pre, a) {
    if (call == "anova") {
      for (f in c("QM", "QMdf", "QMp", "Xb", "se", "zval", "pval", "ddf", "btt", "m", "k", "p")) if (!is.null(a[[f]])) out[[paste0(pre, f)]] <<- a[[f]]
      out[[paste0(pre, "type")]] <<- a$type
      if (!is.null(a$hyp)) out[[paste0(pre, "hyp")]] <<- as.character(a$hyp[, 1])
      out[[paste0(pre, "test")]] <<- a$test
    } else {
      pr <- if (is.list(a) && !is.null(a$vcov) && is.null(a$pred)) a$pred else a
      if (!is.null(a$vcov) && !is.null(a$pred) && is.list(a$pred)) { pr <- a$pred; out[[paste0(pre, "vcov")]] <<- a$vcov }
      for (f in c("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub", "cr.lb", "cr.ub", "pi.se", "ddf", "pi.ddf", "prob")) if (!is.null(pr[[f]])) out[[paste0(pre, f)]] <<- c(pr[[f]])
      if (!is.null(pr$X)) out[[paste0(pre, "X")]] <<- pr$X
      out[[paste0(pre, "pi.dist")]] <<- pr$pi.dist
      out[[paste0(pre, "slab")]] <<- as.character(pr$slab)
    }
  }
  if (inherits(res, "list.anova.rma")) { for (i in seq_along(res)) one(paste0("L", i, "."), res[[i]]) } else one("", res)
  out
}

cases <- list()
addc <- function(m, clname, cf, call, a) cases[[length(cases) + 1]] <<- list(model = m, cl = clname, cfg = cf, call = call, args = a)
ar <- function(...) { l <- list(...); if (length(l) == 0) "" else paste(names(l), unlist(l), sep = "=", collapse = ";") }
for (m in names(models)) {
  M <- models[[m]]; p <- M$p; nm <- newm[[m]]
  for (clname in names(M$cl)) {
    for (cf in names(cfgs)) {
      full <- (cf == "R1")
      # ----- anova
      addc(m, clname, cf, "anova", ar())
      if (full || p > 1) addc(m, clname, cf, "anova", ar(btt = p))
      if (full) {
        if (p >= 2) addc(m, clname, cf, "anova", ar(btt = 2))
        if (p >= 3) { addc(m, clname, cf, "anova", ar(btt = "2,3")); addc(m, clname, cf, "anova", ar(btt = "1,2,3")) }
        if (p >= 2) addc(m, clname, cf, "anova", ar(btt = p, rhs = 0.1))
        if (p >= 2) addc(m, clname, cf, "anova", ar(bttlist = paste0("1|", p), adjust = "holm"))
        e1 <- rep(0, p); e1[p] <- 1
        addc(m, clname, cf, "anova", ar(X = paste(e1, collapse = ",")))
        addc(m, clname, cf, "anova", ar(X = paste(e1, collapse = ","), rhs = 0.5))
        if (p >= 2) { addc(m, clname, cf, "anova", ar(X = paste(c(paste(rep(0, p), collapse = ","), paste(c(0, rep(1, p - 1)), collapse = ",")), collapse = "|"))) }
        if (p >= 2) addc(m, clname, cf, "anova", ar(X = paste(c(paste(c(0, 1, rep(0, p - 2)), collapse = ","), paste(c(0, 1, rep(1, p - 2)), collapse = ",")), collapse = "|")))
        if (p >= 2) addc(m, clname, cf, "anova", ar(X = paste(c(paste(c(1, rep(0, p - 1)), collapse = ","), paste(c(0, 1, rep(0, p - 2)), collapse = ","), paste(rep(1, p), collapse = ",")), collapse = "|"), adjust = "TRUE"))
        if (p >= 2) addc(m, clname, cf, "anova", ar(X = paste(c(paste(c(0, 1, rep(0, p - 2)), collapse = ","), paste(c(0, 2, rep(0, p - 2)), collapse = ",")), collapse = "|")))
        if (p >= 2) addc(m, clname, cf, "anova", ar(X = paste(c(1, rep(0, p - 2))[seq_len(p - 1)], collapse = ",")))
      } else if (p >= 2) {
        addc(m, clname, cf, "anova", ar(X = paste(c(paste(c(0, 1, rep(0, p - 2)), collapse = ","), paste(c(1, rep(0, p - 1)), collapse = ",")), collapse = "|")))
      }
      # ----- predict
      addc(m, clname, cf, "predict", ar())
      if (!is.null(nm)) {
        addc(m, clname, cf, "predict", ar(newmods = nm))
        addc(m, clname, cf, "predict", ar(newmods = nm, predtype = "riley"))
        if (full) {
          one <- strsplit(nm, "|", fixed = TRUE)[[1]][1]
          addc(m, clname, cf, "predict", ar(newmods = one))
          if (p > 1) addc(m, clname, cf, "predict", ar(newmods = nm, intercept = "FALSE"))
          addc(m, clname, cf, "predict", ar(newmods = nm, addx = "TRUE", level = 90))
          addc(m, clname, cf, "predict", ar(newmods = nm, adjust = "TRUE", vcov = "TRUE"))
          addc(m, clname, cf, "predict", ar(newmods = nm, predtype = "t"))
          addc(m, clname, cf, "predict", ar(newmods = nm, predtype = "simple"))
          addc(m, clname, cf, "predict", ar(newmods = nm, predtype = "t5", newvi = 0.01))
          addc(m, clname, cf, "predict", ar(newmods = nm, transf = "exp"))
          addc(m, clname, cf, "predict", ar(newmods = nm, prob = "'<0'"))
        }
      } else if (full) {
        addc(m, clname, cf, "predict", ar(newmods = "1"))
        addc(m, clname, cf, "predict", ar(level = 90, predtype = "riley"))
        addc(m, clname, cf, "predict", ar(transf = "exp", vcov = "TRUE"))
      }
      if (full && !is.null(nm)) addc(m, clname, cf, "predict", ar(level = 80))
    }
  }
}

# ------------------------------------------------------------------ run
cfile <- file(file.path(outdir, "cases.tsv"), "w")
rob_cache <- list()
for (i in seq_along(cases)) {
  cs <- cases[[i]]
  id <- sprintf("c%04d", i)
  cat(id, cs$model, cs$cl, cs$cfg, cs$call, cs$args, "\n", sep = "\t", file = cfile)
  key <- paste(cs$model, cs$cl, cs$cfg)
  if (is.null(rob_cache[[key]])) {
    w <- character()
    ev <- new.env(parent = globalenv()); ev$x <- fits[[cs$model]]; ev$clv <- models[[cs$model]]$cl[[cs$cl]]
    r <- withCallingHandlers(tryCatch(eval(as.call(c(list(quote(robust), quote(x), cluster = quote(clv), clubSandwich = TRUE), cfgs[[cs$cfg]])), ev),
                                      error = function(e) structure(list(msg = conditionMessage(e)), class = "caseerr")),
                             warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
    rob_cache[[key]] <- list(r = r, w = w)
    emit(paste0("robust:", key), "warnings", w)
    emit(paste0("robust:", key), "error", if (inherits(r, "caseerr")) r$msg else NA_character_)
  }
  rc <- rob_cache[[key]]
  if (inherits(rc$r, "caseerr")) { emit(id, "skipped", "robust error"); next }
  w <- character()
  a <- parse_args(cs$args)
  if (!is.null(a[["prob"]])) a[["prob"]] <- gsub("'", "", a[["prob"]])
  res <- withCallingHandlers(tryCatch(do_call(rc$r, cs$call, a), error = function(e) structure(list(msg = conditionMessage(e)), class = "caseerr")),
                             warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  emit(id, "warnings", w)
  if (inherits(res, "caseerr")) { emit(id, "error", res$msg); next }
  emit(id, "error", NA_character_)
  ex <- extract(res, cs$call)
  for (f in names(ex)) emit(id, f, ex[[f]])
  txt <- tryCatch(capture.output(print(res)), error = function(e) paste("print error:", conditionMessage(e)))
  emit(id, "print", paste(txt, collapse = "\n"))
}
close(cfile); close(con)
cat("cases:", length(cases), "\n")
