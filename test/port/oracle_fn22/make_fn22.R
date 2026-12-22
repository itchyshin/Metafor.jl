# Generator of the oracle files of runtests_fn22_formula.jl (metafor 5.3-4, R 4.6.0, macOS arm64; simulated data only).
# Run from the repository root:  ORACLE_DIR=test/port/oracle_fn22 ITEM=item1 Rscript test/port/oracle_fn22/make_fn22.R
# Reads <ITEM>_cases.tsv (id, data variant, formula, newmods, optional na.action for predict()) and writes <ITEM>_R.tsv: status, k, p, coefficient names,
# beta, se, logLik and the predictions as hexadecimal doubles, then the error message or the first warning.
suppressMessages(library(metafor))
d0 <- read.csv(file.path(Sys.getenv("ORACLE_DIR", "."), "data.csv"), stringsAsFactors=FALSE)
mkdata <- function(var) {
  d <- d0
  if (var == "unused") d$cat <- factor(d$cat, levels=c("a","b","c","d","e"))
  if (var == "reflev") d$cat <- factor(d$cat, levels=c("d","c","b","a"))
  if (var == "ordfac") d$cat <- factor(d$cat, levels=c("a","b","c","d"), ordered=TRUE)
  if (var == "onefac") d$one <- factor(d$one)
  if (var == "onefac_cat") { d$cat <- factor(ifelse(is.na(d$cat), NA, "a"), levels=c("a","b","c","d")) }
  if (var == "perm") d <- d[, rev(names(d))]
  if (var == "allna") d$allna <- NA_real_
  if (var == "constant") d$constant <- 2
  if (var == "strnum") d$n <- as.character(((seq_len(nrow(d)) - 1) %% 4) + 1)
  if (var == "reldata") d$cat <- factor(d$cat, levels=c("c","a","b","d"))
  if (var == "pi") d$pi <- seq(0.5, 3, length.out=nrow(d))
  if (var == "allna") d$allna <- NA_real_
  if (var == "intcol") d$n <- as.integer(((seq_len(nrow(d)) - 1) %% 4) + 1)
  d
}
hx <- function(v) paste(ifelse(is.na(v), "NA", sprintf("%a", v)), collapse=",")
mknew <- function(sp) {
  p <- strsplit(sp, "|", fixed=TRUE)[[1]]; if (length(p) < 3) p <- c(p, rep("", 3-length(p)))
  nms <- if (nzchar(p[1])) strsplit(p[1], ",(?! )", perl=TRUE)[[1]] else NULL
  conv <- function(s) { v <- as.numeric(s); v }
  if (p[2] == "vec") { v <- conv(strsplit(p[3], ",")[[1]]); if (!is.null(nms)) names(v) <- nms; v }
  else { rows <- strsplit(p[3], ";")[[1]]; m <- do.call(rbind, lapply(rows, function(r) conv(strsplit(r, ",")[[1]]))); if (!is.null(nms)) colnames(m) <- nms; m }
}
item <- Sys.getenv("ITEM")
cs <- readLines(file.path(Sys.getenv("ORACLE_DIR", "."), paste0(item, "_cases.tsv")))
out <- character()
for (ln in cs) {
  f <- strsplit(ln, "\t", fixed=TRUE)[[1]]; if (length(f) < 5) f <- c(f, rep("", 5-length(f)))
  id <- f[1]; var <- f[2]; fm <- f[3]; sp <- f[4]
  options(na.action="na.omit")        # an error inside rma() leaves na.action at "na.pass" for the cases that follow
  d <- mkdata(var); w <- character()
  res <- tryCatch(withCallingHandlers({
    fit <- rma(yi, vi, mods=as.formula(fm), data=d, method="REML")
    r <- list(status="ok", k=fit$k, p=fit$p, names=paste(rownames(fit$beta), collapse="|"), beta=hx(as.vector(fit$beta)), se=hx(fit$se), ll=hx(as.numeric(logLik(fit))), pred="", msg="")
    if (nzchar(sp)) {
      if (nzchar(f[5])) options(na.action=f[5])      # 5th column: na.action under which predict() runs
      pr <- tryCatch(withCallingHandlers({ q <- predict(fit, newmods=mknew(sp)); hx(c(rbind(q$pred, q$se, q$ci.lb, q$ci.ub, q$pi.lb, q$pi.ub))) },
                       warning=function(e) {w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")}),
                     error=function(e) paste0("ERR:", gsub("[\t\n]", " ", conditionMessage(e))))
      r$pred <- pr
    }
    r }, warning=function(e) {w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")}),
    error=function(e) list(status="err", k="", p="", names="", beta="", se="", ll="", pred="", msg=gsub("[\t\n]", " ", conditionMessage(e))))
  out <- c(out, paste(id, res$status, res$k, res$p, res$names, res$beta, res$se, res$ll, res$pred, gsub("[\t\n]", " ", paste(c(res$msg, if (length(w)) paste0("W:", w[1])), collapse=" ")), sep="\t"))
}
writeLines(out, file.path(Sys.getenv("ORACLE_DIR", "."), paste0(item, "_R.tsv")))
