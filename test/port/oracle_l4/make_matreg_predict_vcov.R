# Oracle for L4 fault 3 (16 Dec 2026): predict.matreg(vcov = TRUE) returns list(pred = <predict.matreg>, vcov = <vcovmat>),
# and how R prints it. metafor 5.3-4. Simulated inputs only.
# Run: R_LIBS_SITE= R_LIBS=<lib with metafor 5.3-4> Rscript make_matreg_predict_vcov.R   (writes matreg_predict_vcov.json beside this file)
suppressPackageStartupMessages(library(metafor)); library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
options(digits = 7, width = 80)
cmat <- matrix(c(1, 0.4, 0.3, 0.4, 1, 0.2, 0.3, 0.2, 1), 3, 3)
cmatn <- cmat; dimnames(cmatn) <- list(c("y", "x1", "x2"), c("y", "x1", "x2"))
Vc <- diag(c(0.01, 0.012, 0.015))
num <- function(v) as.numeric(v)
mat <- function(m) lapply(seq_len(nrow(m)), function(i) num(m[i, ]))
fits <- list(
  cor_n   = matreg(1, 2:3, R = cmat, n = 50),
  cor_nn  = matreg(1, 2:3, R = cmatn, n = 50),
  cor_V   = matreg(1, 2:3, R = cmat, V = Vc))
cases <- list(
  list(id = "mat2",     fit = "cor_n",  newmods = mat(cbind(c(0.5, 1), c(0, 1))), kw = list()),
  list(id = "mat2_adj", fit = "cor_n",  newmods = mat(cbind(c(0.5, 1), c(0, 1))), kw = list(adjust = TRUE, level = 90)),
  list(id = "vec",      fit = "cor_n",  newmods = c(0.5, 1), kw = list()),
  list(id = "named",    fit = "cor_nn", newmods = mat(cbind(c(0.5, 1, 2), c(0, 1, -1))), kw = list(rownames = c("a", "b", "c"))),
  list(id = "V_mat",    fit = "cor_V",  newmods = mat(cbind(c(0.5, 1), c(0, 1))), kw = list()),
  list(id = "transf",   fit = "cor_n",  newmods = mat(cbind(c(0.5, 1), c(0, 1))), kw = list(transf = "exp")))
cap <- function(expr) paste(capture.output(expr), collapse = "\n")
res <- lapply(cases, function(cs) {
  nm <- do.call(rbind, lapply(cs$newmods, num)); if (is.list(cs$newmods)) nm <- do.call(rbind, cs$newmods) else nm <- cs$newmods
  kw <- cs$kw
  if (!is.null(kw$transf)) kw$transf <- exp
  if (!is.null(kw$rownames)) { rownames(nm) <- kw$rownames; kw$rownames <- NULL }
  p <- do.call(predict, c(list(fits[[cs$fit]], newmods = nm, vcov = TRUE), kw))
  o <- list(id = cs$id, is_list = !inherits(p, "list.rma"), names = names(p), class = class(p), print = cap(print(p)))
  if (!inherits(p, "list.rma")) {
    o$pred <- num(p$pred$pred); o$se <- num(p$pred$se); o$ci_lb <- num(p$pred$ci.lb); o$ci_ub <- num(p$pred$ci.ub)
    o$vcov <- mat(p$vcov); o$vcov_names <- rownames(p$vcov); o$vcov_class <- class(p$vcov); o$pred_class <- class(p$pred)
  } else {
    o$pred <- num(p$pred); o$se <- num(p$se); o$ci_lb <- num(p$ci.lb); o$ci_ub <- num(p$ci.ub)
  }
  o })
out <- list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string),
            inputs = list(cmat = mat(cmat), Vc = mat(Vc)), cases = cases, out = res)
write(toJSON(out, digits = NA, auto_unbox = TRUE, null = "null", na = "string", pretty = TRUE), file.path(here, "matreg_predict_vcov.json"))
