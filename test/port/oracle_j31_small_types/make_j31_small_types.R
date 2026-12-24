# Oracle for runtests_j31_small_types.jl (13 Dec 2026): coefficient names that R's permutest.rma.ls keeps when btt / att make it refit the model
# (metafor 5.3-4, R 4.6.0). Run: R_LIBS_SITE= R_LIBS=<Rlib-5.3-4> Rscript make_j31_small_types.R
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
b <- dat.bcg; eb <- escalc("OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = b)
d <- data.frame(yi = as.numeric(eb$yi), vi = as.numeric(eb$vi), ablat = b$ablat, year = b$year)
fits <- list(
  m_ablat_s_ablat = rma(yi, vi, data = d, method = "REML", mods = ~ablat, scale = ~ablat),
  m_ablat_year_s_ablat = rma(yi, vi, data = d, method = "REML", mods = ~ablat + year, scale = ~ablat),
  int_s_ablat_year = rma(yi, vi, data = d, method = "REML", scale = ~ablat + year))
calls <- list(
  list(id = "none", fit = "m_ablat_s_ablat", args = list()),
  list(id = "att2", fit = "m_ablat_s_ablat", args = list(att = 2)),
  list(id = "btt2", fit = "m_ablat_s_ablat", args = list(btt = 2)),
  list(id = "btt2att2", fit = "m_ablat_s_ablat", args = list(btt = 2, att = 2)),
  list(id = "btt23", fit = "m_ablat_year_s_ablat", args = list(btt = c(2, 3))),
  list(id = "btt3att2", fit = "m_ablat_year_s_ablat", args = list(btt = 3, att = 2)),
  list(id = "att23_int", fit = "int_s_ablat_year", args = list(att = c(2, 3))))
nm <- function(x) if (is.null(x)) list() else as.list(as.character(x))
out <- lapply(calls, function(cl) {
  set.seed(1)
  r <- suppressWarnings(do.call(permutest, c(list(fits[[cl$fit]], iter = 20, progbar = FALSE), cl$args)))
  list(id = cl$id, fit = cl$fit, args = cl$args,
       beta_rownames = nm(rownames(r$beta)), alpha_rownames = nm(rownames(r$alpha)),
       beta_perm_colnames = nm(colnames(r$beta.perm)), alpha_perm_colnames = nm(colnames(r$alpha.perm)),
       zval_perm_colnames = nm(colnames(r$zval.perm)), zval_alpha_perm_colnames = nm(colnames(r$zval.alpha.perm)),
       btt = as.list(r$btt), att = as.list(r$att), p = r$p, q = r$q, k = r$k)
})
write(toJSON(list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string,
                              data = list(yi = d$yi, vi = d$vi, ablat = d$ablat, year = d$year)), cases = out), auto_unbox = TRUE, digits = NA, null = "null"), "oracle-j31-small-types.json")
