# Oracle for rma.uni methods on trimfill() and robust() results (metafor 5.3-4, clubSandwich 0.6.1).
# Every function that takes a fit is called on every fit below. Run from this directory with R 5.3-4's library first in R_LIBS:
#   Rscript make_oracle.R
# Writes oracle.tsv: fit, call, status (ok / err), labels (joined by "|"), numbers (17 significant digits, joined by ","), printed
# text ("\n" for a new line); for "err" the text is the message. Used by test/port/runtests_uni_classes.jl.
suppressMessages({library(metafor); library(clubSandwich)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80)
invisible(setmfopt(theme = "default", style = FALSE)); options(crayon.enabled = FALSE, cli.num_colors = 1)
pdf(NULL)
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
dat <- data.frame(yi = as.numeric(dat$yi), vi = as.numeric(dat$vi), ablat = dat$ablat, year = dat$year - 1950, grp = rep(1:5, length.out = 13),
                  lab = paste0("S", LETTERS[1:13]))
dna <- dat; dna$yi[4] <- NA
g <- dat$grp
sub <- !(1:13 %in% c(4, 9))
fits <- list(
  tf      = quote(trimfill(rma(yi, vi, data = dat))),
  tfFE    = quote(trimfill(rma(yi, vi, data = dat, method = "FE"))),
  tfsub   = quote(trimfill(rma(yi, vi, data = dat, subset = sub))),
  tf0     = quote(trimfill(rma(yi, vi, data = dat), side = "left")),
  tfna    = quote(trimfill(rma(yi, vi, data = dna, method = "FE"))),
  tfslab  = quote(trimfill(rma(yi, vi, data = dat, slab = lab, method = "ML", digits = 6), estimator = "R0")),
  tfwt    = quote(trimfill(rma(yi, vi, data = dat, weights = 1/vi))),
  tfkn    = quote(trimfill(rma(yi, vi, data = dat, test = "knha"))),
  tftf    = quote(trimfill(trimfill(rma(yi, vi, data = dat, method = "FE")))),
  rb      = quote(robust(rma(yi, vi, data = dat), cluster = g)),
  rbmod   = quote(robust(rma(yi, vi, mods = ~ ablat + year, data = dat, digits = 6), cluster = g)),
  rbmod1  = quote(robust(rma(yi, vi, mods = ~ ablat, data = dat), cluster = g, adjust = FALSE, digits = 3)),
  rbna    = quote(robust(rma(yi, vi, mods = ~ ablat, data = dna, slab = lab, method = "ML"), cluster = g)),
  rbFE    = quote(robust(rma(yi, vi, data = dat, method = "FE"), cluster = g)),
  rbuw    = quote(robust(rma(yi, vi, mods = ~ ablat, data = dat, weighted = FALSE), cluster = g)),
  rbkn    = quote(robust(rma(yi, vi, mods = ~ ablat, data = dat, test = "knha"), cluster = g)),
  rbtf    = quote(robust(trimfill(rma(yi, vi, data = dat)), cluster = 1:14)),
  rbrb    = quote(robust(robust(rma(yi, vi, mods = ~ ablat, data = dat), cluster = g), cluster = g)),
  cs      = quote(robust(rma(yi, vi, data = dat), cluster = g, clubSandwich = TRUE)),
  csmod   = quote(robust(rma(yi, vi, mods = ~ ablat, data = dat), cluster = g, clubSandwich = TRUE)),
  csmod2  = quote(robust(rma(yi, vi, mods = ~ ablat + year, data = dat, digits = 6), cluster = g, clubSandwich = TRUE)),
  csna    = quote(robust(rma(yi, vi, mods = ~ ablat, data = dna, slab = lab), cluster = g, clubSandwich = TRUE)),
  csnt    = quote(robust(rma(yi, vi, mods = ~ ablat, data = dat), cluster = g, clubSandwich = TRUE, coef_test = "naive-t", wald_test = "Naive-F")),
  csz     = quote(robust(rma(yi, vi, mods = ~ ablat, data = dat), cluster = g, clubSandwich = TRUE, coef_test = "z")),
  cssp    = quote(robust(rma(yi, vi, mods = ~ ablat, data = dat), cluster = g, clubSandwich = TRUE, coef_test = "saddlepoint")),
  cstf    = quote(robust(trimfill(rma(yi, vi, data = dat)), cluster = rep(1:7, 2), clubSandwich = TRUE)),
  rbcs    = quote(robust(robust(rma(yi, vi, data = dat), cluster = g, clubSandwich = TRUE), cluster = g)))

txt <- function(x) {force(x); capture.output(print(x))}
# (R cannot print a list.rma object whose labels are not unique; its text is left empty then. NULL elements are written as NaN)
lst <- function(r, nm) list(v = unlist(lapply(nm, function(n) if (is.null(r[[n]])) rep(NA_real_, length(r[[1]])) else r[[n]])), s = as.character(r$slab),
                            t = if (anyDuplicated(r$slab)) "" else txt(r))
mat <- function(m) {force(m); list(v = c(unname(as.matrix(m))))}
fr <- function(d, nm) list(v = unlist(lapply(nm, function(n) as.numeric(d[[n]]))), s = as.character(d$slab))
num <- function(v) list(v = as.numeric(v))
full <- list(
  coef = function(x) list(v = coef(x), s = names(coef(x))), vcov = function(x) mat(vcov(x)), se = function(x) num(se(x)),
  vcov_obs = function(x) mat(vcov(x, type = "obs")), vcov_fitted = function(x) mat(vcov(x, type = "fitted")),
  vcov_resid = function(x) mat(vcov(x, type = "resid")),
  confint = function(x) {r <- confint(x); list(v = c(r$random), t = txt(r))},
  confint_fixed = function(x) {r <- confint(x, fixed = TRUE, random = FALSE); list(v = c(r$fixed), t = txt(r))},
  predict = function(x) lst(predict(x), c("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")),
  predict_new = function(x) lst(predict(x, newmods = if (x$p == 2) c(10, 50) else rbind(c(10, 0), c(50, 20)), level = 90), c("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")),
  anova = function(x) {r <- anova(x); list(v = c(r$QM, r$QMdf, r$QMp), s = r$class, t = txt(r))},
  anova_btt = function(x) {r <- anova(x, btt = 1); list(v = c(r$QM, r$QMdf, r$QMp), t = txt(r))},
  anova_X = function(x) {r <- anova(x, X = diag(x$p)); list(v = c(r$Xb, r$se, r$zval, r$pval, r$QM), t = txt(r))},
  anova_self = function(x) {anova(x, x); list(v = 0)},
  print = function(x) list(t = txt(x)), summary = function(x) list(v = summary(x)$k, t = txt(summary(x))),
  coef_summary = function(x) {r <- coef(summary(x)); list(v = unlist(r, use.names = FALSE), s = c(names(r), rownames(r)))},
  fitstats = function(x) mat(fitstats(x)), AIC = function(x) num(AIC(x)), AICc = function(x) num(AIC(x, correct = TRUE)), BIC = function(x) num(BIC(x)),
  AIC2 = function(x) {y <- x; num(AIC(x, y)$AIC)}, logLik = function(x) num(logLik(x)), deviance = function(x) num(deviance(x)),
  nobs = function(x) num(nobs(x)), df_residual = function(x) num(df.residual(x)),
  residuals = function(x) num(residuals(x)), residuals_rstandard = function(x) num(residuals(x, type = "rstandard")),
  residuals_rstudent = function(x) num(residuals(x, type = "rstudent")), residuals_pearson = function(x) num(residuals(x, type = "pearson")),
  residuals_cholesky = function(x) num(residuals(x, type = "cholesky")),
  fitted = function(x) num(fitted(x)), weights = function(x) num(weights(x)), weights_matrix = function(x) mat(weights(x, type = "matrix")),
  hatvalues = function(x) num(hatvalues(x)), hatvalues_matrix = function(x) mat(hatvalues(x, type = "matrix")),
  blup = function(x) lst(blup(x), c("pred", "se", "pi.lb", "pi.ub")), ranef = function(x) lst(ranef(x), c("pred", "se", "pi.lb", "pi.ub")),
  rstandard = function(x) lst(rstandard(x), c("resid", "se", "z")), rstudent = function(x) lst(rstudent(x), c("resid", "se", "z")),
  influence = function(x) {r <- influence(x); c(list(v = c(unlist(lapply(c("rstudent", "dffits", "cook.d", "cov.r", "tau2.del", "QE.del", "hat", "weight"), function(n) r$inf[[n]])), r$ids[r$not.na])), list(s = as.character(r$inf$slab), t = if (anyDuplicated(r$inf$slab)) "" else txt(r)))},
  cooks_distance = function(x) num(cooks.distance(x)), dfbetas = function(x) {r <- dfbetas(x); list(v = unlist(lapply(seq_len(x$p), function(j) r[[j]])), s = if (is.data.frame(r)) rownames(r) else r$slab)},
  leave1out = function(x) lst(leave1out(x), c("estimate", "se", "pval", "ci.lb", "ci.ub", "Q", "Qp")), cumul = function(x) lst(cumul(x), c("estimate", "se", "pval", "ci.lb", "ci.ub")),
  baujat = function(x) fr(baujat(x), c("x", "y", "ids")), radial = function(x) fr(radial(x), c("x", "y", "ids")),
  qqnorm = function(x) {r <- qqnorm(x, envelope = FALSE); num(c(r$x, r$y))}, forest = function(x) {r <- forest(x); num(r$rows)},
  funnel = function(x) fr(funnel(x), c("x", "y")), regplot = function(x) fr(regplot(x, mod = "ablat"), c("ids", "xi", "yi")),
  labbe = function(x) {labbe(x); list(v = 0)}, llplot = function(x) {llplot(x); list(v = 0)}, plot = function(x) {plot(x); list(v = 0)},
  # (only the number of random subsets: which ones are drawn depends on the platform, COMPATIBILITY.md)
  gosh = function(x) {r <- gosh(x, subsets = 5, progbar = FALSE); num(length(r$res$QE))},
  permutest = function(x) num(permutest(x, iter = 20, seed = 1, progbar = FALSE)$pval), profile = function(x) num(profile(x, steps = 4, progbar = FALSE, plot = FALSE)$ll),
  simulate = function(x) c(mat(simulate(x, nsim = 2, seed = 1)), list(s = rownames(simulate(x, nsim = 2, seed = 1)))),
  ranktest = function(x) {r <- ranktest(x); num(c(r$tau, r$pval))}, regtest = function(x) {r <- regtest(x); num(c(r$zval, r$pval))},
  fsn = function(x) num(fsn(x)$fsnum), tes = function(x) {r <- tes(x); num(c(r$O, r$E, r$pval))}, hettest = function(x) num(hettest(x, seed = 1)$pval),
  hc = function(x) {r <- hc(x); num(c(r$beta, r$se, r$ci.lb, r$ci.ub))},
  selmodel = function(x) {r <- selmodel(x, type = "stepfun", steps = 0.5); num(c(r$beta, r$delta))},
  trimfill = function(x) {r <- trimfill(x); list(v = c(r$k0, r$se.k0, r$beta, r$k.all, r$ids), s = as.character(r$slab), t = txt(r))},
  robust = function(x) {r <- robust(x, cluster = rep(1:6, length.out = x$k.all)); list(v = c(r$se, r$dfs, r$zval), t = txt(r))},
  update = function(x) {r <- update(x, method = "DL"); list(v = c(r$beta, r$se, r$tau2, r$k), s = as.character(r$slab), t = txt(r))},
  formula = function(x) list(s = deparse(formula(x))), formula_yi = function(x) list(s = deparse(formula(x, type = "yi"))), model_matrix = function(x) mat(model.matrix(x)),
  vif = function(x) {r <- vif(x); list(v = r$vifs, t = txt(r))}, vif_table = function(x) list(t = txt(vif(x, table = TRUE))), vif_sim = function(x) num(vif(x, sim = 5, seed = 1, progbar = FALSE)$prop),
  vif_reest = function(x) num(vif(x, reestimate = TRUE)$vifs),
  deltamethod = function(x) {r <- deltamethod(x, fun = if (x$p == 1) function(b) b^2 else if (x$p == 2) function(b1, b2) b1 + 3 * b2 else function(b1, b2, b3) b1 + 3 * b2); num(c(r$tab$coef, r$tab$se))},
  pairmat = function(x) mat(pairmat(x, btt = 1:x$p)), reporter = function(x) {if (inherits(x, "robust.rma")) reporter(x); list(v = 0)})

# calls that take several fits, or that are made on chosen fits only (written with "extra" as the fit)
F <- lapply(fits, function(q) suppressWarnings(eval(q)))
ap <- function(r) list(v = c(r$parms.f, r$parms.r, r$LRT, r$pval, r$QE.f, r$QE.r, r$R2), t = txt(r))
rml <- function(m) rma(yi, vi, mods = m, data = dat, method = "ML")
F$ml1 <- rml(~ ablat); F$ml0 <- rma(yi, vi, data = dat, method = "ML"); F$re <- rma(yi, vi, data = dat)
F$rml1 <- robust(F$ml1, cluster = g); F$rml0 <- robust(F$ml0, cluster = g); F$cml1 <- robust(F$ml1, cluster = g, clubSandwich = TRUE)
F$cml0 <- robust(F$ml0, cluster = g, clubSandwich = TRUE)
extra <- list(
  anova_rb = function() ap(anova(F$rbmod1, F$rb)), anova_rml = function() ap(anova(F$rml1, F$rml0)), anova_cml = function() ap(anova(F$cml1, F$cml0)),
  anova_mix1 = function() ap(anova(F$ml1, F$rml0)), anova_mix2 = function() ap(anova(F$rml1, F$ml0)), anova_mix3 = function() ap(anova(F$tf, F$re)),
  anova_mix4 = function() ap(anova(F$re, F$tf)),
  aic_rb_re = function() num(AIC(F$rb, F$re)$AIC), bic_re_cs = function() num(BIC(F$re, F$cs)$BIC), fit_tf_re = function() mat(fitstats(F$re, F$tf)),
  cook_rb = function() num(influence(F$rbmod1, measure = "cooks.distance")), upd_tf = function() {r <- update(F$tf, method = "ML"); num(c(r$k, r$tau2, r$beta))},
  upd_tfdig = function() list(t = txt(update(F$tfslab, method = "REML"))), upd_tfrob = function() list(t = txt(update(F$rbtf, method = "ML"))),
  perm_FE = function() num(permutest(F$tfFE, iter = 20, seed = 1, progbar = FALSE)$pval),
  emm_rb = function() {e <- emmprep(F$rbmod); num(c(e@bhat, e@V, e@dfargs$df, e@misc$sigma))}, emm_cs = function() {e <- emmprep(F$csmod); num(c(e@bhat, e@V, e@dfargs$df, e@misc$sigma))},
  emm_tf = function() {e <- emmprep(F$tf); num(c(e@bhat, e@V))},
  addpoly_rb = function() {forest(F$re); addpoly(F$rb); num(0)}, addpoly_cs = function() {forest(F$re); addpoly(F$cs); num(0)},
  vif_btt = function() {r <- vif(F$csmod2, btt = 2:3); list(v = r$vifs, t = txt(r))},
  robust_rob3 = function() {r <- robust(F$rbmod, cluster = g, digits = 3); list(v = r$se, t = txt(r))},
  digits_tf = function() list(t = c(txt(F$tfslab), txt(robust(F$tfslab, cluster = 1:F$tfslab$k.all)))))

esc <- function(s) gsub("\n", "\\n", gsub("\t", " ", paste(s, collapse = "\n"), fixed = TRUE), fixed = TRUE)
con <- file("oracle.tsv", "w", encoding = "UTF-8")
for (f in names(fits)) {
  x <- suppressWarnings(eval(fits[[f]]))
  for (cl in names(full)) {
    set.seed(1)
    r <- try(suppressWarnings(suppressMessages({capture.output(z <- full[[cl]](x)); z})), silent = TRUE)
    if (inherits(r, "try-error")) {
      out <- c("err", "", "", esc(conditionMessage(attr(r, "condition"))))
    } else {
      v <- suppressWarnings(as.numeric(r$v))
      out <- c("ok", esc(paste(r$s, collapse = "|")), paste(ifelse(is.na(v), "NaN", sprintf("%.17g", v)), collapse = ","), esc(r$t))
    }
    cat(f, cl, out, sep = "\t", file = con); cat("\n", file = con)
  }
}
for (cl in names(extra)) {
  r <- try(suppressWarnings(suppressMessages({capture.output(z <- extra[[cl]]()); z})), silent = TRUE)
  out <- if (inherits(r, "try-error")) c("err", "", "", esc(conditionMessage(attr(r, "condition")))) else
    c("ok", esc(paste(r$s, collapse = "|")), paste(vapply(suppressWarnings(as.numeric(r$v)), function(v) if (is.na(v)) "NaN" else sprintf("%.17g", v), ""), collapse = ","), esc(r$t))
  cat("extra", cl, out, sep = "\t", file = con); cat("\n", file = con)
}
close(con)
