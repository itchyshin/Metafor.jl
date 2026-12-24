# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_j31_typerec.jl (lane jl-type-records-13dec, 13 Dec 2026): the element names (names()) of the R objects
# returned by anova.rma (Wald.btt, Wald.Xb, Wald.att, Wald.Za), confint.rma (rma.uni, rma.mh, rma.peto, rma.ls one and two scale
# coefficients, rma.mv) and predict.rma (FE, DL, moderators, newmods, rma.ls), the class element of Wald.btt, the slab element
# (type and value) of predict, and the digits element of list.confint.rma.
# 14 Dec 2026 (lane jl-misc-14dec): adds the class element of robust.rma (rma.uni, rma.mv), rma.uni.trimfill and rma.uni.selmodel fits.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j31_typerec.R   (from this folder)
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
U_dl <- rma(yi, vi, data = dat, method = "DL")
U_fe <- rma(yi, vi, data = dat, method = "FE")
U_m1 <- rma(yi, vi, mods = ~ ablat, data = dat, method = "REML")
U_kn <- rma(yi, vi, mods = ~ ablat, data = dat, method = "REML", test = "knha")
LS1 <- rma(yi, vi, scale = ~ ablat, data = dat, method = "REML")
MV <- rma.mv(yi, vi, random = ~ 1 | trial, data = dat)
MVm <- rma.mv(yi, vi, mods = ~ ablat, random = ~ 1 | trial, data = dat)
MH <- rma.mh(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR")
PT <- rma.peto(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
GL <- suppressWarnings(rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, mods = ~ ablat, data = dat.bcg, model = "UM.FS"))
U_rb <- robust(U_m1, cluster = dat$trial)
MVm_rb <- robust(MVm, cluster = dat$trial)
U_tf <- trimfill(U_dl)
U_sel <- suppressWarnings(selmodel(U_dl, type = "halfnorm"))
nm <- function(x) names(x)
out <- list(
  data = list(yi = as.numeric(dat$yi), vi = as.numeric(dat$vi), ablat = dat$ablat, trial = dat$trial, ai = dat$tpos, bi = dat$tneg, ci = dat$cpos, di = dat$cneg, author = dat$author),
  anova = list(
    U_m1_btt = nm(anova(U_m1)), U_kn_btt = nm(anova(U_kn)), MVm_btt = nm(anova(MVm)), LS1_btt = nm(anova(LS1, btt = 1)),
    U_m1_X = nm(anova(U_m1, X = c(1, 30))), MVm_X = nm(anova(MVm, X = c(1, 30))),
    LS1_att = nm(anova(LS1, att = 2)), LS1_Z = nm(anova(LS1, Z = c(1, 30)))),
  anova_class = list(U_m1 = anova(U_m1)$class, MVm = anova(MVm)$class, LS1 = anova(LS1, btt = 1)$class,
                     U_rb = anova(U_rb)$class, MVm_rb = anova(MVm_rb)$class, U_tf = anova(U_tf)$class, U_sel = anova(U_sel)$class,
                     U_rb_names = names(anova(U_rb)), U_tf_names = names(anova(U_tf))),
  confint = list(
    U_dl = nm(confint(U_dl)), U_dl_fixed = nm(confint(U_dl, fixed = TRUE)), U_dl_fixedonly = nm(confint(U_dl, fixed = TRUE, random = FALSE)),
    MH = nm(confint(MH)), PT = nm(confint(PT)),
    LS1_alpha2 = nm(confint(LS1, alpha = 2)), LS1_all = nm(confint(LS1)), MV = nm(confint(MV))),
  confint_list_digits = as.numeric(confint(LS1)$digits),
  predict = list(
    U_fe = nm(predict(U_fe)), U_dl = nm(predict(U_dl)), U_m1 = nm(predict(U_m1)), U_kn = nm(predict(U_kn)),
    U_m1_new = nm(predict(U_m1, newmods = c(10, 30))), LS1 = nm(predict(LS1)), MVm = nm(predict(MVm))),
  predict_slab = list(
    U_m1 = list(num = is.numeric(predict(U_m1)$slab), val = as.character(predict(U_m1)$slab)),
    U_m1_new = list(num = is.numeric(predict(U_m1, newmods = c(10, 30, 50))$slab), val = as.character(predict(U_m1, newmods = c(10, 30, 50))$slab)),
    U_m1_new1 = list(num = is.numeric(predict(U_m1, newmods = 10)$slab), val = as.character(predict(U_m1, newmods = 10)$slab)),
    U_dl = list(num = is.numeric(predict(U_dl)$slab), val = as.character(predict(U_dl)$slab)),
    LS1 = list(num = is.numeric(predict(LS1)$slab), val = as.character(predict(LS1)$slab)),
    GL = list(num = is.numeric(predict(GL)$slab), val = as.character(predict(GL)$slab)),
    MVm = list(num = is.numeric(predict(MVm)$slab), val = as.character(predict(MVm)$slab)),
    U_m1_author = list(num = is.numeric(predict(rma(yi, vi, mods = ~ ablat, data = dat, slab = author))$slab),
                       val = as.character(predict(rma(yi, vi, mods = ~ ablat, data = dat, slab = author))$slab))))
writeLines(toJSON(out, auto_unbox = FALSE, digits = I(17), pretty = TRUE), "oracle-j31-typerec.json")
