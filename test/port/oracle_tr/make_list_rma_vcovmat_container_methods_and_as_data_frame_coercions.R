# Oracle for the list.rma / vcovmat container methods and as.data.frame coercions group (metafor 5.3-4,
# Viechtbauer, GPL-2.0-or-later): [.list.rma, $<-.list.rma, head.list.rma, tail.list.rma, as.data.frame.list.rma,
# as.matrix.list.rma (methods.list.rma.r); [.vcovmat (methods.vcovmat.r); as.data.frame.anova.rma,
# as.data.frame.list.anova.rma, print.list.anova.rma (methods.anova.rma.r / print.list.anova.rma.r);
# as.data.frame.confint.rma, as.data.frame.list.confint.rma, print.list.confint.rma; as.data.frame.vif.rma.
# Simulated inputs only. Run: Rscript make_list_rma_vcovmat_container_methods_and_as_data_frame_coercions.R
# (writes list_rma_vcovmat_container_methods_and_as_data_frame_coercions.json beside this file).
lib534 <- "/Users/z3437171/metafor-work/Rlib-5.3-4"
if (dir.exists(lib534)) .libPaths(c(lib534, .libPaths()))
suppressPackageStartupMessages(library(metafor))
library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
options(width = 80)

set.seed(20261130)
k <- 10
x1 <- round(rnorm(k), 4)
x2 <- round(runif(k, 0, 2), 4)
z1 <- round(rnorm(k), 4)
vi <- round(runif(k, 0.02, 0.2), 5)
yi <- round(0.3 + 0.4 * x1 - 0.2 * x2 + rnorm(k, 0, sqrt(vi + 0.3 * exp(0.8 * z1))), 5)
slab <- paste0("S", 1:k)
dat <- data.frame(yi = yi, vi = vi, x1 = x1, x2 = x2, z1 = z1, slab = slab)

cap <- function(expr) paste(capture.output(expr), collapse = "\n")
num <- function(v) as.numeric(v)
# data frame -> {names, rownames, columns}
dfj <- function(d) {
   if (is.null(d)) return(NULL)
   if (is.matrix(d)) return(mj(d))   # as.data.frame.confint.rma returns the (rbind of the) matrices
   list(names = names(d), rownames = rownames(d), nrow = nrow(d),
        columns = lapply(d, function(cl) if (is.numeric(cl)) num(cl) else as.character(cl)))
}
# matrix -> {dim, rownames, colnames, values (row-major rows), class}
mj <- function(m) {
   if (is.null(m)) return(NULL)
   if (!is.matrix(m)) return(list(vector = TRUE, names = names(m), values = num(m), class = class(m)))
   list(dim = dim(m), rownames = rownames(m), colnames = colnames(m), class = class(m),
        rows = lapply(seq_len(nrow(m)), function(i) num(m[i, ])))
}
# list.rma -> {names, class, columns before slab, slab}
lj <- function(x) {
   if (is.null(x)) return(NULL)
   nm <- names(x)
   pos <- which(nm == "slab")
   cols <- lapply(unclass(x)[seq_len(pos - 1)], function(v) if (is.matrix(v)) mj(v) else num(v))
   list(names = nm, class = class(x), columns = cols, slab = as.character(x$slab))
}

res <- rma(yi, vi, mods = ~ x1 + x2, data = dat, slab = slab)
resk <- rma(yi, vi, mods = ~ x1 + x2, data = dat, slab = slab, test = "knha")
res0 <- rma(yi, vi, data = dat, slab = slab)
resFE <- rma(yi, vi, mods = ~ x1, data = dat, slab = slab, method = "FE")
resML <- rma(yi, vi, mods = ~ x1 + x2, data = dat, slab = slab, method = "ML")
resML1 <- rma(yi, vi, mods = ~ x1, data = dat, slab = slab, method = "ML")
resls <- rma(yi, vi, mods = ~ x1, scale = ~ z1 + x2, data = dat, slab = slab)

out <- list()

## ---- list.rma methods
pr <- predict(res)
prt <- predict(res, transf = exp)
prx <- predict(res, addx = TRUE)
prfe <- predict(resFE)
rs <- rstandard(res)
bl <- blup(res0)
out$pred <- lj(pr)
out$pred_sub_int <- lj(pr[c(2, 4, 5)])
out$pred_sub_neg <- lj(pr[-c(1, 10)])
out$pred_sub_lgl <- lj(pr[pr$pred > 0.3])
out$pred_sub_rev <- lj(pr[c(7, 3)])
out$pred_sub_oob <- is.null(pr[c(1, 20)])
out$pred_sub_empty <- is.null(pr[integer(0)])
out$pred_sub_missing <- lj(pr[])
out$pred_head <- lj(head(pr))
out$pred_head3 <- lj(head(pr, 3))
out$pred_headneg <- lj(head(pr, -7))
out$pred_head0 <- is.null(head(pr, 0))
out$pred_head20 <- lj(head(pr, 20))
out$pred_tail <- lj(tail(pr))
out$pred_tail3 <- lj(tail(pr, 3))
out$pred_tailneg <- lj(tail(pr, -8))
out$pred_tail_print <- cap(print(tail(pr, 3)))
pr2 <- pr; pr2$foo <- seq_len(k) * 1.5
out$pred_set_new <- lj(pr2)
out$pred_set_new_df <- dfj(as.data.frame(pr2))
pr3 <- pr; pr3$se <- pr$se * 2
out$pred_set_old <- lj(pr3)
pr4 <- pr; pr4$method <- "ML"
out$pred_set_meta <- list(names = names(pr4), method = pr4$method)
out$pred_df <- dfj(as.data.frame(pr))
out$pred_mat <- mj(as.matrix(pr))
out$predt_df <- dfj(as.data.frame(prt))
out$predt_mat <- mj(as.matrix(prt))
out$predt_sub <- lj(prt[2:3])
out$predx_df <- dfj(as.data.frame(prx))
out$predx_mat <- mj(as.matrix(prx))
out$predx_sub <- lj(prx[c(1, 3)])
out$predfe_df <- dfj(as.data.frame(prfe))
out$predfe_mat <- mj(as.matrix(prfe))
out$rs <- lj(rs)
out$rs_sub <- lj(rs[c(2, 9)])
out$rs_df <- dfj(as.data.frame(rs))
out$rs_mat <- mj(as.matrix(rs))
out$blup_df <- dfj(as.data.frame(bl))
out$blup_tail <- lj(tail(bl, 2))

## ---- vcovmat
vo <- vcov(res, type = "obs")
vf <- vcov(res, type = "fitted")
vr <- vcov(res, type = "resid")
out$vobs <- mj(vo)
out$vobs_sub <- mj(vo[1:3, 1:3])
out$vobs_sub_rows <- mj(vo[c(2, 5), ])
out$vobs_row <- mj(vo[1, ])
out$vobs_scalar <- mj(vo[2, 2])
out$vobs_drop <- mj(vo[1, 1:3, drop = FALSE])
out$vobs_print <- cap(print(vo[1:3, 1:3]))
out$vfit_sub <- mj(vf[c(1, 4), c(1, 4)])
out$vres_sub <- mj(vr[2:4, 2:4])
out$vfix_class <- class(vcov(res))

## ---- anova.rma -> data frame
out$an_btt <- dfj(as.data.frame(anova(res)))
out$an_btt2 <- dfj(as.data.frame(anova(res, btt = 3)))
out$an_btt_knha <- dfj(as.data.frame(anova(resk)))
Xh <- rbind(c(1, 0.5, 1), c(1, -1, 0.5), c(1, 0, 0))
out$an_Xb <- dfj(as.data.frame(anova(res, X = Xh)))
out$an_Xb_knha <- dfj(as.data.frame(anova(resk, X = Xh)))
out$an_lrt <- dfj(as.data.frame(anova(resML, resML1)))
out$an_lrt_fe <- dfj(as.data.frame(anova(rma(yi, vi, mods = ~ x1 + x2, data = dat, method = "FE"), resFE)))
out$an_att <- dfj(as.data.frame(anova(resls, att = 2:3)))
out$an_Za <- dfj(as.data.frame(anova(resls, Z = rbind(c(0, 1, 0), c(0, 0, 1)))))
out$an_lrt_ls <- dfj(as.data.frame(anova(resls, rma(yi, vi, mods = ~ x1, scale = ~ z1, data = dat))))

## ---- list.anova.rma
la <- anova(res, btt = list(2, 3, 2:3))
out$la_class <- class(la)
out$la_names <- names(la)
out$la_df <- dfj(as.data.frame(la))
out$la_print <- cap(print(la))
lah <- anova(res, btt = list(2, 3), adjust = "holm")
out$lah_df <- dfj(as.data.frame(lah))
out$lah_print <- cap(print(lah))
lak <- anova(resk, btt = list(2, 3, 2:3))
out$lak_df <- dfj(as.data.frame(lak))
out$lak_print <- cap(print(lak))
las <- anova(res, btt = list("x1", "x2"))
out$las_names <- names(las)
out$las_df <- dfj(as.data.frame(las))
out$las_print <- cap(print(las))
laa <- anova(resls, att = list(2, 3))
out$laa_df <- dfj(as.data.frame(laa))
out$laa_print <- cap(print(laa))
out$la_print_d2 <- cap(print(la, digits = 2))

## ---- confint.rma -> data frame
ci <- confint(res)
cif <- confint(res, fixed = TRUE)
out$ci_df <- dfj(as.data.frame(ci))
out$cif_df <- dfj(as.data.frame(cif))
out$cif_df_fixedonly <- dfj(as.data.frame(cif, random = FALSE))
out$cif_df_randomonly <- dfj(as.data.frame(cif, fixed = FALSE))
out$cifo_df <- dfj(as.data.frame(confint(res, fixed = TRUE, random = FALSE)))
out$cife_df <- dfj(as.data.frame(confint(resFE, fixed = TRUE, random = FALSE)))

## ---- list.confint.rma
lci <- confint(resls)
out$lci_class <- class(lci)
out$lci_df <- dfj(as.data.frame(lci))
out$lci_print <- cap(print(lci))

## ---- vif.rma -> data frame
out$vif_df <- dfj(as.data.frame(vif(res)))
out$vif_btt_df <- dfj(as.data.frame(vif(res, btt = list(2, 3))))
out$vif_bttc_df <- dfj(as.data.frame(vif(res, btt = list("x1", "x2"))))
vls <- as.data.frame(vif(resls))
out$vif_ls_beta <- dfj(vls$beta)
out$vif_ls_alpha <- dfj(vls$alpha)

o <- list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string,
                      tolerance = "1e-8 relative; rma REML/ML and rma.ls fits and profile-likelihood CIs are iterative"),
          inputs = list(dat = as.list(dat)), outputs = out)
write(toJSON(o, auto_unbox = TRUE, digits = NA, na = "null", null = "null", pretty = FALSE),
      file.path(here, "list_rma_vcovmat_container_methods_and_as_data_frame_coercions.json"))
cat("ok\n")
