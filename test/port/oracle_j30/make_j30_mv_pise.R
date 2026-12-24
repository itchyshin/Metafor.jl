# J30 (13 December 2026): predict() of an rma.mv fit with NA rows. R's predict.rma() subsets pred, se, ci.lb, ci.ub, pi.lb, pi.ub, cr.lb, cr.ub and slab to
# the rows that were fitted (na.omit) but stores pi.se, ddf and pi.ddf at full length (k.new): `out$pi.se <- pi.se`. Live R 4.6 / metafor 5.3-4.
# Run: R_LIBS_SITE= R_LIBS=<library of metafor 5.3-4> Rscript make_j30_mv_pise.R   (writes oracle-j30-pise.json next to the script)
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
d <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
d <- data.frame(trial = d$trial, yi = as.numeric(d$yi), vi = as.numeric(d$vi), ablat = d$ablat)
d$ablat[c(2, 5)] <- NA
enc <- function(v) if (is.null(v)) NULL else lapply(as.numeric(v), function(x) if (is.na(x)) "NA" else x)
KEYS <- c("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub", "cr.lb", "cr.ub", "pi.se", "ddf", "pi.ddf")
grab <- function(p) { p <- unclass(p); out <- lapply(KEYS, function(k) enc(p[[k]])); names(out) <- KEYS; out[!sapply(out, is.null)] }
fits <- list(z = rma.mv(yi, vi, mods = ~ ablat, random = ~ 1 | trial, data = d, method = "REML"),
             t = rma.mv(yi, vi, mods = ~ ablat, random = ~ 1 | trial, data = d, method = "REML", test = "t"),
             fe = rma.mv(yi, vi, mods = ~ ablat, data = d, method = "FE"))
cases <- list()
cases$z_default <- grab(predict(fits$z))
cases$z_level90 <- grab(predict(fits$z, level = 90))
cases$z_newmods_na <- grab(predict(fits$z, newmods = c(NA, 10, 30)))
cases$t_default <- grab(predict(fits$t))
cases$t_newmods_na <- grab(predict(fits$t, newmods = c(NA, 10, 30)))
cases$fe_default <- grab(predict(fits$fe))
op <- options(na.action = "na.exclude"); cases$z_exclude <- grab(predict(fits$z)); options(op)
pz <- predict(fits$z)
out <- list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string),
            data = list(trial = d$trial, yi = enc(d$yi), vi = enc(d$vi), ablat = enc(d$ablat)), cases = cases,
            print_z_default = capture.output(print(pz)), df_z_default_rows = nrow(as.data.frame(pz)),
            mat_dim = dim(as.matrix(pz)), head3 = capture.output(print(head(pz, 3))), sub_2_5 = capture.output(print(pz[c(2, 5)])))
write(toJSON(out, auto_unbox = TRUE, digits = NA, null = "null"), file.path(here, "oracle-j30-pise.json"))
cat("done\n")
