# Oracle for runtests_jlfixes.jl: metafor 5.3-4 (private library). Simulated data for the formula cases;
# metadat datasets (not printed) for the BCG and Berkey cases.
library(metafor, lib.loc = "/Users/z3437171/metafor-work/Rlib-5.3-4")
library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
set.seed(20261129)
k <- 30
sim <- data.frame(yi = round(rnorm(k, 0.2, 0.4), 4), vi = round(runif(k, 0.02, 0.09), 4),
                  x = round(rnorm(k), 3), f = rep(c("a", "b", "c"), length.out = k),
                  g = rep(c("u", "v"), times = c(13, 17)))
sim$f <- sample(sim$f)
fit <- function(m) list(names = rownames(coef(summary(m))), beta = unname(as.numeric(coef(m))), tau2 = unname(m$tau2), QE = unname(m$QE))
forms <- c("~ 0 + f + f:x", "~ f:x", "~ f*x", "~ x + f:x", "~ f + f:x", "~ 0 + f:x", "~ f + x + f:x", "~ 0 + f + x", "~ f*g", "~ 0 + f:g", "~ x + f:g")
uni <- lapply(forms, function(s) fit(rma(yi, vi, mods = as.formula(s), data = sim, method = "REML")))
names(uni) <- forms
# the same formulas as design matrices in rma.mv
mv <- lapply(forms[1:4], function(s) { m <- rma.mv(yi, vi, mods = as.formula(s), random = ~ 1 | id, data = transform(sim, id = seq_len(k)))
                                      list(names = rownames(coef(summary(m))), beta = unname(as.numeric(coef(m))), ll = as.numeric(logLik(m))) })
names(mv) <- forms[1:4]
# Berkey (1998), the defect case
dat <- dat.berkey1998
V <- bldiag(lapply(split(dat[, c("v1i", "v2i")], dat$trial), as.matrix))
dat$yearc <- dat$year - 1983
b <- rma.mv(yi, V, mods = ~ 0 + outcome + outcome:yearc, random = ~ outcome | trial, struct = "UN", data = dat, method = "ML")
berkey <- list(names = rownames(coef(summary(b))), beta = unname(as.numeric(coef(b))), ll = as.numeric(logLik(b)), QE = unname(b$QE), p = b$p)
# coefficient names from columns (BCG)
bcg <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
nm <- function(m) list(names = rownames(coef(summary(m))), beta = unname(as.numeric(coef(m))))
cols <- list(cbind_two = nm(rma(yi, vi, mods = cbind(ablat, year), data = bcg)),
             formula_two = nm(rma(yi, vi, mods = ~ ablat + year, data = bcg)),
             frame_two = nm(rma(yi, vi, mods = bcg[, c("ablat", "year")], data = bcg)),
             cbind_one = nm(rma(yi, vi, mods = cbind(ablat), data = bcg)),
             formula_one = nm(rma(yi, vi, mods = ~ ablat, data = bcg)),
             vector_one = nm(rma(yi, vi, mods = ablat, data = bcg)))
cols$mv_frame_two <- {m <- rma.mv(yi, vi, mods = bcg[, c("ablat", "year")], random = ~ 1 | trial, data = bcg); nm(m)}
# funnel with refline = NA (draw to a device only to read the user coordinates)
res <- rma(yi, vi, data = bcg)
png(tempfile()); fa <- funnel(res, refline = NA); ua <- par("usr"); xa <- par("xaxp"); dev.off()
png(tempfile()); fd <- funnel(res, yaxis = "vi", refline = NA, level = c(90, 95, 99)); ub <- par("usr"); dev.off()
res2 <- rma(yi, vi, mods = ablat, data = bcg)
png(tempfile()); fm <- funnel(res2, refline = NA); uc <- par("usr"); dev.off()
funn <- list(usr_sei = ua, xaxp_sei = xa, x = fa$x, y = fa$y, usr_vi3 = ub, usr_mod = uc)
# funnel for rma.glmm and rma.ls (default arguments)
fx <- function(m) { png(tempfile()); f <- funnel(m); u <- par("usr"); dev.off(); list(usr = u, x = f$x, y = f$y) }
gl <- rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, measure = "OR", model = "UM.FS", data = dat.bcg)
funn$glmm <- fx(gl)
funn$ls_int <- fx(rma(yi, vi, scale = ~ ablat, data = bcg))
funn$ls_mod <- fx(rma(yi, vi, mods = ~ ablat, scale = ~ ablat, data = bcg))
# radial for rma.glmm
png(tempfile()); rg <- radial(gl); ur <- par("usr"); dev.off()
funn$radial_glmm <- list(usr = ur, x = rg$x, y = rg$y, ids = rg$ids)
out <- list(sim = as.list(sim), uni = uni, mv = mv, berkey = berkey, cols = cols, funnel = funn)
write_json(out, "oracle_jlfixes/jlfixes.json", digits = NA, na = "null", auto_unbox = TRUE, pretty = TRUE)
cat("ok\n")
