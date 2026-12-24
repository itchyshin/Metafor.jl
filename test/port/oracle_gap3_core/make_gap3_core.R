# SPDX-License-Identifier: GPL-2.0-only
# R oracle (metafor 5.3-4; simulated data, and dat.bcg for the rma.glmm fit) for runtests_gap3_core.jl: anova(X=) with numeric dfs, predict.rma for
# rma.mv (prediction interval types, two '~ inner | outer' terms, newvi, hetvar), ranef / cooks.distance / dfbetas for
# rma.mv with an R argument, two terms, GEN / GDIAG and spatial structures, vif (reestimate, sim) and dist="gcd".
# Run: Rscript make_gap3_core.R  (from this directory)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages(library(metafor)); library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80)
set.seed(20261130)
k <- 30
dat <- data.frame(study = rep(1:10, each = 3), id = 1:k, arm = rep(c("a","b","c"), 10),
                  out = rep(c("p","q","p","q","p","q"), 5), const = 1,
                  x1 = round(rnorm(k), 3), x2 = round(runif(k, 0, 3), 3),
                  lon = round(runif(k, -120, 30), 2), lat = round(runif(k, -40, 60), 2),
                  vi = round(runif(k, 0.02, 0.15), 4))
dat$x3 <- round(0.6 * dat$x1 + rnorm(k, 0, 0.6), 3)
u <- rnorm(10, 0, 0.3)
dat$yi <- round(0.2 + 0.25 * dat$x1 + u[dat$study] + rnorm(k, 0, sqrt(0.03 + dat$vi)), 4)
Rm <- 0.4^abs(outer(1:10, 1:10, "-")); dimnames(Rm) <- list(1:10, 1:10)
cap <- function(x, ...) paste(capture.output(print(x, ...)), collapse = "\n")
num <- function(x) { x <- unname(c(x)); as.numeric(x) }
pr <- function(p) list(pred = num(p$pred), se = num(p$se), ci.lb = num(p$ci.lb), ci.ub = num(p$ci.ub),
                       pi.lb = num(p$pi.lb), pi.ub = num(p$pi.ub))
out <- list()

# ---- anova(X=) with numeric (non-whole) dfs
fd <- rma.mv(yi, vi, mods = ~ x1, random = ~ 1 | study/id, data = dat, test = "t", dfs = c(10.5, 8.25))
a1 <- anova(fd, X = rbind(c(1, 0), c(1, 1)))
a2 <- anova(fd, X = c(1, 2))
out$anova <- list(a1 = list(QM = a1$QM, QMp = a1$QMp, QMdf = a1$QMdf, pval = num(a1$pval), text = cap(a1)),
                  a2 = list(QM = a2$QM, QMp = a2$QMp, QMdf = a2$QMdf, pval = num(a2$pval), text = cap(a2)))

# ---- predict for rma.mv
out$pred <- list(
   riley  = pr(predict(fd, pi.type = "riley")),
   t      = pr(predict(fd, pi.type = "t")),
   t7     = pr(predict(fd, pi.type = "t7")),
   simple = pr(predict(fd, pi.type = "simple")),
   new_riley = pr(predict(fd, newmods = c(-1, 0, 1), pi.type = "riley")),
   newvi  = pr(predict(fd, newmods = c(-1, 0, 1), newvi = c(0.02, 0.05, 0.1))),
   hetvar = pr(predict(fd, newmods = c(-1, 0, 1), hetvar = 0.07)))
f2 <- rma.mv(yi, vi, mods = ~ x1, random = list(~ arm | study, ~ out | study), struct = c("DIAG", "DIAG"), data = dat)
out$fit2 <- list(beta = num(f2$beta), tau2 = num(f2$tau2), gamma2 = num(f2$gamma2), ll = num(logLik(f2)))
out$pred2 <- list(
   fitted = pr(predict(f2)),
   new    = pr(predict(f2, newmods = c(0, 1), tau2.levels = c("a", "c"), gamma2.levels = c("p", "q"))),
   new1   = pr(predict(f2, newmods = 0.5, tau2.levels = "b", gamma2.levels = "q", newvi = 0.05)),
   newna  = pr(predict(f2, newmods = c(0, 1))),
   hetvar = pr(predict(f2, newmods = c(0, 1), hetvar = c(0.1, 0.2))),
   riley  = pr(predict(f2, newmods = c(0, 1), tau2.levels = c("a", "c"), gamma2.levels = c("p", "q"), pi.type = "riley")))

# ---- ranef / cooks.distance / dfbetas
rf <- function(f) {
   r <- ranef(f)
   if (is.matrix(r)) return(list(matrix = list(names = rownames(r), cols = colnames(r), value = unname(r))))
   lapply(r, function(d) list(names = rownames(d), intrcpt = num(d$intrcpt), se = num(d$se), pi.lb = num(d$pi.lb), pi.ub = num(d$pi.ub)))
}
infl <- function(f) list(cook = num(cooks.distance(f)), cookcl = num(cooks.distance(f, cluster = dat$study)),
                         dfb = unname(as.matrix(dfbetas(f, cluster = dat$study))))
fR   <- rma.mv(yi, vi, mods = ~ x1, random = ~ 1 | study, R = list(study = Rm), data = dat)
fgen <- rma.mv(yi, vi, mods = ~ x1, random = ~ x1 | study, struct = "GEN", data = dat)
fgd  <- rma.mv(yi, vi, mods = ~ x1, random = ~ x1 | study, struct = "GDIAG", data = dat)
fsp  <- rma.mv(yi, vi, mods = ~ x1, random = ~ lon + lat | const, struct = "SPEXP", data = dat)
fgcd <- rma.mv(yi, vi, mods = ~ x1, random = ~ lon + lat | const, struct = "SPEXP", dist = "gcd", data = dat)
fit <- function(f) list(beta = num(f$beta), se = num(f$se), sigma2 = num(f$sigma2), tau2 = num(f$tau2), rho = num(f$rho),
                        gamma2 = num(f$gamma2), ll = num(logLik(f)))
out$fits <- list(R = fit(fR), gen = fit(fgen), gdiag = fit(fgd), sp = fit(fsp), gcd = fit(fgcd))
out$ranef <- list(R = rf(fR), two = rf(f2), gen = rf(fgen), gdiag = rf(fgd), sp = rf(fsp), gcd = rf(fgcd))
out$infl <- list(R = infl(fR), two = infl(f2), sp = infl(fsp))
out$gcd_dist <- unname(sp::spDists(cbind(dat$lon, dat$lat)[1:6, ], longlat = TRUE))

# ---- vif
fv  <- rma.mv(yi, vi, mods = ~ x1 + x3 + arm, random = ~ 1 | study/id, data = dat)
fu  <- rma(yi, vi, mods = ~ x1 + x3 + arm, data = dat)
fls <- rma(yi, vi, mods = ~ x1 + x3, scale = ~ x1 + x3 + x2, data = dat)
vv <- function(v) if (is.null(v$vifs)) list(beta = vv(v$beta), alpha = vv(v$alpha)) else
   list(vifs = num(v$vifs), prop = if (is.null(v$prop)) NULL else num(v$prop), sim = if (is.null(v$sim)) NULL else unname(unclass(v$sim)) + 0)
out$vif <- list(
   mv        = vv(vif(fv)),
   mv_re     = vv(vif(fv, reestimate = TRUE)),
   mv_btt_re = vv(vif(fv, btt = 4:5, reestimate = TRUE)),
   mv_sim    = vv(vif(fv, sim = 20, seed = 1234)),
   mv_sim_re = vv(vif(fv, sim = 20, seed = 1234, reestimate = TRUE)),
   uni_sim   = vv(vif(fu, sim = 20, seed = 1234)),
   uni_sim_re = vv(vif(fu, sim = 20, seed = 1234, reestimate = TRUE)),
   ls        = vv(vif(fls)),
   ls_re     = vv(vif(fls, reestimate = TRUE)),
   ls_sim    = vv(vif(fls, sim = 20, seed = 1234)))
out$vif_text <- list(mv_sim = cap(vif(fv, sim = 20, seed = 1234)), ls_sim = cap(vif(fls, sim = 20, seed = 1234)))
fuk <- rma(yi, vi, mods = ~ x1 + x3 + arm, data = dat, test = "knha")
fvt <- rma.mv(yi, vi, mods = ~ x1 + x3 + arm, random = ~ 1 | study/id, data = dat, test = "t")
out$vif_table <- list(uni = cap(vif(fu, table = TRUE)), uni_knha = cap(vif(fuk, table = TRUE)), mv = cap(vif(fv, table = TRUE)),
                      mv_t = cap(vif(fvt, table = TRUE)), ls = cap(vif(fls, table = TRUE)),
                      uni_sim = cap(vif(fu, table = TRUE, sim = 20, seed = 1234)),
                      # the two parts printed on their own: print.vif.rma() of the whole object passes the already expanded
                      # digits on, and the p-values then print with one digit ("<.1"); see POSSIBLE-R-ISSUES.md
                      ls_beta = cap(vif(fls, table = TRUE)$beta), ls_alpha = cap(vif(fls, table = TRUE)$alpha))
out$fls <- list(beta = num(fls$beta), alpha = num(fls$alpha))

# ---- factor() in the 'random' formula
ff1 <- rma.mv(yi, vi, mods = ~ x1, random = ~ factor(arm) | factor(study), struct = "CS", data = dat)
ff2 <- rma.mv(yi, vi, mods = ~ x1, random = ~ 1 | factor(study)/id, data = dat)
ff0 <- rma.mv(yi, vi, mods = ~ x1, random = ~ 1 | study/id, data = dat)
out$factor <- list(f1 = fit(ff1), f2 = fit(ff2), f0 = fit(ff0), s_names = ff2$s.names, g_names = ff1$g.names, r1 = rf(ff1), r2 = rf(ff2))

# ---- vif for rma.glmm (dat.bcg)
bcg <- dat.bcg
fg <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, mods = ~ ablat + year + alloc, data = bcg, model = "UM.FS")
err <- function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))
out$vif_glmm <- list(beta = num(fg$beta), default = num(vif(fg)$vifs), btt = num(vif(fg, btt = 4:5)$vifs),
                     btt_list = num(vif(fg, btt = list(2, 4:5))$vifs), btt_str = num(vif(fg, btt = "alloc")$vifs),
                     table_text = cap(vif(fg, table = TRUE)), btt_text = cap(vif(fg, btt = 4:5)),
                     err_sim = err(vif(fg, sim = 10)), err_re = err(vif(fg, reestimate = TRUE)))
bcgl <- list(tpos = bcg$tpos, tneg = bcg$tneg, cpos = bcg$cpos, cneg = bcg$cneg, ablat = bcg$ablat, year = bcg$year, alloc = bcg$alloc)

write_json(list(bcg = bcgl, data = dat, Rm = unname(Rm), out = out), "gap3_core.json", digits = NA, auto_unbox = TRUE, na = "string")
cat("ok\n")
