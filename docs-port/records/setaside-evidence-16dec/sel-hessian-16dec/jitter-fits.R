# Fresh R oracle for the FITS lane of the Julia port (rma.uni, rma.ls, rma.mv, rma.glmm, selmodel, robust, permutest, profile, regtest,
# confint, anova, predict).  REAL R, metafor 5.3.4.   Phase 2, 3 Dec 2026.
# Run: ORACLE_LIB=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make-jl-fits.R   (writes oracle-jl-fits.json beside it)
# Model spec {id, kind (uni|mv|glmm|sel|rob), data, args, raw?, base?}; argument "@col" = column of the data set, "~..." = formula,
# {.mat: rows} = matrix.  Case {id, group, fit, fn, args, of?, others?}.  Tolerances are fixed in run-jl-fits.jl BEFORE the run.
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages({library(metafor); library(metadat); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80, digits = 7)
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
dfof <- function(d) as.data.frame(d, stringsAsFactors = FALSE)

## ------------------------------------------------------------------ data
DS <- list()
b <- dat.bcg; eb <- escalc("OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = b)
DS$bcg <- list(trial = b$trial, author = b$author, year = b$year, ai = b$tpos, bi = b$tneg, ci = b$cpos, di = b$cneg, ablat = b$ablat,
               alloc = b$alloc, yi = as.numeric(eb$yi), vi = as.numeric(eb$vi), sei = sqrt(as.numeric(eb$vi)),
               ni = b$tpos + b$tneg + b$cpos + b$cneg, slab = paste(b$author, b$year),
               cl = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 5, 5), wt = rep(c(1, 2, 3, 4, 5), length.out = 13))
DS$bcgna <- DS$bcg; DS$bcgna$yi[3] <- NA; DS$bcgna$ablat[5] <- NA; DS$bcgna$ai[4] <- NA; DS$bcgna$ni[2] <- NA
DS$single <- lapply(DS$bcg, function(v) v[1])
DS$two <- lapply(DS$bcg, function(v) v[1:2])
DS$three <- lapply(DS$bcg, function(v) v[1:3])
m <- dat.molloy2014; em <- escalc("ZCOR", ri = ri, ni = ni, data = m)
DS$mol <- list(yi = as.numeric(em$yi), vi = as.numeric(em$vi), ni = m$ni, slab = paste(m$authors, m$year), quality = m$quality)
k <- dat.konstantopoulos2011
DS$kon <- list(district = k$district, school = k$school, study = k$study, year = k$year, yi = as.numeric(k$yi), vi = as.numeric(k$vi),
               ni = rep(100, nrow(k)))
h <- dat.hart1999
DS$hart <- list(x1i = h$x1i, x2i = h$x2i, t1i = h$t1i, t2i = h$t2i, year = h$year)
DS$cnt <- list(ai = c(0, 2, 5, 0, 3, 7, 1, 0), bi = c(40, 38, 25, 30, 47, 33, 29, 20), ci = c(3, 0, 4, 2, 6, 1, 0, 0), di = c(37, 40, 26, 28, 44, 39, 31, 20))
be <- dat.berkey1998
Vl <- lapply(split(be[c("v1i", "v2i")], be$trial), as.matrix)
DS$berkey <- list(trial = be$trial, outcome = be$outcome, yi = be$yi, vi = be$vi, ni = be$ni)
VB <- as.matrix(bldiag(Vl))
## ---- JITTER BLOCK (lane JD, 16 Dec 2026; the rest is make-jl-fits.R of jl-fits-j24 unchanged) ----
.A <- commandArgs(TRUE); SEED <- as.integer(.A[1]); REL <- as.numeric(.A[2]); OUTF <- .A[3]
jit <- function(x) x * (1 + REL * runif(length(x), -1, 1))
KEEP <- c("U_REML","U_FE","U_m_REML","U_small","S_step3","S_step_fe","S_step_mods","S_beta_small")
WANT <- readLines(file.path(dirname(OUTF), "..", "failing-ids.txt"))
## edge data first (so the jitter reaches smallk)
## edge data
DS$ties <- list(yi = c(0.2, 0.2, 0.5, 0.5, 0.5, 0.9, 0.9, 0.1), vi = c(0.04, 0.04, 0.09, 0.09, 0.04, 0.16, 0.16, 0.04), x = c(1, 1, 2, 2, 3, 3, 4, 4))
DS$zerov <- list(yi = c(0.3, 0.5, 0.1, 0.8, 0.4), vi = c(0.05, 0, 0.1, 0.07, 0.02))
DS$same <- list(yi = rep(0.3, 6), vi = c(0.05, 0.04, 0.06, 0.05, 0.07, 0.03))
DS$equalvi <- list(yi = c(0.1, 0.5, 0.3, 0.9, 0.2, 0.7), vi = rep(0.04, 6))
DS$negvi <- list(yi = c(0.3, 0.5, 0.1), vi = c(0.05, -0.02, 0.1))
DS$badlen <- list(yi = c(0.3, 0.5, 0.1, 0.4), vi = c(0.05, 0.02, 0.1))
DS$allna <- list(yi = c(NA, NA, NA), vi = c(0.1, 0.2, 0.3))
DS$smallk <- list(x = c(1, 2, 3, 4, 5, 6, 7, 8), yi = c(0.31, 0.12, 0.55, 0.42, 0.08, 0.66, 0.27, 0.49), vi = c(0.05, 0.08, 0.04, 0.06, 0.09, 0.03, 0.07, 0.05))

if (SEED > 0) { set.seed(SEED)
  DS$bcg$yi <- jit(DS$bcg$yi); DS$bcg$vi <- jit(DS$bcg$vi); DS$bcg$sei <- sqrt(DS$bcg$vi)      # bcg: yi, vi (sei re-derived); ablat, year, ai.. are integers
  DS$smallk$yi <- jit(DS$smallk$yi); DS$smallk$vi <- jit(DS$smallk$vi)                          # smallk: x is integer
}
## ------------------------------------------------------------------ models
M <- list()
mk <- function(id, kind, data, args = list(), raw = FALSE, base = NULL) M[[length(M) + 1]] <<- list(id = id, kind = kind, data = data, args = args, raw = raw, base = base)
for (me in c("FE", "EE", "CE", "HS", "HSk", "HE", "DL", "DLIT", "SJ", "SJIT", "ML", "REML", "EB", "PM", "PMM")) mk(paste0("U_", me), "uni", "bcg", list(method = me))
mk("U_GENQ", "uni", "bcg", list(method = "GENQ", weights = "@wt"))
for (me in c("REML", "ML", "DL", "HE", "PM", "SJ", "EB", "HS")) mk(paste0("U_m_", me), "uni", "bcg", list(method = me, mods = "~ ablat"))
for (me in c("REML", "DL", "HE")) mk(paste0("U_m2_", me), "uni", "bcg", list(method = me, mods = "~ ablat + year"))
mk("U_alloc", "uni", "bcg", list(method = "REML", mods = "~ alloc"))
mk("U_allocint", "uni", "bcg", list(method = "ML", mods = "~ ablat * year"))
mk("U_knha", "uni", "bcg", list(method = "REML", test = "knha"))
mk("U_knha_DL", "uni", "bcg", list(method = "DL", test = "knha"))
mk("U_knha_FE", "uni", "bcg", list(method = "FE", test = "knha"))
mk("U_knha_m", "uni", "bcg", list(method = "REML", mods = "~ ablat", test = "knha"))
mk("U_knha_m2", "uni", "bcg", list(method = "ML", mods = "~ ablat + year", test = "knha"))
mk("U_t", "uni", "bcg", list(method = "REML", test = "t"))
mk("U_t_m", "uni", "bcg", list(method = "ML", mods = "~ ablat", test = "t"))
mk("U_adhoc", "uni", "bcg", list(method = "REML", test = "adhoc"))
mk("U_unw", "uni", "bcg", list(method = "REML", weighted = FALSE))
mk("U_unw_m", "uni", "bcg", list(method = "DL", weighted = FALSE, mods = "~ ablat"))
mk("U_unw_knha", "uni", "bcg", list(method = "REML", weighted = FALSE, test = "knha"))
mk("U_noint", "uni", "bcg", list(method = "REML", mods = "~ ablat - 1"))
mk("U_noint_knha", "uni", "bcg", list(method = "REML", mods = "~ ablat - 1", test = "knha"))
mk("U_noint_alloc", "uni", "bcg", list(method = "DL", mods = "~ alloc - 1"))
mk("U_interceptF", "uni", "bcg", list(method = "REML", mods = "~ ablat", intercept = FALSE))
mk("U_ni", "uni", "bcg", list(method = "REML", ni = "@ni"))
mk("U_ni_m", "uni", "bcg", list(method = "REML", mods = "~ ablat", ni = "@ni"))
mk("U_sei", "uni", "bcg", list(method = "REML", sei = "@sei"))
mk("U_slab", "uni", "bcg", list(method = "REML", slab = "@slab"))
mk("U_subset", "uni", "bcg", list(method = "REML", subset = c(1, 2, 3, 5, 8, 9, 11, 12)))
mk("U_subset_m", "uni", "bcg", list(method = "REML", mods = "~ ablat", subset = c(1, 2, 3, 5, 8, 9, 11, 12)))
mk("U_lvl90", "uni", "bcg", list(method = "REML", level = 90))
mk("U_tau2fix", "uni", "bcg", list(method = "REML", tau2 = 0.1))
mk("U_tau2fix0", "uni", "bcg", list(method = "REML", tau2 = 0))
mk("U_btt", "uni", "bcg", list(method = "REML", mods = "~ ablat + year", btt = 3))
mk("U_na", "uni", "bcgna", list(method = "REML", mods = "~ ablat"))
mk("U_na_int", "uni", "bcgna", list(method = "REML"))
mk("U_na_ni", "uni", "bcgna", list(method = "REML", ni = "@ni"))
mk("U_na_fe", "uni", "bcgna", list(method = "FE"))
mk("U_zcor", "uni", "mol", list(method = "REML"))
mk("U_zcor_m", "uni", "mol", list(method = "REML", mods = "~ quality"))
for (me in c("FE", "REML", "DL")) mk(paste0("U_one_", me), "uni", "single", list(method = me))
for (me in c("FE", "REML", "DL", "HE", "ML", "SJ")) mk(paste0("U_two_", me), "uni", "two", list(method = me))
mk("U_three_m", "uni", "three", list(method = "REML", mods = "~ ablat"))
mk("U_two_m", "uni", "two", list(method = "REML", mods = "~ ablat"))
for (me in c("FE", "REML", "DL", "PM")) mk(paste0("U_ties_", me), "uni", "ties", list(method = me))
mk("U_ties_m", "uni", "ties", list(method = "REML", mods = "~ x"))
for (me in c("FE", "REML", "DL")) mk(paste0("U_zerov_", me), "uni", "zerov", list(method = me))
for (me in c("FE", "REML", "DL", "HE", "SJ", "PM")) mk(paste0("U_same_", me), "uni", "same", list(method = me))
for (me in c("REML", "DL", "SJ", "HS")) mk(paste0("U_eqvi_", me), "uni", "equalvi", list(method = me))
mk("U_small", "uni", "smallk", list(method = "REML"))
mk("U_small_ml", "uni", "smallk", list(method = "ML"))
mk("U_small_m", "uni", "smallk", list(method = "REML", mods = "~ x"))
## error paths (R's own error text is the reference)
mk("E_method", "uni", "bcg", list(method = "XX"))
mk("E_test", "uni", "bcg", list(method = "REML", test = "foo"))
mk("E_negvi", "uni", "negvi", list(method = "REML"))
mk("E_badlen", "uni", "badlen", list(method = "REML"), raw = TRUE)
mk("E_allna", "uni", "allna", list(method = "REML"))
mk("E_tau2neg", "uni", "bcg", list(method = "REML", tau2 = -1))
mk("E_wtlen", "uni", "bcg", list(method = "REML", weights = c(1, 2, 3)))
mk("E_GENQnow", "uni", "bcg", list(method = "GENQ"))
mk("E_level", "uni", "bcg", list(method = "REML", level = 150))
mk("E_btt", "uni", "bcg", list(method = "REML", mods = "~ ablat", btt = 5))
mk("E_noyi", "uni", "bcg", list(method = "REML", vi = "@vi"), raw = TRUE)
## location-scale
mk("L_re", "uni", "bcg", list(method = "REML", scale = "~ ablat"))
mk("L_ml", "uni", "bcg", list(method = "ML", scale = "~ ablat"))
mk("L_m_re", "uni", "bcg", list(method = "REML", mods = "~ ablat", scale = "~ ablat"))
mk("L_m_ml", "uni", "bcg", list(method = "ML", mods = "~ ablat", scale = "~ year"))
mk("L_m2", "uni", "bcg", list(method = "REML", mods = "~ ablat + year", scale = "~ ablat + year"))
mk("L_knha", "uni", "bcg", list(method = "REML", mods = "~ ablat", scale = "~ ablat", test = "knha"))
mk("L_t", "uni", "bcg", list(method = "REML", mods = "~ ablat", scale = "~ ablat", test = "t"))
mk("L_id", "uni", "bcg", list(method = "REML", scale = "~ ablat", link = "identity"))
mk("L_id_ml", "uni", "bcg", list(method = "ML", mods = "~ ablat", scale = "~ year", link = "identity"))
mk("L_int", "uni", "bcg", list(method = "REML", scale = "~ 1"))
mk("L_na", "uni", "bcgna", list(method = "REML", mods = "~ ablat", scale = "~ year"))
mk("L_zcor", "uni", "mol", list(method = "REML", scale = "~ quality"))
mk("L_lvl90", "uni", "bcg", list(method = "REML", mods = "~ ablat", scale = "~ ablat", level = 90))
mk("L_FE", "uni", "bcg", list(method = "FE", scale = "~ ablat"))
mk("L_one", "uni", "single", list(method = "REML", scale = "~ 1"))
## multilevel / multivariate
mk("V_nest", "mv", "kon", list(random = "~ 1 | district/school", method = "REML"))
mk("V_nest_ml", "mv", "kon", list(random = "~ 1 | district/school", method = "ML"))
mk("V_nest_mods", "mv", "kon", list(random = "~ 1 | district/school", method = "REML", mods = "~ year"))
mk("V_nest_t", "mv", "kon", list(random = "~ 1 | district/school", method = "REML", mods = "~ year", test = "t"))
mk("V_nest_knha", "mv", "kon", list(random = "~ 1 | district/school", method = "REML", test = "knha"))
mk("V_nest_noint", "mv", "kon", list(random = "~ 1 | district/school", method = "REML", mods = "~ year - 1"))
mk("V_cross", "mv", "kon", list(random = c("~ 1 | district", "~ 1 | school"), method = "REML"))
mk("V_cross_ml", "mv", "kon", list(random = c("~ 1 | district", "~ 1 | school"), method = "ML"))
mk("V_obs", "mv", "kon", list(random = c("~ 1 | district", "~ 1 | study"), method = "REML"))
mk("V_fe", "mv", "kon", list(method = "FE"))
mk("V_fixsig", "mv", "kon", list(random = "~ 1 | district/school", method = "REML", sigma2 = c(0.1, 0.05)))
mk("V_slope", "mv", "kon", list(random = "~ year | district", struct = "GEN", method = "REML"))
mk("V_W", "mv", "kon", list(random = "~ 1 | district/school", method = "REML", W = "@vi"))
mk("V_wt", "mv", "kon", list(random = "~ 1 | district/school", method = "REML", W = "@ni"))
mk("V_slab", "mv", "bcg", list(random = "~ 1 | trial", method = "REML", slab = "@slab"))
mk("V_subset", "mv", "bcg", list(random = "~ 1 | trial", method = "REML", subset = c(1, 2, 3, 5, 8, 9, 11, 12)))
mk("V_na", "mv", "bcgna", list(random = "~ 1 | trial", method = "REML", mods = "~ ablat"))
mk("V_bcg", "mv", "bcg", list(random = "~ 1 | trial", method = "REML", mods = "~ ablat"))
mk("V_bcg_one", "mv", "single", list(random = "~ 1 | trial", method = "REML"))
for (st in c("UN", "CS", "HCS", "AR", "HAR", "ID", "DIAG"))
  mk(paste0("V_bk_", st), "mv", "berkey", list(V = ".VB", random = "~ outcome | trial", struct = st, mods = "~ outcome - 1", method = "REML"))
for (st in c("UN", "CS", "HCS")) mk(paste0("V_bk_ml_", st), "mv", "berkey", list(V = ".VB", random = "~ outcome | trial", struct = st, mods = "~ outcome - 1", method = "ML"))
mk("V_bk_cs_rho", "mv", "berkey", list(V = ".VB", random = "~ outcome | trial", struct = "CS", mods = "~ outcome - 1", method = "REML", rho = 0.5))
mk("V_bk_un_t", "mv", "berkey", list(V = ".VB", random = "~ outcome | trial", struct = "UN", mods = "~ outcome - 1", method = "REML", test = "t"))
mk("V_bk_un_knha", "mv", "berkey", list(V = ".VB", random = "~ outcome | trial", struct = "UN", mods = "~ outcome - 1", method = "REML", test = "knha"))
mk("V_bk_un_int", "mv", "berkey", list(V = ".VB", random = "~ outcome | trial", struct = "UN", mods = "~ outcome", method = "REML"))
mk("V_bk_two", "mv", "berkey", list(V = ".VB", random = c("~ outcome | trial", "~ 1 | trial"), struct = c("UN", "ID"), mods = "~ outcome - 1", method = "REML"))
mk("E_mv_nov", "mv", "kon", list(random = "~ 1 | district", method = "XX"))
mk("E_mv_struct", "mv", "berkey", list(V = ".VB", random = "~ outcome | trial", struct = "FOO", mods = "~ outcome - 1"))
mk("E_mv_test", "mv", "kon", list(random = "~ 1 | district", test = "bar"))
## glmm
for (md in c("UM.FS", "UM.RS", "CM.AL", "CM.EL")) mk(paste0("G_", md), "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = md))
mk("G_mods_FS", "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "UM.FS", mods = "~ ablat"))
mk("G_mods_AL", "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "CM.AL", mods = "~ ablat"))
mk("G_fe", "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "UM.FS", method = "FE"))
mk("G_FS_t", "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "UM.FS", test = "t"))
mk("G_FS_cnt", "glmm", "cnt", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "UM.FS"))
mk("G_AL_cnt", "glmm", "cnt", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "CM.AL"))
mk("G_IRR_FS", "glmm", "hart", list(x1i = "@x1i", x2i = "@x2i", t1i = "@t1i", t2i = "@t2i", measure = "IRR", model = "UM.FS"))
mk("G_IRR_RS", "glmm", "hart", list(x1i = "@x1i", x2i = "@x2i", t1i = "@t1i", t2i = "@t2i", measure = "IRR", model = "UM.RS"))
mk("G_IRR_EL", "glmm", "hart", list(x1i = "@x1i", x2i = "@x2i", t1i = "@t1i", t2i = "@t2i", measure = "IRR", model = "CM.EL"))
mk("G_FS_lvl90", "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "UM.FS", level = 90))
mk("E_glmm_model", "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "OR", model = "XX"))
mk("E_glmm_measure", "glmm", "bcg", list(ai = "@ai", bi = "@bi", ci = "@ci", di = "@di", measure = "RR", model = "UM.FS"))
## selection models
sm <- function(id, base, args) mk(id, "sel", NULL, args, base = base)
for (ty in c("beta", "halfnorm", "negexp", "logistic", "power", "negexppow")) sm(paste0("S_", ty), "U_REML", list(type = ty))
sm("S_step05", "U_REML", list(type = "stepfun", steps = 0.05))
sm("S_step3", "U_REML", list(type = "stepfun", steps = c(0.025, 0.5, 1)))
sm("S_step2sided", "U_REML", list(type = "stepfun", steps = c(0.05, 0.5, 1), alternative = "two.sided"))
sm("S_step_less", "U_REML", list(type = "stepfun", steps = c(0.05, 1), alternative = "less"))
sm("S_step_ml", "U_ML", list(type = "stepfun", steps = 0.05))
sm("S_step_mods", "U_m_REML", list(type = "stepfun", steps = 0.05))
sm("S_beta_mods", "U_m_REML", list(type = "beta"))
sm("S_halfnorm_two", "U_REML", list(type = "halfnorm", alternative = "two.sided"))
sm("S_beta_delta0", "U_REML", list(type = "beta", delta = c(1, 1)))
sm("S_step_fe", "U_FE", list(type = "stepfun", steps = 0.05))
sm("S_beta_dl", "U_DL", list(type = "beta"))
sm("S_step_lvl90", "U_lvl90", list(type = "stepfun", steps = 0.05))
sm("S_beta_small", "U_small", list(type = "beta"))
sm("E_sel_type", "U_REML", list(type = "foo"))
sm("E_sel_steps", "U_REML", list(type = "stepfun", steps = c(0.5, 0.2)))
## robust (cluster-robust; clubSandwich is not installed, so only the default sandwich)
rb <- function(id, base, args) mk(id, "rob", NULL, args, base = base)
rb("R_uni", "U_REML", list(cluster = "@cl"))
rb("R_uni_noadj", "U_REML", list(cluster = "@cl", adjust = FALSE))
rb("R_uni_m", "U_m_REML", list(cluster = "@cl"))
rb("R_uni_m2", "U_m2_REML", list(cluster = "@cl"))
rb("R_uni_fe", "U_FE", list(cluster = "@cl"))
rb("R_uni_ml", "U_m_ML", list(cluster = "@cl"))
rb("R_uni_dl", "U_DL", list(cluster = "@cl"))
rb("R_uni_noint", "U_noint", list(cluster = "@cl"))
rb("R_uni_trial", "U_REML", list(cluster = "@trial"))
rb("R_uni_one", "U_REML", list(cluster = "@trial", adjust = FALSE))
rb("R_mv_nest", "V_nest", list(cluster = "@district"))
rb("R_mv_mods", "V_nest_mods", list(cluster = "@district"))
rb("R_mv_noadj", "V_nest_mods", list(cluster = "@district", adjust = FALSE))
rb("R_mv_cross", "V_cross", list(cluster = "@district"))
rb("R_bk", "V_bk_UN", list(cluster = "@trial"))
rb("R_bk_cs", "V_bk_CS", list(cluster = "@trial"))
rb("E_rob_len", "U_REML", list(cluster = c(1, 2, 3)))
rb("E_rob_ls", "L_re", list(cluster = "@cl"))
M <- Filter(function(m) m$id %in% KEEP, M)
MID <- sapply(M, `[[`, "id")

capt <- function(expr) { w <- character(0)
  r <- tryCatch(withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }), error = function(e) e)
  list(r = r, w = w) }
cvtarg <- function(v, d, key = "") {
  if (is.character(v) && length(v) == 1 && v == ".VB") return(VB)
  if (is.character(v) && length(v) == 1 && startsWith(v, "@")) return(d[[substring(v, 2)]])
  if (key == "random") { fl <- lapply(v, as.formula); return(if (length(fl) == 1) fl[[1]] else fl) }
  if (is.character(v) && length(v) == 1 && startsWith(v, "~")) return(as.formula(v))
  v
}
FITS <- list(); FITERR <- list(); FITWARN <- list()
mkfit <- function(m) {
  if (m$kind == "sel") return(do.call(selmodel, c(list(FITS[[m$base]]), lapply(m$args, cvtarg, d = list()))))
  if (m$kind == "rob") { d <- dfof(DS[[FITS[[m$base]]$.data]]); a <- m$args; a$cluster <- cvtarg(a$cluster, d)
    return(do.call(robust, c(list(FITS[[m$base]]), a))) }
  dd <- DS[[m$data]]
  d <- if (isTRUE(m$raw)) dd else dfof(dd)
  a <- Map(function(v, k) cvtarg(v, d, k), m$args, names(m$args))
  r <- switch(m$kind,
    uni = if (isTRUE(m$raw)) { if (m$id == "E_noyi") do.call(rma, c(list(vi = d$vi), a[setdiff(names(a), "vi")])) else do.call(rma, c(list(yi = d$yi, vi = d$vi), a)) } else do.call(rma, c(list(yi = d$yi, vi = d$vi, data = d), a)),
    mv = { V <- if (!is.null(a$V)) a$V else d$vi; a$V <- NULL; do.call(rma.mv, c(list(yi = d$yi, V = V, data = d), a)) },
    glmm = do.call(rma.glmm, c(list(data = d), a)))
  r
}
## the data set name travels with the fit (robust needs the cluster column of the base fit's data)
DATAOF <- setNames(lapply(M, function(m) if (m$kind %in% c("sel", "rob")) NULL else m$data), MID)
for (m in M) {
  if (getOption("na.action") != "na.omit") cat("NAACTION-CONTAMINATED before model", m$id, getOption("na.action"), "\n", file = stderr()); options(na.action = "na.omit")
  base <- m$base; if (!is.null(base) && is.null(FITS[[base]])) { FITERR[[m$id]] <- paste0("base fit '", base, "' failed"); next }
  t0 <- Sys.time(); r <- capt({ x <- mkfit(m); x }); cat("FIT", m$id, round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n", file = stderr())
  if (inherits(r$r, "error")) FITERR[[m$id]] <- conditionMessage(r$r) else { FITS[[m$id]] <- r$r; DATAOF[[m$id]] <- if (is.null(m$base)) m$data else DATAOF[[m$base]] }
  FITWARN[[m$id]] <- length(r$w)
}
## robust() needs the data set of the base fit: patch (second pass) -- the first pass above used .data, which is not stored on fits
for (m in M) if (m$kind == "rob") { FITS[[m$id]] <- NULL; FITERR[[m$id]] <- NULL
  base <- m$base
  if (is.null(FITS[[base]])) { FITERR[[m$id]] <- paste0("base fit '", base, "' failed"); next }
  d <- dfof(DS[[DATAOF[[base]]]]); a <- m$args; a$cluster <- cvtarg(a$cluster, d)
  r <- capt(do.call(robust, c(list(FITS[[base]]), a)))
  if (inherits(r$r, "error")) FITERR[[m$id]] <- conditionMessage(r$r) else { FITS[[m$id]] <- r$r; DATAOF[[m$id]] <- DATAOF[[base]] }
  FITWARN[[m$id]] <- length(r$w) }

## ------------------------------------------------------------------ cases
CS <- list()
K <- function(id, group, fit, fn, args = list(), of = NULL, others = NULL) CS[[length(CS) + 1]] <<- list(id = id, group = group, fit = fit, fn = fn, args = args, of = of, others = others)
mat <- function(rows) list(.mat = rows)
OK <- names(FITS)                    # fits R could build
has <- function(id) id %in% OK
core <- c("fit", "coef", "vcov", "fitted", "residuals", "weights", "logLik", "AIC", "BIC", "nobs", "df.residual", "deviance", "fitstats",
          "predict", "confint", "anova", "print", "summary")
grp_of <- function(id) { p <- substr(id, 1, 2)
  switch(p, U_ = "fits_uni", E_ = "fits_errors", L_ = "fits_ls", V_ = "fits_mv", G_ = "fits_glmm", S_ = "fits_selmodel", R_ = "fits_robust", "other") }
for (id in MID) { ops <- core
  if (grepl("^(U_|L_|V_)", id)) ops <- c(ops, "ranef", "blup")
  if (startsWith(id, "R_") || startsWith(id, "S_")) ops <- setdiff(ops, c("fitted", "residuals", "weights", "logLik", "AIC", "BIC", "deviance", "fitstats", "nobs", "df.residual"))
  if (startsWith(id, "E_") && !(id %in% names(FITERR))) next    # an error-path model that R did fit is only a fit case
  if (startsWith(id, "E_")) ops <- "fit"
  if (id == "V_bk_two") ops <- setdiff(ops, "confint")   # R's confint() on this fit grew past 8 GB and was stopped: not covered
  for (fn in ops) K(paste(id, fn, sep = "/"), grp_of(id), id, fn) }
## variants on a subset of fits
for (id in c("U_REML", "U_DL", "U_m_REML", "U_m2_REML", "U_knha_m", "U_na", "U_noint")) {
  g <- "infer_methods"
  K(paste0(id, "/predict-lvl90"), g, id, "predict", list(level = 90))
  K(paste0(id, "/predict-exp"), g, id, "predict", list(transf = "exp"))
  K(paste0(id, "/confint-lvl90"), g, id, "confint", list(level = 90))
  K(paste0(id, "/confint-fixed"), g, id, "confint", list(fixed = TRUE))
  K(paste0(id, "/vcov-obs"), g, id, "vcov", list(type = "obs"))
  K(paste0(id, "/vcov-resid"), g, id, "vcov", list(type = "resid"))
  K(paste0(id, "/residuals-rstandard"), g, id, "residuals", list(type = "rstandard"))
  K(paste0(id, "/residuals-pearson"), g, id, "residuals", list(type = "pearson"))
  K(paste0(id, "/weights-matrix"), g, id, "weights", list(type = "matrix"))
  K(paste0(id, "/fitted-napass"), g, id, "fitted", list(na.action = "na.pass"))
  K(paste0(id, "/summary-digits"), g, id, "summary", list(digits = 2))
  K(paste0(id, "/print-digits"), g, id, "print", list(digits = 2))
}
K("U_m_REML/predict-newmods", "infer_methods", "U_m_REML", "predict", list(newmods = mat(list(list(10), list(30), list(50)))))
K("U_m_REML/predict-newmods-exp", "infer_methods", "U_m_REML", "predict", list(newmods = mat(list(list(10), list(30))), transf = "exp"))
K("U_m_REML/predict-newmods-noint", "infer_methods", "U_m_REML", "predict", list(newmods = mat(list(list(10), list(30))), intercept = FALSE))
K("U_m2_REML/predict-newmods", "infer_methods", "U_m2_REML", "predict", list(newmods = mat(list(list(20, 1970), list(40, 1980)))))
K("U_knha_m/predict-newmods", "infer_methods", "U_knha_m", "predict", list(newmods = mat(list(list(10), list(40)))))
K("U_REML/predict-newmods-error", "infer_methods", "U_REML", "predict", list(newmods = mat(list(list(10)))))
K("U_m_REML/predict-newmods-badcols", "infer_methods", "U_m_REML", "predict", list(newmods = mat(list(list(10, 20)))))
K("U_noint/predict-newmods", "infer_methods", "U_noint", "predict", list(newmods = mat(list(list(10), list(40)))))
for (a in list(list("btt2", list(btt = 2)), list("btt3", list(btt = 3)), list("btt23", list(btt = c(2, 3))), list("btt9", list(btt = 9)),
               list("X", list(X = mat(list(list(0, 1, 0), list(0, 0, 1))))), list("Xrhs", list(X = mat(list(list(0, 1, -1))), rhs = 0)),
               list("Xbad", list(X = mat(list(list(0, 1)))))))
  K(paste0("U_m2_REML/anova-", a[[1]]), "infer_methods", "U_m2_REML", "anova", a[[2]])
K("U_knha_m/anova-btt2", "infer_methods", "U_knha_m", "anova", list(btt = 2))
K("U_t_m/anova-btt2", "infer_methods", "U_t_m", "anova", list(btt = 2))
K("LRT/mlm-vs-ml", "infer_methods", "U_m_ML", "anova", list(), others = "U_ML")
K("LRT/mlm-vs-ml-rev", "infer_methods", "U_ML", "anova", list(), others = "U_m_ML")
K("LRT/reml-vs-remlm", "infer_methods", "U_m_REML", "anova", list(), others = "U_REML")
K("LRT/reml-vs-remlm-refit", "infer_methods", "U_m_REML", "anova", list(refit = TRUE), others = "U_REML")
K("LRT/ls-vs-uni", "infer_methods", "L_re", "anova", list(), others = "U_REML")
K("LRT/ls-ml-vs-uni-ml", "infer_methods", "L_ml", "anova", list(), others = "U_ML")
K("LRT/mv-nest-vs-cross", "infer_methods", "V_nest", "anova", list(), others = "V_cross")
K("LRT/mv-ml", "infer_methods", "V_nest_ml", "anova", list(), others = "V_cross_ml")
K("FS/ml-mlm", "infer_methods", "U_ML", "fitstats", list(), others = "U_m_ML")
K("FS/ml-reml", "infer_methods", "U_ML", "fitstats", list(), others = c("U_REML", "U_DL"))
## regtest, permutest, profile, confint on tau2, robust methods
for (id in c("U_REML", "U_FE", "U_DL", "U_m_REML", "U_ni", "U_ni_m", "U_na", "U_two_REML", "U_zcor", "U_one_REML", "U_small", "U_knha", "U_t", "U_ties_REML"))
  for (pr in c("sei", "vi", "ninv", "sqrtninv", "ni", "sqrtni", "ni.f")) for (mdl in c("rma", "lm"))
    if (!(pr %in% c("ni", "ninv", "sqrtni", "sqrtninv") && !(id %in% c("U_ni", "U_ni_m", "U_na")))) K(paste0(id, "/regtest-", mdl, "-", pr), "infer_regtest", id, "regtest", list(model = mdl, predictor = pr))
for (id in c("U_REML", "U_m_REML", "L_re")) K(paste0(id, "/regtest-print"), "infer_regtest", id, "print", list(), of = list(fn = "regtest", args = list()))
K("U_REML/regtest-ni-missing", "infer_regtest", "U_REML", "regtest", list(predictor = "ni"))
K("U_REML/regtest-badpred", "infer_regtest", "U_REML", "regtest", list(predictor = "zzz"))
K("U_REML/regtest-badmodel", "infer_regtest", "U_REML", "regtest", list(model = "zzz"))
K("V_nest/regtest", "infer_regtest", "V_nest", "regtest")
for (id in c("U_REML", "U_FE", "U_m_REML", "U_m2_REML", "U_DL", "U_ML", "U_knha", "U_noint", "U_na", "U_two_REML", "U_zcor", "U_unw", "U_ties_REML", "U_same_REML")) {
  K(paste0(id, "/permutest-it"), "infer_permutest", id, "permutest", list(iter = 300, seed = 20261203))
  K(paste0(id, "/permutest-print"), "infer_permutest", id, "print", list(), of = list(fn = "permutest", args = list(iter = 300, seed = 11)))
}
# exact permutest with moderators at k = 13: R grew past 18 GB and was stopped; not covered
for (id in c("U_REML", "U_small", "U_two_REML", "U_one_REML")) K(paste0(id, "/permutest-exact"), "infer_permutest", id, "permutest", list(exact = TRUE))
K("U_m2_REML/permutest-btt", "infer_permutest", "U_m2_REML", "permutest", list(iter = 300, btt = 3, seed = 5))
K("U_small/permutest-exact-m", "infer_permutest", "U_small_m", "permutest", list(exact = TRUE))
for (id in c("L_re", "L_m_re", "L_ml", "L_m_ml")) K(paste0(id, "/permutest-it"), "infer_permutest", id, "permutest", list(iter = 200, seed = 3))
K("L_m_re/permutest-att", "infer_permutest", "L_m_re", "permutest", list(iter = 200, att = 2, seed = 3))
K("V_nest/permutest-error", "infer_permutest", "V_nest", "permutest", list(iter = 100))
for (id in c("U_REML", "U_ML", "U_m_REML", "U_m_ML", "U_m2_REML", "U_na", "U_knha", "U_lvl90", "U_small", "U_ties_REML", "U_alloc", "U_ni", "U_subset")) {
  K(paste0(id, "/profile"), "infer_profile", id, "profile", list(steps = 12, progbar = FALSE, plot = FALSE))
  K(paste0(id, "/profile-xlim"), "infer_profile", id, "profile", list(steps = 8, xlim = c(0, 0.8), progbar = FALSE, plot = FALSE))
}
for (id in c("U_DL", "U_HE", "U_FE", "U_two_REML", "U_one_REML")) K(paste0(id, "/profile"), "infer_profile", id, "profile", list(steps = 8, progbar = FALSE, plot = FALSE))
K("U_REML/profile-print", "infer_profile", "U_REML", "print", list(), of = list(fn = "profile", args = list(steps = 8, progbar = FALSE, plot = FALSE)))
for (id in c("V_nest", "V_bcg", "V_cross", "V_bk_CS", "V_bk_HCS")) K(paste0(id, "/profile"), "infer_profile", id, "profile", list(steps = 8, progbar = FALSE, plot = FALSE))
K("V_nest/profile-s1", "infer_profile", "V_nest", "profile", list(sigma2 = 1, steps = 8, progbar = FALSE, plot = FALSE))
K("V_nest/profile-s2", "infer_profile", "V_nest", "profile", list(sigma2 = 2, steps = 8, progbar = FALSE, plot = FALSE))
K("V_bk_UN/profile-tau2", "infer_profile", "V_bk_UN", "profile", list(tau2 = 1, steps = 8, progbar = FALSE, plot = FALSE))
K("V_bk_UN/profile-rho", "infer_profile", "V_bk_UN", "profile", list(rho = 1, steps = 8, progbar = FALSE, plot = FALSE))
for (id in c("L_re", "L_ml", "L_m_re")) K(paste0(id, "/profile"), "infer_profile", id, "profile", list(steps = 8, progbar = FALSE, plot = FALSE))
for (id in c("S_step05", "S_beta", "S_halfnorm", "S_step3")) K(paste0(id, "/profile"), "infer_profile", id, "profile", list(steps = 6, progbar = FALSE, plot = FALSE))
K("S_step05/profile-tau2", "infer_profile", "S_step05", "profile", list(tau2 = 1, steps = 6, progbar = FALSE, plot = FALSE))
K("S_step05/profile-delta", "infer_profile", "S_step05", "profile", list(delta = 1, steps = 6, progbar = FALSE, plot = FALSE))
K("S_step05/confint", "infer_methods", "S_step05", "confint")
for (id in c("S_step05", "S_beta", "S_step3")) K(paste0(id, "/confint-fixed"), "infer_methods", id, "confint", list(fixed = TRUE))
K("R_uni/predict-newmods", "infer_methods", "R_uni_m", "predict", list(newmods = mat(list(list(10), list(30)))))
K("R_uni/predict-lvl90", "infer_methods", "R_uni", "predict", list(level = 90))
K("R_uni/anova-btt", "infer_methods", "R_uni_m", "anova", list(btt = 2))
K("R_uni/anova-X", "infer_methods", "R_uni_m2", "anova", list(X = mat(list(list(0, 1, 0), list(0, 0, 1)))))
K("R_mv/anova-btt", "infer_methods", "R_mv_mods", "anova", list(btt = 2))
K("R_mv/predict-newmods", "infer_methods", "R_mv_mods", "predict", list(newmods = mat(list(list(1980), list(1995)))))
## mv variants
for (id in c("V_nest", "V_nest_mods", "V_bcg", "V_bk_UN", "V_bk_CS")) {
  g <- "infer_methods"
  K(paste0(id, "/predict-lvl90"), g, id, "predict", list(level = 90))
  K(paste0(id, "/predict-exp"), g, id, "predict", list(transf = "exp"))
  K(paste0(id, "/vcov-obs"), g, id, "vcov", list(type = "obs"))
  K(paste0(id, "/vcov-resid"), g, id, "vcov", list(type = "resid"))
  K(paste0(id, "/residuals-rstandard"), g, id, "residuals", list(type = "rstandard"))
  K(paste0(id, "/residuals-pearson"), g, id, "residuals", list(type = "pearson"))
  K(paste0(id, "/weights-matrix"), g, id, "weights", list(type = "matrix"))
  K(paste0(id, "/logLik-ML"), g, id, "logLik", list(REML = FALSE))
  K(paste0(id, "/summary-digits"), g, id, "summary", list(digits = 2))
  K(paste0(id, "/confint-lvl90"), g, id, "confint", list(level = 90))
  K(paste0(id, "/confint-fixed"), g, id, "confint", list(fixed = TRUE))
}
K("V_nest_mods/anova-btt2", "infer_methods", "V_nest_mods", "anova", list(btt = 2))
K("V_bk_UN/anova-btt", "infer_methods", "V_bk_UN", "anova", list(btt = 2))
K("V_bk_UN/predict-newmods", "infer_methods", "V_bk_UN", "predict", list(newmods = mat(list(list(0, 1), list(1, 0)))))
## ls variants
for (id in c("L_re", "L_m_re", "L_ml", "L_id")) {
  g <- "infer_methods"
  K(paste0(id, "/predict-lvl90"), g, id, "predict", list(level = 90))
  K(paste0(id, "/predict-exp"), g, id, "predict", list(transf = "exp"))
  K(paste0(id, "/predict-newscale"), g, id, "predict", list(newscale = mat(list(list(10), list(30)))))
  K(paste0(id, "/confint-lvl90"), g, id, "confint", list(level = 90))
  K(paste0(id, "/anova-btt"), g, id, "anova", list(btt = 2))
  K(paste0(id, "/anova-att"), g, id, "anova", list(att = 2))
  K(paste0(id, "/residuals-rstandard"), g, id, "residuals", list(type = "rstandard"))
  K(paste0(id, "/print-digits"), g, id, "print", list(digits = 2))
  K(paste0(id, "/summary-digits"), g, id, "summary", list(digits = 2))
}
## glmm variants
for (id in c("G_UM.FS", "G_UM.RS", "G_CM.AL", "G_mods_FS")) {
  g <- "infer_methods"
  K(paste0(id, "/predict-lvl90"), g, id, "predict", list(level = 90))
  K(paste0(id, "/predict-exp"), g, id, "predict", list(transf = "exp"))
  K(paste0(id, "/confint-lvl90"), g, id, "confint", list(level = 90))
  K(paste0(id, "/confint-fixed"), g, id, "confint", list(fixed = TRUE))
  K(paste0(id, "/residuals-pearson"), g, id, "residuals", list(type = "pearson"))
  K(paste0(id, "/residuals-deviance"), g, id, "residuals", list(type = "deviance"))
  K(paste0(id, "/logLik-ML"), g, id, "logLik", list(REML = FALSE))
}
K("G_mods_FS/anova-btt2", "infer_methods", "G_mods_FS", "anova", list(btt = 2))
K("G_mods_FS/predict-newmods", "infer_methods", "G_mods_FS", "predict", list(newmods = mat(list(list(10), list(40)))))
K("LRT/glmm-mods", "infer_methods", "G_mods_FS", "anova", list(), others = "G_UM.FS")
## keep only cases whose fit R could build or whose fit error is itself the reference
CS <- Filter(function(cs) cs$id %in% WANT, CS)
CS <- Filter(function(cs) has(cs$fit) || !is.null(FITERR[[cs$fit]]), CS)

## ------------------------------------------------------------------ evaluation
SKIP <- c("digits", "call", "transf", "class", "type", "fit", "data", "X", "yi", "vi", "ni", "slab", "formula.yi", "formula.mods", "version", "time", "control")
enc <- function(v) if (is.numeric(v) || is.integer(v)) lapply(seq_along(v), function(i) { x <- v[i]
  if (is.nan(x)) "NaN" else if (is.na(x)) "NA" else if (is.infinite(x)) (if (x > 0) "Inf" else "-Inf") else as.numeric(x) }) else as.list(v)
flat <- function(o, skip = SKIP) { out <- list()
  rec <- function(o, nm) {
    if (is.null(o) || is.function(o) || is.language(o)) return(invisible())
    if (is.data.frame(o) || (is.list(o) && !inherits(o, "rma"))) {
      nn <- names(o); if (is.null(nn)) nn <- rep("", length(o))
      for (i in seq_along(o)) { k <- if (nzchar(nn[i])) nn[i] else paste0("[[", i, "]]"); if (!(k %in% skip)) rec(o[[i]], if (nzchar(nm)) paste0(nm, "$", k) else k) }
      return(invisible()) }
    if (is.factor(o)) o <- as.character(o)
    if (!(is.numeric(o) || is.logical(o) || is.character(o))) return(invisible())
    tp <- if (is.character(o)) "chr" else if (is.logical(o)) "lgl" else "num"
    d <- dim(o); o <- if (tp == "num") as.numeric(o) else if (tp == "lgl") as.logical(o) else as.character(o)
    out[[if (nzchar(nm)) nm else ".value"]] <<- list(t = tp, d = if (is.null(d)) NULL else as.list(d), v = if (tp == "num") enc(o) else as.list(o)) }
  rec(o, ""); out }
SEL <- list(
  uni = c("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "se.tau2", "I2", "H2", "R2", "QE", "QEp", "QM", "QMdf", "QMp", "k", "k.f", "p", "dfs", "ddf", "s2w"),
  ls = c("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "alpha", "se.alpha", "zval.alpha", "pval.alpha", "ci.lb.alpha", "ci.ub.alpha", "vb.alpha",
         "tau2", "I2", "H2", "QE", "QEp", "QM", "QMdf", "QMp", "QS", "QSdf", "QSp", "k", "p", "q", "dfs", "ddf"),
  mv = c("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "sigma2", "tau2", "rho", "gamma2", "phi", "QE", "QEp", "QM", "QMdf", "QMp", "k", "p", "dfs", "s.nlevels", "g.nlevels.f", "h.nlevels"),
  glmm = c("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "QE.Wld", "QEp.Wld", "QE.LRT", "QEp.LRT", "QM", "QMdf", "QMp", "k", "p", "dfs"),
  sel = c("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "se.tau2", "delta", "se.delta", "zval.delta", "pval.delta", "ci.lb.delta", "ci.ub.delta",
          "vb.delta", "LRT", "LRTp", "LRT.tau2", "LRTp.tau2", "ll", "k", "p", "QM", "QMdf", "QMp", "QE", "QEp", "I2", "H2", "R2", "dfs"),
  rob = c("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "sigma2", "QM", "QMdf", "QMp", "QE", "QEp", "k", "p", "dfs", "ddf", "adjust", "cluster.length", "n"))
KIND <- setNames(sapply(M, function(m) if (m$kind == "uni" && !is.null(m$args$scale)) "ls" else m$kind), MID)
cvt <- function(a) lapply(a, function(v) {
  if (is.list(v) && !is.null(v$.mat)) { r <- v$.mat; return(do.call(rbind, lapply(r, function(z) unlist(z)))) }
  if (identical(v, "exp")) return(exp); v })
evalop <- function(cs) {
  x <- FITS[[cs$fit]]; args <- cvt(cs$args); oth <- lapply(cs$others, function(i) FITS[[i]])
  doit <- function(fn, args, oth) {
    if (!is.null(args$na.action)) { op <- options(na.action = args$na.action); on.exit(options(op)); args$na.action <- NULL }
    if (!is.null(args$seed)) { set.seed(args$seed); args$seed <- NULL }
    if (fn == "fitstats" && length(oth) > 0) {
      nms <- c(cs$fit, if (!is.null(cs$of)) cs$of$others else cs$others); env <- new.env(parent = globalenv())
      for (i in seq_along(nms)) assign(nms[i], if (i == 1) x else oth[[i - 1]], envir = env)
      return(eval(as.call(c(list(as.name("fitstats")), lapply(nms, as.name), args)), env)) }
    if (fn == "fit") { sel <- SEL[[KIND[[cs$fit]]]]; o <- x[intersect(sel, names(x))]
      o <- lapply(o, function(z) if (is.numeric(z)) unname(z) else z)
      if (KIND[[cs$fit]] %in% c("uni", "ls", "mv", "glmm", "sel", "rob")) { fs <- tryCatch(x$fit.stats, error = function(e) NULL)
        if (is.data.frame(fs) || is.matrix(fs)) o$fit.stats <- as.matrix(fs) }
      return(o) }
    do.call(match.fun(fn), c(list(x), oth, args)) }
  if (cs$fn %in% c("print", "summary")) {
    if (!is.null(cs$of)) { oa <- cvt(cs$of$args); if (!is.null(oa$seed)) { set.seed(oa$seed); oa$seed <- NULL }
      r <- doit(cs$of$fn, oa, lapply(cs$of$others, function(i) FITS[[i]])); return(list(lines = capture.output(do.call(print, c(list(r), args))))) }
    obj <- if (cs$fn == "summary") do.call(summary, c(list(x), args)) else x
    pa <- if (cs$fn == "summary") list() else args
    return(list(lines = capture.output(do.call(print, c(list(obj), pa)))))
  }
  list(out = flat(doit(cs$fn, args, oth)))
}
res <- list()
for (cs in CS) {
  if (getOption("na.action") != "na.omit") cat("NAACTION-CONTAMINATED before case", cs$id, getOption("na.action"), "\n", file = stderr()); options(na.action = "na.omit")
  r <- list(id = cs$id, group = cs$group, fit = cs$fit, fn = cs$fn, args = cs$args, of = cs$of, others = cs$others)
  if (!is.null(FITERR[[cs$fit]])) { r$fit_error <- FITERR[[cs$fit]]; res[[length(res) + 1]] <- r; next }
  cat("START", cs$id, "\n", file = stderr()); t0 <- Sys.time(); e <- capt(evalop(cs)); dt <- as.numeric(Sys.time() - t0, units = "secs"); if (dt > 2) cat("CASE", cs$id, round(dt, 1), "s\n", file = stderr())
  if (inherits(e$r, "error")) r$error <- conditionMessage(e$r) else { if (!is.null(e$r$lines)) r$lines <- as.list(e$r$lines) else r$out <- e$r$out }
  r$nwarn <- length(e$w); res[[length(res) + 1]] <- r
}
out <- list(seed = SEED, rel = REL, fit_errors = FITERR, cases = res)
write(toJSON(out, auto_unbox = TRUE, na = "null", digits = NA, null = "null"), OUTF)
cat("models:", length(M), " built:", length(FITS), " cases:", length(res), " R-error cases:", sum(sapply(res, function(z) !is.null(z$error))), " fit errors:", length(FITERR), "\n")
for (n in names(FITERR)) cat(" ", n, ":", FITERR[[n]], "\n")
