# COPY for lane jl-p100-profile2-20dec (20 Dec 2026; changes listed in SPEC.md, made before any run) of: Fresh R oracle for the FITS lane of the Julia port (rma.uni, rma.ls, rma.mv, rma.glmm, selmodel, robust, permutest, profile, regtest,
# confint, anova, predict).  REAL R, metafor 5.3.4.   Phase 2, 3 Dec 2026.
# Run: ORACLE_LIB=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make-jl-fits.R   (writes oracle-jl-fits.json beside it)
# Model spec {id, kind (uni|mv|glmm|sel|rob), data, args, raw?, base?}; argument "@col" = column of the data set, "~..." = formula,
# {.mat: rows} = matrix.  Case {id, group, fit, fn, args, of?, others?}.  Tolerances are fixed in run-jl-fits.jl BEFORE the run.
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages({library(metafor); library(metadat); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80, digits = 7)
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
dfof <- function(d) as.data.frame(d, stringsAsFactors = FALSE)
source(file.path(here, "trace-lib.R")); TRE <- mk_env()   # lane jl-p100-profile2: traced copy of metafor for the profile_plot cases
# REPAIR 1 (20 Dec 2026, after the first R run and BEFORE any Julia run; REPAIRS.md): for several components, profile.rma.mv, profile.rma.ls and
# profile.rma.uni.selmodel draw by calling str2lang("metafor::profile.<class>") once per component (with plot = TRUE), which leaves the traced
# environment, so the first run recorded no graphics call for those cases. In the traced copies only, that call is pointed at the traced copy itself.
for (fn in c("profile.rma.mv", "profile.rma.ls", "profile.rma.uni.selmodel")) local({
  tgt <- call("str2lang", paste0("metafor::", fn)); hits <- 0L
  walk <- function(e) { if (!is.call(e)) return(e)
    if (identical(e, tgt)) { hits <<- hits + 1L; return(call("get", fn, envir = quote(TRE))) }
    l <- as.list(e); for (i in seq_along(l)) if (!identical(l[[i]], quote(expr = ))) { v <- walk(l[[i]]); if (!is.null(v)) l[[i]] <- v }
    as.call(l) }
  f <- get(fn, envir = TRE); body(f) <- walk(body(f)); stopifnot(hits >= 1L); cat("REPAIR 1:", fn, hits, "call(s) pointed at the traced copy\n", file = stderr()); assign(fn, f, envir = TRE) })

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
## edge data
DS$ties <- list(yi = c(0.2, 0.2, 0.5, 0.5, 0.5, 0.9, 0.9, 0.1), vi = c(0.04, 0.04, 0.09, 0.09, 0.04, 0.16, 0.16, 0.04), x = c(1, 1, 2, 2, 3, 3, 4, 4))
DS$zerov <- list(yi = c(0.3, 0.5, 0.1, 0.8, 0.4), vi = c(0.05, 0, 0.1, 0.07, 0.02))
DS$same <- list(yi = rep(0.3, 6), vi = c(0.05, 0.04, 0.06, 0.05, 0.07, 0.03))
DS$equalvi <- list(yi = c(0.1, 0.5, 0.3, 0.9, 0.2, 0.7), vi = rep(0.04, 6))
DS$negvi <- list(yi = c(0.3, 0.5, 0.1), vi = c(0.05, -0.02, 0.1))
DS$badlen <- list(yi = c(0.3, 0.5, 0.1, 0.4), vi = c(0.05, 0.02, 0.1))
DS$allna <- list(yi = c(NA, NA, NA), vi = c(0.1, 0.2, 0.3))
DS$smallk <- list(x = c(1, 2, 3, 4, 5, 6, 7, 8), yi = c(0.31, 0.12, 0.55, 0.42, 0.08, 0.66, 0.27, 0.49), vi = c(0.05, 0.08, 0.04, 0.06, 0.09, 0.03, 0.07, 0.05))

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
## ---- lane jl-p100-profile2-20dec (20 Dec 2026): the case list of SPEC.md, fixed before any run
PA <- function(...) c(list(...), list(progbar = FALSE, plot = FALSE))
KP <- function(id, fit, args, pargs = list()) CS[[length(CS) + 1]] <<- list(id = id, group = "profile_plot", fit = fit, fn = "profile_plot", args = c(args, list(progbar = FALSE, plot = TRUE)), pargs = pargs)
## plot output
KP("U_REML/pplot", "U_REML", list(steps = 8))
KP("U_REML/pplot-cline", "U_REML", list(steps = 8), list(cline = TRUE))
KP("U_REML/pplot-norefline", "U_REML", list(steps = 8), list(refline = FALSE))
KP("U_REML/pplot-labels", "U_REML", list(steps = 8), list(xlab = "tau2", ylab = "LL", main = "Profile"))
KP("U_REML/pplot-xlim", "U_REML", list(steps = 10, xlim = c(0, 0.8)))
KP("U_ML/pplot", "U_ML", list(steps = 8))
KP("U_m_REML/pplot", "U_m_REML", list(steps = 8))
KP("V_nest/pplot", "V_nest", list(steps = 4))
KP("V_nest/pplot-cline", "V_nest", list(steps = 4), list(cline = TRUE))
KP("V_nest/pplot-s2", "V_nest", list(sigma2 = 2, steps = 6))
KP("V_bk_CS/pplot", "V_bk_CS", list(steps = 4))
KP("V_bk_UN/pplot-rho", "V_bk_UN", list(rho = 1, steps = 6))
KP("L_re/pplot", "L_re", list(steps = 6))
KP("S_step05/pplot", "S_step05", list(steps = 4))
KP("S_step05/pplot-delta", "S_step05", list(delta = 1, steps = 6))
## parallel
g <- "profile_parallel"
K("U_REML/profile-par-snow2", g, "U_REML", "profile", PA(steps = 8, parallel = "snow", ncpus = 2))
K("U_REML/profile-par-mc2", g, "U_REML", "profile", PA(steps = 8, parallel = "multicore", ncpus = 2))
K("U_REML/profile-par-no-ncpus2", g, "U_REML", "profile", PA(steps = 8, parallel = "no", ncpus = 2))
K("U_REML/profile-par-snow1", g, "U_REML", "profile", PA(steps = 8, parallel = "snow", ncpus = 1))
K("U_REML/profile-par-mc0", g, "U_REML", "profile", PA(steps = 8, parallel = "multicore", ncpus = 0))
K("U_REML/profile-par-bad", g, "U_REML", "profile", PA(steps = 8, parallel = "foo"))
K("U_m_REML/profile-par-snow2", g, "U_m_REML", "profile", PA(steps = 8, parallel = "snow", ncpus = 2))
K("V_nest/profile-par-snow2-s1", g, "V_nest", "profile", PA(sigma2 = 1, steps = 8, parallel = "snow", ncpus = 2))
K("V_nest/profile-par-mc2", g, "V_nest", "profile", PA(steps = 8, parallel = "multicore", ncpus = 2))
K("V_nest/profile-par-mc0", g, "V_nest", "profile", PA(steps = 8, parallel = "multicore", ncpus = 0))
K("V_bk_CS/profile-par-snow2", g, "V_bk_CS", "profile", PA(steps = 6, parallel = "snow", ncpus = 2))
K("L_re/profile-par-snow2", g, "L_re", "profile", PA(steps = 8, parallel = "snow", ncpus = 2))
K("L_re/profile-par-mc2", g, "L_re", "profile", PA(steps = 8, parallel = "multicore", ncpus = 2))
K("S_step05/profile-par-snow2", g, "S_step05", "profile", PA(steps = 6, parallel = "snow", ncpus = 2))
K("S_step05/profile-par-mc2-delta", g, "S_step05", "profile", PA(delta = 1, steps = 6, parallel = "multicore", ncpus = 2))
## rma.mv profiles
g <- "profile_mv"
K("V_nest_ml/profile-s1", g, "V_nest_ml", "profile", PA(sigma2 = 1, steps = 6))
K("V_nest_ml/profile-s2", g, "V_nest_ml", "profile", PA(sigma2 = 2, steps = 6))
K("V_nest_ml/profile-s3", g, "V_nest_ml", "profile", PA(sigma2 = 3, steps = 6))
K("V_nest_mods/profile-s1", g, "V_nest_mods", "profile", PA(sigma2 = 1, steps = 6))
K("V_nest_mods/profile-s2", g, "V_nest_mods", "profile", PA(sigma2 = 2, steps = 6))
K("V_cross/profile-s1", g, "V_cross", "profile", PA(sigma2 = 1, steps = 6))
K("V_cross/profile-s2", g, "V_cross", "profile", PA(sigma2 = 2, steps = 6))
K("V_cross_ml/profile", g, "V_cross_ml", "profile", PA(steps = 6))
K("V_obs/profile", g, "V_obs", "profile", PA(steps = 6))
K("V_bk_UN/profile-tau2-2", g, "V_bk_UN", "profile", PA(tau2 = 2, steps = 6))
K("V_bk_UN/profile", g, "V_bk_UN", "profile", PA(steps = 6))
K("V_bk_UN/profile-rho-xlim", g, "V_bk_UN", "profile", PA(rho = 1, xlim = c(-0.5, 0.9), steps = 6))
K("V_bk_CS/profile-tau2", g, "V_bk_CS", "profile", PA(tau2 = 1, steps = 6))
K("V_bk_CS/profile-rho", g, "V_bk_CS", "profile", PA(rho = 1, steps = 6))
K("V_bk_HCS/profile-tau2-1", g, "V_bk_HCS", "profile", PA(tau2 = 1, steps = 6))
K("V_bk_HCS/profile-tau2-2", g, "V_bk_HCS", "profile", PA(tau2 = 2, steps = 6))
K("V_bk_HCS/profile-rho", g, "V_bk_HCS", "profile", PA(rho = 1, steps = 6))
K("V_bk_ml_UN/profile", g, "V_bk_ml_UN", "profile", PA(steps = 6))
K("V_bk_ml_CS/profile-rho", g, "V_bk_ml_CS", "profile", PA(rho = 1, steps = 6))
K("V_bk_ml_HCS/profile-tau2-2", g, "V_bk_ml_HCS", "profile", PA(tau2 = 2, steps = 6))
K("V_bk_AR/profile", g, "V_bk_AR", "profile", PA(steps = 6))
K("V_bk_HAR/profile", g, "V_bk_HAR", "profile", PA(steps = 6))
K("V_bk_two/profile", g, "V_bk_two", "profile", PA(steps = 6))
K("V_bk_cs_rho/profile", g, "V_bk_cs_rho", "profile", PA(steps = 6))
K("V_bk_cs_rho/profile-rho", g, "V_bk_cs_rho", "profile", PA(rho = 1, steps = 6))
K("V_fixsig/profile", g, "V_fixsig", "profile", PA(steps = 6))
K("V_nest/profile-s1-xlim", g, "V_nest", "profile", PA(sigma2 = 1, xlim = c(0, 0.5), steps = 6))
K("V_slope/profile", g, "V_slope", "profile", PA(steps = 6))
K("V_nest/profile-print-s2", g, "V_nest", "print", list(), of = list(fn = "profile", args = PA(sigma2 = 2, steps = 6)))
## keep only cases whose fit R could build or whose fit error is itself the reference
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
  if (cs$fn == "profile_plot") {   # lane jl-p100-profile2: profile.<class>(x, <args>, plot = TRUE, <plot args>) in the traced environment (trace-lib.R)
    f <- get(paste0("profile.", class(x)[1]), envir = TRE)
    r <- do.call(run_traced, c(list(TRE, f, x), args, cvt(cs$pargs)))
    return(list(out = flat(r$ret), trace = r$trace))
  }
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
  if (inherits(e$r, "error")) r$error <- conditionMessage(e$r) else { if (!is.null(e$r$lines)) r$lines <- as.list(e$r$lines) else r$out <- e$r$out; if (!is.null(e$r$trace)) r$trace <- e$r$trace }
  if (!is.null(cs$pargs)) r$pargs <- cs$pargs
  r$nwarn <- length(e$w); res[[length(res) + 1]] <- r
}
dsout <- lapply(DS, function(d) lapply(d, function(v) if (is.numeric(v)) enc(v) else as.list(v)))
dsout$.VB <- list(v = list(.mat = lapply(seq_len(nrow(VB)), function(i) as.list(VB[i, ]))))
out <- list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string, platform = R.version$platform, ncases = length(res)),
            datasets = dsout, models = M, fit_errors = FITERR, fit_warnings = FITWARN, cases = res)
# REPAIR 2 (REPAIRS.md): 17 significant digits, so that the data the port reads are R's own doubles (digits = NA wrote 15)
write(toJSON(out, auto_unbox = TRUE, na = "null", digits = I(17), null = "null"), file.path(here, "oracle-profile2.json"))
cat("models:", length(M), " built:", length(FITS), " cases:", length(res), " R-error cases:", sum(sapply(res, function(z) !is.null(z$error))), " fit errors:", length(FITERR), "\n")
for (n in names(FITERR)) cat(" ", n, ":", FITERR[[n]], "\n")
