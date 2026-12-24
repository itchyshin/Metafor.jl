# Second oracle of test/port/runtests_j31_updfam.jl (lane jl-update-family-13dec). R 5.3-4:
#   R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j31_updfam_mhx.R
# (1) rma.mh / rma.peto have no X element; R's `res$X` partially matches X.f (k.f rows), and model.matrix() with na.omit
#     returns object$X, i.e. X.f as well. (2) update() of an rma.glmm fit without mods: update.formula(NULL, f) stops
#     with "formula expected".
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
bcg <- dat.bcg; bcg$ai <- bcg$tpos; bcg$bi <- bcg$tneg; bcg$ci <- bcg$cpos; bcg$di <- bcg$cneg
bcg$ai[2] <- NA
mh <- suppressWarnings(rma.mh(ai = ai, bi = bi, ci = ci, di = di, data = bcg, measure = "OR"))
pe <- suppressWarnings(rma.peto(ai = ai, bi = bi, ci = ci, di = di, data = bcg))
gl <- suppressWarnings(rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR", model = "UM.FS", method = "ML"))
err <- tryCatch({update(gl, ~ ablat); "no error"}, error = function(e) conditionMessage(e))
out <- list(mh_k = mh$k, mh_kf = mh$k.f, mh_X_dim = dim(mh$X), mh_mm_dim = dim(model.matrix(mh)),
            pe_k = pe$k, pe_kf = pe$k.f, pe_X_dim = dim(pe$X), pe_mm_dim = dim(model.matrix(pe)),
            mh_mm_exclude_dim = local({op <- options(na.action = "na.exclude"); on.exit(options(op)); dim(model.matrix(mh))}),
            glmm_update_formula_error = err)
writeLines(toJSON(out, auto_unbox = TRUE, digits = I(17), pretty = TRUE), "oracle-j31-updfam-mhx.json")
