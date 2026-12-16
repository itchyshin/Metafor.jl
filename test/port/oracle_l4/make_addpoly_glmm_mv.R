# Oracle for L4 fault 5 (16 Dec 2026): addpoly() of an rma.glmm and an rma.mv fit after forest(<rma.uni>, ylim = c(-3, 16)): the graphics
# calls of the addpoly step only. metafor 5.3-4. trace-lib.R is a copy of the trace harness of the argument sweep (unchanged).
# Run: ORACLE_LIB=<lib with metafor 5.3-4> R_LIBS_SITE= R_LIBS=<same> Rscript make_addpoly_glmm_mv.R   (writes addpoly_glmm_mv.json beside this file)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
setwd(here)
Sys.setenv(ORACLE_LIB = Sys.getenv("R_LIBS"))
source("trace-lib.R")
options(warn = -1)
E <- mk_env()
bcg <- dat.bcg
es <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = bcg)
uD <- rma.uni(yi, vi, data = es, method = "DL")
k0 <- dat.konstantopoulos2011
kon <- data.frame(district = as.integer(k0$district), school = as.integer(k0$school), year = as.numeric(k0$year), yi = as.numeric(k0$yi), vi = as.numeric(k0$vi))
mv <- rma.mv(yi, vi, random = ~ 1 | district/school, data = kon)
gl <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = bcg)
glc <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = bcg, model = "CM.EL")
runcase <- function(fit, ...) {
  E$.trace <- list(); pdf(NULL); on.exit(dev.off())
  CE <- new.env(parent = E)       # S3 methods are looked up from the calling environment: the traced copies in E
  eval(as.call(list(as.name("forest"), uD, ylim = c(-3, 16))), CE)
  n0 <- length(E$.trace)
  eval(as.call(c(list(as.name("addpoly"), fit), list(...))), CE)
  tr <- E$.trace[-seq_len(n0)]
  # a polygon has tens of thousands of points: keep its length, first and last 5 values, and the sum of x (the JSON stays small)
  lapply(tr, function(z) {
    a <- z$args
    if (z$fn == "polygon") for (nm in c("x", "y")) { v <- unlist(a[[nm]]); a[[nm]] <- list(n = length(v), head = head(v, 5), tail = tail(v, 5), sum = sum(v)) }
    list(fn = z$fn, args = a) })
}
cases <- list(
  list(id = "mv_row-1", fit = "mv", kw = list(row = -1)),
  list(id = "mv_level90", fit = "mv", kw = list(row = -1, level = 90)),
  list(id = "mv_annotate_off", fit = "mv", kw = list(row = -1, annotate = FALSE)),
  list(id = "glmm_UMFS_row-1", fit = "gl", kw = list(row = -1)),
  list(id = "glmm_UMFS_level90", fit = "gl", kw = list(row = -1, level = 90)),
  list(id = "glmm_CMEL_row-1", fit = "glc", kw = list(row = -1)))
fits <- list(mv = mv, gl = gl, glc = glc)
out <- lapply(cases, function(cs) list(id = cs$id, trace = do.call(runcase, c(list(fits[[cs$fit]]), cs$kw))))
write(toJSON(list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string), cases = cases, out = out),
             digits = NA, auto_unbox = TRUE, null = "null", na = "string"), file.path(here, "addpoly_glmm_mv.json"))
