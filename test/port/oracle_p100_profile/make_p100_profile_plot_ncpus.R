# Oracle of test/port/runtests_p100_profile_plot_ncpus.jl (lane jl-p100-profile2, 20 Dec 2026), live R metafor 5.3-4.
# Run: R_LIBS_SITE= R_LIBS=<library with metafor 5.3-4> Rscript make_p100_profile_plot_ncpus.R  (writes oracle-p100-profile-plot-ncpus.json)
# (1) the parallel / ncpus checks of profile() on four fit classes: R's error text, or "ok";
# (2) the plot() calls of profile(..., plot = TRUE) (x, y, ylab), recorded in a copy of metafor's functions whose plot() is wrapped
#     (as in the plot comparisons' trace-lib.R); the copies' own calls metafor::profile.<class> (made once per component when there are
#     several) are pointed at the copies, so every panel is recorded.
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
b <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
k <- dat.konstantopoulos2011
F <- list(uni = rma(yi, vi, data = b), mv = rma.mv(yi, vi, random = ~ 1 | district/school, data = k),
          ls = rma(yi, vi, scale = ~ ablat, data = b))
F$sel <- selmodel(F$uni, type = "halfnorm")
args <- list(mc0 = list(parallel = "multicore", ncpus = 0), mchalf = list(parallel = "multicore", ncpus = 0.5),
             snow0 = list(parallel = "snow", ncpus = 0), no0 = list(parallel = "no", ncpus = 0), mcpartial0 = list(parallel = "multi", ncpus = 0),
             bad = list(parallel = "foo"), snowneg = list(parallel = "snow", ncpus = -3), mcneg = list(parallel = "multicore", ncpus = -3))
chk <- list()
for (f in names(F)) for (a in names(args)) {
  chk[[paste(f, a, sep = "/")]] <- tryCatch({ do.call(profile, c(list(F[[f]], steps = 3, progbar = FALSE, plot = FALSE), args[[a]])); "ok" },
                                            error = function(e) conditionMessage(e)) }
ns <- asNamespace("metafor"); E <- new.env(parent = parent.env(ns)); E$.calls <- list()
for (nm in ls(ns, all.names = TRUE)) { o <- get(nm, envir = ns); if (is.function(o)) environment(o) <- E; assign(nm, o, envir = E) }
E$plot <- function(...) { a <- list(...)
  if (inherits(a[[1]], "profile.rma")) return(get("plot.profile.rma", envir = E)(...))
  E$.calls[[length(E$.calls) + 1]] <- list(x = unname(as.numeric(a[[1]])), y = unname(as.numeric(a[[2]])), ylab = as.character(a$ylab))
  graphics::plot(...) }
for (fn in c("profile.rma.mv", "profile.rma.ls", "profile.rma.uni.selmodel")) local({
  tgt <- call("str2lang", paste0("metafor::", fn))
  walk <- function(e) { if (!is.call(e)) return(e); if (identical(e, tgt)) return(call("get", fn, envir = quote(E)))
    l <- as.list(e); for (i in seq_along(l)) if (!identical(l[[i]], quote(expr = ))) { v <- walk(l[[i]]); if (!is.null(v)) l[[i]] <- v }; as.call(l) }
  f <- get(fn, envir = E); body(f) <- walk(body(f)); assign(fn, f, envir = E) })
pl <- list()
for (f in names(F)) { E$.calls <- list(); pdf(NULL)
  m <- paste0("profile.", class(F[[f]])[1]); invisible(suppressWarnings(get(m, envir = E)(F[[f]], steps = 4, progbar = FALSE, plot = TRUE)))
  dev.off(); pl[[f]] <- E$.calls }
write(toJSON(list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string), checks = chk, plots = pl),
             auto_unbox = TRUE, pretty = TRUE, digits = I(17)), file.path(here, "oracle-p100-profile-plot-ncpus.json"))
