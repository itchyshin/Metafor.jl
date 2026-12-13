# R2 evidence (R fault, not copied), 14 Dec 2026, lane jl-infl-plots-14dec. Live R 4.6.0, metafor 5.3-4.
# Case plot_rma/na-mods of record plot_rma_data_fresh: rma(yi, vi, mods = ~ ablat, data = nd, method = "DL") on dat.bcg (RR), yi[3] and ablat[7] set to NA, then plot(fit).
# The oracle (pd/oracle-jl-w2-plot-data-thin.json) holds R's error "need finite 'xlim' values". The port returns a drawing. This script (a) repeats the call, (b) gives the call stack at the error,
# (c) shows that the failing xlim is range(pred) with NA in pred, which is a consequence of the NA rows, (d) shows the same plot works when the NA rows are dropped before the fit, so the fault is in plot.rma.uni and not in the fit.
suppressMessages({library(metafor); library(metadat)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
nd <- dat.bcg; e <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = nd); nd$yi <- as.numeric(e$yi); nd$vi <- as.numeric(e$vi); nd$slab <- paste0("T", nd$trial)
nd$yi[3] <- NA; nd$ablat[7] <- NA
fit <- suppressWarnings(rma(yi, vi, mods = ~ ablat, data = nd, method = "DL", slab = slab, measure = "RR"))
cat("fit: k =", fit$k, " k.f =", fit$k.f, " not.na =", sum(fit$not.na), " NA rows removed from the fit:", which(!fit$not.na), "\n")
pdf(NULL)
calls <- NULL
r <- tryCatch(withCallingHandlers({ plot(fit); "RETURNED" }, error = function(e) calls <<- vapply(sys.calls(), function(z) substr(paste(deparse(z), collapse = " "), 1, 110), "")), error = function(e) conditionMessage(e))
cat("(a) plot(fit) ->", r, "\n(b) call stack at the error:\n"); cat(paste0("   ", calls), sep = "\n")
src <- deparse(getFromNamespace("plot.rma.uni", "metafor")); i <- grep("na.action|na.pass|xlim|range\\(pred|pred <-", src)
cat("(c) lines of plot.rma.uni that build xlim / pred:\n"); cat(paste0("   ", i, ": ", trimws(src[i])), sep = "\n")
op <- options(na.action = "na.pass"); pr <- fitted(fit); options(op); cat("   fitted(fit), under options(na.action = na.pass), which plot.rma.uni sets at line 64 before line 66: length", length(pr), ",", sum(is.na(pr)), "NA; range() of it ->", paste(range(pr), collapse = " .. "), "\n")
nd2 <- nd[fit$not.na, ]; fit2 <- suppressWarnings(rma(yi, vi, mods = ~ ablat, data = nd2, method = "DL", slab = slab, measure = "RR"))
r2 <- tryCatch({ plot(fit2); "RETURNED" }, error = function(e) conditionMessage(e))
cat("(d) same model on the", fit2$k, "complete rows only: plot(fit2) ->", r2, "\n")
invisible(dev.off())
