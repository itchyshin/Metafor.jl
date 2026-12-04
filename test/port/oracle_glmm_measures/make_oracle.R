# Oracle for the experimental measures of rma.glmm (RR, RD, PR, PLN) and for the agreement of the glmer() emulation; R metafor 5.3-4, lme4 2.0-1.
# Run inside this folder: Rscript make_oracle.R  (writes oracle_glmm_measures.json; no dataset rows are stored, only fitted quantities)
suppressMessages({library(metafor, lib.loc="~/metafor-work/Rlib-5.3-4"); library(jsonlite)})
bcg <- dat.bcg; pritz <- dat.pritz1997; nw07 <- dat.nielweise2007; hart <- dat.hart1999
cases <- list()
flds <- c("beta","se","zval","pval","ci.lb","ci.ub","vb","tau2","sigma2","rho","I2","H2","QE.Wld","QEp.Wld","QE.LRT","QEp.LRT","QE.df","QM","QMp","k","p","parms","k.eff","p.eff")
num <- function(x) { x <- as.vector(unlist(x)); lapply(x, function(v) if (is.na(v)) (if (is.nan(v)) "NaN" else "NA") else if (is.infinite(v)) (if (v > 0) "Inf" else "-Inf") else v) }
run <- function(id, expr) {
  w <- character()
  v <- tryCatch(withCallingHandlers(eval(expr), warning=function(w_) { w <<- c(w, conditionMessage(w_)); invokeRestart("muffleWarning") }), error=function(e) e)
  rec <- list(id=id, call=paste(deparse(expr, width.cutoff=500), collapse=" "), warnings=I(w))
  if (inherits(v, "error")) rec$error <- conditionMessage(v) else {
    rec$fields <- lapply(v[intersect(flds, names(v))], num)
    rec$fit.stats <- num(v$fit.stats$ML); rec$method <- v$method; rec$model <- v$model
  }
  cases[[length(cases) + 1]] <<- rec
}
for (meas in c("RR","RD")) for (mod in c("UM.FS","UM.RS")) for (meth in c("FE","ML")) for (ds in c("bcg","nw07")) {
  e <- if (ds == "bcg") bquote(rma.glmm(measure=.(meas), ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model=.(mod), method=.(meth)))
       else bquote(rma.glmm(measure=.(meas), ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=nw07, model=.(mod), method=.(meth)))
  run(paste(meas, ds, mod, meth, sep="."), e)
}
run("RR.bcg.UM.FS.ML.nAGQ1", quote(rma.glmm(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.FS", nAGQ=1)))
run("RR.bcg.UM.FS.ML.mods", quote(rma.glmm(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.FS", mods=~ablat)))
run("RR.bcg.UM.FS.FE.mods", quote(rma.glmm(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.FS", method="FE", mods=~ablat)))
run("RR.bcg.UM.RS.ML.cor", quote(rma.glmm(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.RS", cor=TRUE)))
run("RR.bcg.UM.FS.ML.coding1", quote(rma.glmm(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.FS", coding=1)))
run("RR.bcg.CM.EL.err", quote(rma.glmm(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="CM.EL")))
run("RD.bcg.CM.AL.err", quote(rma.glmm(measure="RD", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="CM.AL")))
for (meas in c("PR","PLN")) for (meth in c("FE","ML")) {
  run(paste(meas, "pritz", meth, sep="."), bquote(rma.glmm(measure=.(meas), xi=xi, ni=ni, data=pritz, method=.(meth))))
  run(paste(meas, "bcgc", meth, sep="."), bquote(rma.glmm(measure=.(meas), xi=cpos, mi=cneg, data=bcg, method=.(meth))))
  run(paste(meas, "bcgc", meth, "nAGQ1", sep="."), bquote(rma.glmm(measure=.(meas), xi=cpos, mi=cneg, data=bcg, method=.(meth), nAGQ=1)))
}
run("PLN.bcgc.ML.mods", quote(rma.glmm(measure="PLN", xi=cpos, mi=cneg, data=bcg, mods=~ablat)))
run("PR.bcgc.model.warn", quote(rma.glmm(measure="PR", xi=cpos, mi=cneg, data=bcg, method="FE", model="UM.RS")))
run("PLN.hart.err", quote(rma.glmm(measure="PLN", xi=x1i, ti=t1i, data=hart)))
# agreement of the lme4 emulation for the established measures (tight tolerance in the test)
run("OR.bcg.UM.FS.ML", quote(rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.FS")))
run("OR.bcg.UM.RS.ML", quote(rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.RS")))
run("OR.bcg.UM.RS.FE", quote(rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.RS", method="FE")))
run("OR.bcg.CM.AL.ML", quote(rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="CM.AL")))
run("OR.bcg.UM.FS.ML.NM", quote(rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, model="UM.FS", control=list(glmerCtrl=list(optimizer="Nelder_Mead")))))
run("IRR.hart.UM.FS.ML", quote(rma.glmm(measure="IRR", x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=hart, model="UM.FS")))
run("PLO.pritz.ML", quote(rma.glmm(measure="PLO", xi=xi, ni=ni, data=pritz)))
out <- list(meta=list(metafor=as.character(packageVersion("metafor")), lme4=as.character(packageVersion("lme4")), R=R.version.string), cases=cases)
writeLines(toJSON(out, digits=NA, auto_unbox=TRUE, pretty=TRUE), "oracle_glmm_measures.json")
for (c in cases) cat(c$id, if (!is.null(c$error)) paste("ERROR:", c$error) else paste("beta", format(unlist(c$fields$beta)[1], digits=8), "tau2", format(unlist(c$fields$tau2), digits=6)), "| W:", paste(substr(c$warnings, 1, 60), collapse=" || "), "\n")
