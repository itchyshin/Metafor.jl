# Examples of R help page dfround (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
# coef(summary(res)) in R is the coefficient table; this package has no such accessor, so build it from the fit's components
tab = HelperFrame(["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"], [vec(res.beta), res.se, res.zval, res.pval, res.ci_lb, res.ci_ub];
                  rownames=["intrcpt", "ablat", "year"])
# the harness cannot index a HelperFrame by name, so its columns are passed as overrides (names with '.' -> '_')
colsof(f) = (estimate=f.cols[1], se=f.cols[2], zval=f.cols[3], pval=f.cols[4], ci_lb=f.cols[5], ci_ub=f.cols[6])
@step "L11" @rec "L11" colsof(tab)
@step "L12" @rec "L12" colsof(dfround(tab; digits=[2, 3, 2, 3, 2, 2]))
