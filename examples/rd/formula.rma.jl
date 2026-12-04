# Examples of R help page formula.rma (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# no numbers recorded by R (formula output)
slab = ["$(a), $(Int(y))" for (a, y) in zip(load_dataset("dat.bcg").author, load_dataset("dat.bcg").year)]
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, slab=slab)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
# formula_rma() reads the call stored by fit_call(), so the fits are made through fit_call()
### copy BCG vaccine data into 'dat'
### calculate log risk ratios and corresponding sampling variances
@step "L11" begin
    res = fit_call(rma, dat.yi, dat.vi; mods="~ ablat + alloc", data=dat)
    formula_rma(res; type="mods")
end
@step "L14" begin
    res = fit_call(rma, "yi ~ ablat + alloc", dat.vi; data=dat)
    formula_rma(res; type="yi")
end

### mixed-effects meta-regression model
### specify moderators via 'yi' argument