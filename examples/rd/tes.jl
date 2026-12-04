# Examples of R help page tes (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_dorn = load_dataset("dat.dorn2007")
es = escalc("RR"; ai=Symbol("x.a"), n1i=Symbol("n.a"), ci=Symbol("x.p"), n2i=Symbol("n.p"), data=dat_dorn)
dat = (yi=es.yi, vi=es.vi)

### conduct test of excess significance (using test="chi2" to speed things up)
@rec "L12" tes(dat.yi; vi=dat.vi, test="chi2")

### same as fitting an EE model and then passing the object to the function
res = rma(dat.yi, dat.vi; data=dat, method="EE")
@rec "L16" tes(res; test="chi2")

thetas = range(0, 1; length=101)
pvals = [tes(dat.yi; vi=dat.vi, test="chi2", theta=th)["pval"] for th in thetas]
# plot()/abline() are base-R graphics calls; not translated
sav = tes(dat.yi; vi=dat.vi, test="chi2")

alphas = range(0.01, 0.99; length=101)
pvals = [tes(dat.yi; vi=dat.vi, test="chi2", alpha=a)["pval"] for a in alphas]

### illustrate limit estimate (value of theta where p-value of test is equal to tes.alpha)
### examine significance of test as a function of alpha (to examine 'significance chasing')
