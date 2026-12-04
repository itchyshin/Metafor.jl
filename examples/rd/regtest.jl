# Examples of R help page regtest (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy data into 'dat' and examine data
dat0 = load_dataset("dat.egger2001")

keep = (1:length(dat0.ai)) .!= 16                    # R: subset=-16
### calculate log odds ratios and corresponding sampling variances (but remove ISIS-4 trial)
es = escalc("OR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat0, subset=keep)
dat = (n1i=dat0.n1i[keep], n2i=dat0.n2i[keep], yi=es.yi, vi=es.vi)

### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat)
@rec "L16" res

### classical Egger test
@rec "L19" regtest(res; model="lm")
### mixed-effects meta-regression version of the Egger test
@rec "L22" regtest(res)

### same tests, but passing the estimates to the function directly
@rec "L25" regtest(dat.yi; vi=dat.vi, model="lm")
@rec "L26" regtest(dat.yi; vi=dat.vi)

### dat$yi
### if dat$yi is computed with escalc(), sample size information is stored in attributes
@rec "L29" dat.yi

### sample sizes are not stored with yi in this package (R keeps them as an attribute), so supply them manually
nitotal = dat.n1i .+ dat.n2i
### then this will also work
@step "L32" @rec "L32" regtest(dat.yi; vi=dat.vi, ni=nitotal, predictor="ni")
### similarly when passing a model object to the function
@step "L35" @rec "L35" regtest(res; model="lm", predictor="ni", ni=nitotal)
@step "L36" @rec "L36" regtest(res; model="lm", predictor="ninv", ni=nitotal)
@step "L37" @rec "L37" regtest(res; predictor="ni", ni=nitotal)
@step "L38" @rec "L38" regtest(res; predictor="ninv", ni=nitotal)
### otherwise have to supply sample sizes manually
### this removes the 'ni' attribute from 'yi'
@step "L43" @rec "L43" regtest(dat.yi; vi=dat.vi, ni=nitotal, predictor="ni")
res = rma(dat.yi, dat.vi; data=dat)
@step "L45" @rec "L45" regtest(res; predictor="ni", ni=nitotal)

### standard funnel plot (with standard errors on the y-axis)
@step "L48" funnel(res; refline=0)

### regression test (by default the standard errors are used as predictor)
reg = regtest(res)
@rec "L52" reg

### add regression line to funnel plot
# lines(...) is a base-R drawing call on the funnel plot; not translated

### regression test (using the sampling variances as predictor)
reg = regtest(res; predictor="vi")

### add regression line to funnel plot (using the sampling variances as predictor)
### add legend
# lines(...) / legend(...) are base-R drawing calls; not translated

### testing for asymmetry after accounting for the influence of a moderator
res = rma(dat.yi, dat.vi; mods="~ year", data=(yi=dat.yi, vi=dat.vi, year=dat0.year[keep]))
@rec "L71" regtest(res; model="lm")
@rec "L72" regtest(res)
