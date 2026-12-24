# Examples of R help page rma.uni (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat_bcg = load_dataset("dat.bcg")  # Julia: bundled metadat dataset, as a DataFrame

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)  # Julia: Symbols name the data columns
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi  # Julia: data are a DataFrame; copy() then assigning columns adds them

### fit a random-effects model using the log risk ratios and sampling variances as input
### note: method="REML" is the default, so one could leave this out
@rec "L13" rma(dat.yi, dat.vi; data=dat, method="REML")

### fit a random-effects model using the log risk ratios and standard errors as input
### note: the second argument of rma() is for the *sampling variances*, so we use the
### named argument 'sei' to supply the standard errors to the function
dat.sei = sqrt.(dat.vi)
@rec "L19" rma(dat.yi; sei=dat.sei, data=dat)

### fit a random-effects model supplying the 2x2 table cell frequencies to the function
### and requesting that log risk ratios (measure="RR") should be computed based on the data
@rec "L23" rma(; measure="RR", ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg, data=dat)

### fit a mixed-effects model with two moderators (absolute latitude and publication year)
@rec "L26" rma(dat.yi, dat.vi; mods=hcat(dat.ablat, dat.year), data=dat)  # Julia: hcat for cbind()

### using a model formula to specify the same model
@rec "L29" rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)  # Julia: formulas are strings

### using a model formula as part of the yi argument
@step "L32" @rec "L32" rma("yi ~ ablat + year", dat.vi; data=dat)

### manual dummy coding of the allocation factor
dat.alloc_random = Float64.(dat.alloc .== "random")
dat.alloc_alternate = Float64.(dat.alloc .== "alternate")
dat.alloc_systematic = Float64.(dat.alloc .== "systematic")  # Julia: stored as data columns for the formula

### test the allocation factor (in the presence of the other moderators)
### note: 'alternate' is the reference level of the allocation factor,
###       since this is the dummy/level we leave out of the model
### note: the intercept is the first coefficient, so with btt=2:3 we test
###       coefficients 2 and 3, corresponding to the coefficients for the
###       allocation factor
@rec "L45" rma(dat.yi, dat.vi; mods="~ alloc_random + alloc_systematic + year + ablat", data=dat, btt=2:3)

### using a model formula to specify the same model
@rec "L48" rma(dat.yi, dat.vi; mods="~ factor(alloc) + year + ablat", data=dat, btt=2:3)

### factor() is not needed as character variables are automatically converted to factors
res = rma(dat.yi, dat.vi; mods="~ alloc + year + ablat", data=dat, btt=2:3)
@rec "L52" res

### test all pairwise differences between the 'alloc' levels
@rec "L55" anova(res; X=pairmat(res; btt="alloc"))  # Julia: pairmat takes the model explicitly

### subgrouping versus using a single model with a factor (subgrouping provides
### an estimate of tau^2 within each subgroup, but the number of studies in each
### subgroup is quite small; the model with the allocation factor provides a
### single estimate of tau^2 based on a larger number of studies, but assumes
### that tau^2 is the same within each subgroup)
res_a = rma(dat.yi, dat.vi; data=dat, subset=dat.alloc .== "alternate")  # Julia: subset is a boolean vector
res_r = rma(dat.yi, dat.vi; data=dat, subset=dat.alloc .== "random")
res_s = rma(dat.yi, dat.vi; data=dat, subset=dat.alloc .== "systematic")
@rec "L65" res_a
@rec "L66" res_r
@rec "L67" res_s
res = rma(dat.yi, dat.vi; mods="~ 0 + factor(alloc)", data=dat)
@rec "L69" res

############################################################################

### demonstrating that Q_E + Q_M = Q_Total for fixed-effects models
### note: this does not work for random/mixed-effects models, since Q_E and
### Q_Total are calculated under the assumption that tau^2 = 0, while the
### calculation of Q_M incorporates the estimate of tau^2
res = rma(dat.yi, dat.vi; data=dat, method="FE")
@rec "L78" res  # this gives Q_Total
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat, method="FE")
@rec "L80" res  # this gives Q_E and Q_M
@rec "L81" res.QE + res.QM

### decomposition of Q_E into subgroup Q-values
res = rma(dat.yi, dat.vi; mods="~ factor(alloc)", data=dat)
@rec "L85" res
res_a = rma(dat.yi, dat.vi; data=dat, subset=dat.alloc .== "alternate")
res_r = rma(dat.yi, dat.vi; data=dat, subset=dat.alloc .== "random")
res_s = rma(dat.yi, dat.vi; data=dat, subset=dat.alloc .== "systematic")
@rec "L91" res_a.QE  # Q-value within subgroup "alternate"
@rec "L92" res_r.QE  # Q-value within subgroup "random"
@rec "L93" res_s.QE  # Q-value within subgroup "systematic"
@rec "L95" res.QE
@rec "L96" res_a.QE + res_r.QE + res_s.QE

############################################################################

### an example of a location-scale model
dat = load_dataset("dat.bangertdrowns2004")

### fit a standard random-effects model
res = rma(dat.yi, dat.vi; data=dat)
@rec "L105" res

### fit the same model as a location-scale model
res = rma(dat.yi, dat.vi; scale="~ 1", data=dat)
@rec "L109" res

### check that we obtain the same estimate for tau^2
@rec "L112" predict(res; newscale=1, transf=exp)

### add the total sample size (per 100) as a location and scale predictor
dat.ni100 = dat.ni ./ 100
res = rma(dat.yi, dat.vi; mods="~ ni100", scale="~ ni100", data=dat)
@rec "L117" res

### variables in the location and scale parts can differ
res = rma(dat.yi, dat.vi; mods="~ ni100 + meta", scale="~ ni100 + imag", data=dat)
@rec "L121" res
