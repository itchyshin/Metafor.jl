# Examples of R help page predict.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat)

### estimated average log risk ratio with 95% CI/PI
@rec "L15" predict(res; digits=2)

### estimated average risk ratio with 95% CI/PI
@rec "L18" predict(res; transf=exp, digits=2)

### note: strictly speaking, the value obtained is the estimated median risk ratio
### because exponentiation is a non-linear transformation; but we can estimate the
### average risk ratio by using the integral transformation
@step "L23" @rec "L23" predict(res; transf=transf_exp_int, targs=res.tau2, digits=2)

### predict() can automatically extract the tau^2 value needed for the integral
### transformation from the model object, so we don't need to specify it
@step "L27" @rec "L27" predict(res; transf=transf_exp_int, digits=2)

### note: the prediction interval is not printed here, because the regular back-
### transformation gives the correct bounds for the PI (the integral transformation
### is only needed to obtain the estimated average risk ratio and its CI)

### estimate the probability that the true log risk ratio is below 0 in a new study
@step "L34" @rec "L34" predict(res; digits=2, prob="<0")

### fit mixed-effects model with absolute latitude as a moderator
res = rma(dat.yi, dat.vi; mods="~ ablat", data=dat)
### predicted average risk ratios for given absolute latitude values
@rec "L40" predict(res; transf=exp, addx=true)

### predicted average risk ratios for 10-60 degrees absolute latitude
@rec "L43" predict(res; newmods=[10, 20, 30, 40, 50, 60], transf=exp, addx=true)

### can also include the intercept term in the 'newmods' matrix
nm = hcat(ones(6), [10, 20, 30, 40, 50, 60])
@rec "L46" predict(res; newmods=nm, transf=exp, addx=true)

### apply a Bonferroni correction for obtaining the interval bounds
@rec "L49" predict(res; newmods=nm, transf=exp, addx=true, adjust=true)

### fit mixed-effects model with absolute latitude and publication year as moderators
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
### predicted average risk ratios for 10 and 60 degrees latitude in 1950 and 1980
@rec "L55" predict(res; newmods=hcat([10, 60, 10, 60], [1950, 1950, 1980, 1980]), transf=exp, addx=true)

### predicted average risk ratios for 10 and 60 degrees latitude in 1970 (row names as labels)
@rec "L58" predict(res; newmods=[10 1970; 60 1970], transf=exp)    # R row names at10/at60 not passed

### fit mixed-effects model with two moderators (one of which is a factor)
res = rma(dat.yi, dat.vi; mods="~ ablat + factor(alloc)", data=dat)
### examine how the factor was actually coded for the studies in the dataset
@rec "L64" predict(res; addx=true)

### predicted average risk ratios at 30 degrees for the three factor levels
### note: the contrast (dummy) variables need to specified explicitly here
@rec "L68" predict(res; newmods=[30, 0, 0], addx=true)   # for alternate  allocation
@rec "L69" predict(res; newmods=[30, 1, 0], addx=true)   # for random     allocation
@rec "L70" predict(res; newmods=[30, 0, 1], addx=true)   # for systematic allocation

### can also use a named vector with arbitrary order and abbreviated variable names
@step "L73" @rec "L73" predict(res; newmods=(sys=0, ran=0, abl=30))   # Julia: a NamedTuple plays the role of R's named vector
@step "L74" @rec "L74" predict(res; newmods=(sys=0, ran=1, abl=30))
@step "L75" @rec "L75" predict(res; newmods=(sys=1, ran=0, abl=30))
