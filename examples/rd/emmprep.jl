# Examples of R help page emmprep (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
using Statistics: mean
# R: emmprep() builds an emmeans 'emmGrid'; this package only has emmprep_args() (the inputs R passes to emmeans::qdrg()),
# and emmeans(sav, ...) is not translated. R recorded nothing for the emmeans lines, so only emmprep_args() is run for them.

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### fit meta-regression model with absolute latitude as predictor
res = rma(dat.yi, dat.vi; mods="~ ablat", data=dat)
@rec "L13" res

### create reference grid
@step "L16" emmprep_args(res)

### estimated marginal mean (back-transformed to the risk ratio scale)
# Julia: emmeans() is not translated, so there is nothing to run here

### same as the predicted effect at the mean absolute latitude
@rec "L23" predict(res; newmods=mean(dat.ablat), transf=exp, digits=3)

### fit meta-regression model with allocation factor
res = rma(dat.yi, dat.vi; mods="~ alloc", data=dat)
@rec "L27" res

### create reference grid
@step "L30" emmprep_args(res)

### estimated marginal mean using proportional cell weighting
### estimated marginal mean using equal cell weighting (this is actually the default)

cm = [mean(dat.alloc .== "random"), mean(dat.alloc .== "systematic")]   # colMeans(model.matrix(res))[-1]; reference level is 'alternate'
### same as the predicted effect using cell proportions as observed in the data
### or using equal proportions for the three groups
@rec "L42" predict(res; newmods=cm, transf=exp, digits=3)
@rec "L43" predict(res; newmods=[1 / 3, 1 / 3], transf=exp, digits=3)

### fit meta-regression model with absolute latitude and allocation as predictors
res = rma(dat.yi, dat.vi; mods="~ ablat + alloc", data=dat)
@rec "L47" res

### create reference grid
@step "L50" emmprep_args(res)

### estimated marginal mean using equal cell weighting
### same as the predicted effect at the mean absolute latitude and using equal proportions
### for the allocation factor
@rec "L58" predict(res; newmods=[mean(dat.ablat), 1 / 3, 1 / 3], transf=exp, digits=3)

### create reference grid with ablat set equal to 10, 30, and 50 degrees
@step "L61" emmprep(res; at=Dict("ablat" => [10, 30, 50]))   # emmprep() itself is not translated for rma.uni objects

### estimated marginal means at the three ablat values
### same as the predicted effect at the chosen absolute latitude values and using equal
### proportions for the allocation factor
@rec "L69" predict(res; newmods=hcat([10, 30, 50], fill(1 / 3, 3), fill(1 / 3, 3)), transf=exp, digits=3)

############################################################################

### copy data into 'dat' and examine data
mc = load_dataset("dat.mcdaniel1994")

### calculate r-to-z transformed correlations and corresponding sampling variances
es = escalc("ZCOR"; ri=:ri, ni=:ni, data=mc)
dat = copy(mc)
dat.yi = es.yi
dat.vi = es.vi

### mixed-effects model with interview type as factor
res = rma(dat.yi, dat.vi; mods="~ factor(type)", data=dat, test="knha")
@rec "L82" res
### create reference grid
@step "L85" emmprep_args(res)
### estimated marginal mean (back-transformed to the correlation scale)
### same as the predicted correlation using equal cell proportions
@rec "L92" predict(res; newmods=[1 / 3, 1 / 3], transf=transf_ztor, digits=3)
### estimated marginal means for the three interview types
### same as the predicted correlations
@rec "L99" predict(res; newmods=[0 0; 1 0; 0 1], transf=transf_ztor, digits=3)
### illustrate use of the 'df' and 'sigma' arguments
res = rma_mv(dat.yi, dat.vi; mods="~ factor(type)", random="~ 1 | study", data=dat, test="t", dfs="contain")
@rec "L104" res
### create reference grid
@step "L107" emmprep_args(res; df=154, sigma=0.1681)   # emmprep_args() is only defined for rma.uni/rma.mh/rma.peto fits

### estimated marginal mean (back-transformed to the correlation scale)