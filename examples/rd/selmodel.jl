# Examples of R help page selmodel (metafor 5.3-4), translated to Julia.
# All selmodel() calls are inside \dontrun in R (they are slow), so only the rma/predict/funnel calls are run.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### example from Citkowicz and Vevea (2017) for beta selection model
### copy data into 'dat' and examine data
dat = load_dataset("dat.baskerville2012")
@rec "L14" dat

### fit random-effects model
res = rma(dat.smd, dat.se .^ 2; data=dat, method="ML", digits=3)
@rec "L18" res

### funnel plot
funnel(res; ylim=(0, 0.6), xlab="Standardized Mean Difference")

### fit beta selection model
### fit mixed-effects meta-regression model with 'blind' dummy variable as moderator
res = rma(dat.smd, dat.se .^ 2; data=dat, mods="~ blind", method="ML", digits=3)
@rec "L42" res

### predicted average effect for studies that do not and that do use blinding
@rec "L45" predict(res; newmods=[0.0, 1.0])

### fit beta selection model

############################################################################
### example from Preston et al. (2004)
### copy data into 'dat' and examine data
dat = load_dataset("dat.hahn2001")
@rec "L60" dat

### meta-analysis of (log) odds rations using the Mantel-Haenszel method
res = rma_mh(; measure="OR", ai=dat.ai, n1i=dat.n1i, ci=dat.ci, n2i=dat.n2i, data=dat, digits=2, slab=dat.study)
@rec "L64" res

### calculate log odds ratios and corresponding sampling variances
es = escalc("OR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat, drop00=true)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat.yi = es.yi
dat.vi = es.vi
@rec "L68" dat

### fit equal-effects model
res = rma(dat.yi, dat.vi; data=dat, method="EE")

### predicted odds ratio (with 95% CI)
@rec "L74" predict(res; transf=exp, digits=2)

### funnel plot
funnel(res; atransf=exp, at=log.([0.01, 0.1, 1, 10, 100]), ylim=(0, 2))

### fit half-normal, negative-exponential, logistic, and power selection models
### fit selection models including standard error as precision measure (note: using
### scaleprec=FALSE here since Preston et al. (2004) did not use the rescaling)

############################################################################
### meta-analysis on the effect of environmental tobacco smoke on lung cancer risk
### copy data into 'dat' and examine data
dat = load_dataset("dat.hackshaw1998")
@rec "L138" dat

### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat, method="ML")
@rec "L142" res

### funnel plot
funnel(res; atransf=exp, at=log.([0.25, 0.5, 1, 2, 4, 8]), ylim=(0, 0.8))

### step function selection model

############################################################################
### meta-analysis on the effect of the color red on attractiveness ratings
### copy data into 'dat', select only results for male raters, and examine data
dat = load_dataset("dat.lehmann2018")
dat = dat[dat.Gender .== "Males", :]
@rec "L167" dat

### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat, method="ML")
@rec "L171" res

### step function selection model (3PSM)

############################################################################
### validity of student ratings example from Vevea & Woods (2005)
### copy data into 'dat' and examine data
dat = load_dataset("dat.cohen1981")
dat = dat[:, [1, 4, 5]]       # R: dat[c(1,4,5)]
@rec "L190" dat

### calculate r-to-z transformed correlations and corresponding sampling variances
es = escalc("ZCOR"; ri=:ri, ni=:ni, data=dat)
dat.yi = es.yi
dat.vi = es.vi
@rec "L194" dat

### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat, method="ML", digits=3)
@rec "L198" res

### predicted average correlation (with 95% CI)
@rec "L201" predict(res; transf=transf_ztor)

### funnel plot
funnel(res; ylim=(0, 0.4))

### selection functions from Vevea & Woods (2005)
tab = (steps       = [0.005, 0.01, 0.05, 0.10, 0.25, 0.35, 0.50, 0.65, 0.75, 0.90, 0.95, 0.99, 0.995, 1],
       delta_mod_1 = [1, 0.99, 0.95, 0.80, 0.75, 0.65, 0.60, 0.55, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50],
       delta_sev_1 = [1, 0.99, 0.90, 0.75, 0.60, 0.50, 0.40, 0.35, 0.30, 0.25, 0.10, 0.10, 0.10, 0.10],
       delta_mod_2 = [1, 0.99, 0.95, 0.90, 0.80, 0.75, 0.60, 0.60, 0.75, 0.80, 0.90, 0.95, 0.99, 1.00],
       delta_sev_2 = [1, 0.99, 0.90, 0.75, 0.60, 0.50, 0.25, 0.25, 0.50, 0.60, 0.75, 0.90, 0.99, 1.00])
### apply step function model with a priori chosen selection weights
