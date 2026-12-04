# Examples of R help page anova.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# anova() for rma.mv fits lives in a file that older Metafor.jl versions do not include
hasmethod(anova, Tuple{RmaMv,RmaMv}) || rd_load("tr_other_rma_mv_extractor_diagnostic_methods.jl")

dat0 = load_dataset("dat.bcg")

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi

### fit random-effects model
res1 = rma(dat.yi, dat.vi; data=dat, method="ML")
@rec "L13" res1

### fit mixed-effects model with two moderators (absolute latitude and publication year)
res2 = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat, method="ML")
@rec "L17" res2

### Wald-type test of the two moderators
@rec "L20" anova(res2)

### alternative way of specifying the same test
@rec "L23" anova(res2; X=[0.0 1 0; 0 0 1])

### corresponding likelihood ratio test
@rec "L26" anova(res1, res2)

### Wald-type test of a linear combination
@step "L29" @rec "L29" anova(res2; X=[1.0 35 1970])

### use predict() to obtain the same linear combination (with its CI)
@rec "L32" predict(res2; newmods=[35.0 1970])

### Wald-type tests of several linear combinations
Xc = hcat(ones(7), collect(0.0:10:60), fill(1970.0, 7))
@rec "L35" anova(res2; X=Xc)

### adjust for multiple testing with the Bonferroni method
@rec "L38" anova(res2; X=Xc, adjust="bonf")

### mixed-effects model with three moderators
res3 = rma(dat.yi, dat.vi; mods="~ ablat + year + alloc", data=dat, method="ML")
@rec "L42" res3

### Wald-type test of the 'alloc' factor
@rec "L45" anova(res3; btt=4:5)

### instead of specifying the coefficient numbers, grep for "alloc"
@rec "L48" anova(res3; btt="alloc")

### specify a list for the 'btt' argument  (the list form of anova() is anova_list() in this package)
@step "L51" @rec "L51" anova_list(res3; btt=[2, 3, 4:5])

### adjust for multiple testing with the Bonferroni method
@step "L54" @rec "L54" anova_list(res3; btt=[2, 3, 4:5], adjust="bonf")

############################################################################

### an example of doing LRTs of variance components in more complex models
dk = load_dataset("dat.konstantopoulos2011")
res = rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=dk)

### likelihood ratio test of the district-level variance component
res0 = rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=dk, sigma2=[0.0, NaN])
@step "L64" @rec "L64" anova(res, res0)

### likelihood ratio test of the school-level variance component
res0 = rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=dk, sigma2=[NaN, 0.0])
@step "L68" @rec "L68" anova(res, res0)

### likelihood ratio test of both variance components simultaneously
res0 = rma_mv(dk.yi, dk.vi; data=dk)
@step "L72" @rec "L72" anova(res, res0)

############################################################################

### an example illustrating a workflow involving cluster-robust inference
da = load_dataset("dat.assink2016")

### assume that the effect sizes within studies are correlated with rho=0.6
V = vcalc(:vi, :study; obs=:esid, data=da, rho=0.6)

### fit multilevel model using this approximate V matrix
res = rma_mv(da.yi, V; random="~ 1 | study/esid", data=da)
@rec "L84" res

### likelihood ratio tests of the two variance components
res0 = rma_mv(da.yi, V; random="~ 1 | study/esid", data=da, sigma2=[0.0, NaN])
@step "L88" @rec "L88" anova(res, res0)
res0 = rma_mv(da.yi, V; random="~ 1 | study/esid", data=da, sigma2=[NaN, 0.0])
@step "L90" @rec "L90" anova(res, res0)

### use cluster-robust methods for inferences about the fixed effects
# Julia: robust(res, cluster=study, clubSandwich=TRUE) is skipped, it fails in R itself (clubSandwich not installed)

### examine if 'deltype' is a potential moderator
# Julia: skipped as well, the clubSandwich step needs a package that is not installed in R

### note: the (denominator) dfs for the omnibus F-test are very low, so the results
### of this test may not be trustworthy; consider using cluster wild bootstrapping
