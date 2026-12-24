# Examples of R help page deltamethod (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
using LinearAlgebra: diag
const LV = ["acog.perf", "asom.perf", "conf.perf", "acog.asom", "acog.conf", "asom.conf"]
# rcalc() result -> Dict of columns (var1.var2 turned into a factor with the desired order of levels)
function craft(; rtoz=false)
    tmp = rcalc(RFormula("ri ~ var1 + var2 | study"); ni=:ni, data=load_dataset("dat.craft2003"), rtoz=rtoz)
    d = Dict{Symbol,Any}(Symbol(n) => c for (n, c) in zip(tmp.dat.names, tmp.dat.columns))   # rma_mv() looks variables up by Symbol
    lab = [string(v) for v in (d[Symbol("var1.var2")] isa RFactor ? Metafor.Reshape.labels(d[Symbol("var1.var2")]) : d[Symbol("var1.var2")])]
    # rma_mv() takes the levels of a character column in alphabetical order and rejects HFactor, so the desired level order is
    # forced by prefixing the labels with their position (the coefficient names differ from R, the order is R's).
    d[Symbol("var1.var2")] = ["$(findfirst(==(l), LV)):$l" for l in lab]
    (d=d, V=Matrix{Float64}(tmp.V))
############################################################################
### copy data into 'dat'
end
c = craft()
### construct dataset and var-cov matrix of the correlations
### turn var1.var2 into a factor with the desired order of levels
### multivariate random-effects model
res = rma_mv(c.d[:yi], c.V; mods="~ 0 + var1.var2", random="~ var1.var2 | study", struct_="UN", data=c.d)
@rec "L24" res
### restructure estimated mean correlations into a 4x4 matrix
R = vec2mat(vec(res.beta))
@rec "L29" round.(R; digits=3)
### check that order in vcov(res) corresponds to order in R
@rec "L32" round.(res.vb; digits=4)
### fit regression model with 'perf' as outcome and 'acog', 'asom', and 'conf' as predictors
@step "L35" @rec "L35" matreg(1, 2:4; R=(mat=R, names=["perf", "acog", "asom", "conf"]), V=res.vb)
### same analysis but using the deltamethod() function
# (R could not run these two calls when its reference output was recorded, because the R package calculus was absent,
# so the numbers of these calls are not compared with R here)
@step "L38" deltamethod(coef(res), vcov(res); fun=(r1, r2, r3, r4, r5, r6) -> (Rm = vec2mat([r1, r2, r3, r4, r5, r6]); Rm[2:4, 2:4] \ Rm[2:4, 1]))
### using a function that takes a vector as input
@step "L44" deltamethod(coef(res), vcov(res); fun=r -> (Rm = vec2mat(r); Rm[2:4, 2:4] \ Rm[2:4, 1]))

# r-to-z transformed correlations
c = craft(rtoz=true)
############################################################################
### construct dataset and var-cov matrix of the r-to-z transformed correlations
### turn var1.var2 into a factor with the desired order of levels
### multivariate random-effects model
res = rma_mv(c.d[:yi], c.V; mods="~ 0 + var1.var2", random="~ var1.var2 | study", struct_="UN", data=c.d)
@rec "L63" res
### estimate the difference between r(acog,perf) and r(asom,perf)
@step "L66" deltamethod(res; fun=(z1, z2, z3, z4, z5, z6) -> transf_ztor(z1) - transf_ztor(z2))
### using a function that takes a vector as input
@step "L71" deltamethod(res; fun=z -> transf_ztor(z[1]) - transf_ztor(z[2]))

############################################################################