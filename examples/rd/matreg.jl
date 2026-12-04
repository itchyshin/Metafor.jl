# Examples of R help page matreg (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
using Statistics: cov, cor, mean
using LinearAlgebra: diag
# mtcars (R datasets package): loaded from the CSV folder
mt_names = ["mpg", "cyl", "disp", "hp", "drat", "wt", "qsec", "vs", "am", "gear", "carb"]
_mtd = rd_data("mtcars")
mtcars = Float64.(hcat([getproperty(_mtd, Symbol(c)) for c in mt_names]...))
n = size(mtcars, 1)
############################################################################

### first an example unrelated to meta-analysis, simply demonstrating that
### one can obtain the same results from lm() and matreg()

### fit a regression model with lm() to the 'mtcars' dataset
# L15-L16 lm() and summary() are base R reference fits; there is nothing to translate.

### covariance matrix of the dataset
S = cov(mtcars)
mu = vec(mean(mtcars; dims=1))

### fit the same regression model using matreg()
res = matreg("mpg ~ hp + wt + am"; R=(mat=S, names=mt_names), cov=true, means=mu, n=n)
@step "L24" summary(res)
# harness:begin
@step "L24" @rec "L24" res
# harness:end

### specify the outcome and predictors as character vectors
res = matreg("mpg", ["hp", "wt", "am"]; R=(mat=S, names=mt_names), cov=true, means=mu, n=n)
@step "L29" summary(res)
# harness:begin
@step "L29" @rec "L29" res
# harness:end

### specify the outcome and predictors as indices
res = matreg(1, [4, 6, 9]; R=(mat=S, names=mt_names), cov=true, means=mu, n=n)
@step "L34" summary(res)
# harness:begin
@step "L34" @rec "L34" res
# harness:end

### copy the 'mtcars' dataset to 'dat' and standardize all variables
# Julia: dat[] <- scale(dat) and the lm() fit are base R and are not translated

### fit a regression model with lm() to obtain standardized regression coefficients ('betas')

### correlation matrix of the dataset
R = cor(mtcars)

### fit the same regression model using matreg()
res = matreg("mpg", ["hp", "wt", "am"]; R=(mat=R, names=mt_names), n=n)
@step "L49" summary(res)
# harness:begin
@step "L49" @rec "L49" res
# harness:end

### note: the standard errors of the betas should not be used to construct CIs
### as they assume that the null hypothesis (H0: beta_j = 0) is true

### construct the var-cov matrix of correlations in R
V = Matrix{Float64}(rcalc(R; ni=n).V)

### fit the same regression model using matreg() but now supply V
res = matreg("mpg", ["hp", "wt", "am"]; R=(mat=R, names=mt_names), V=V)
@step "L59" summary(res)
# harness:begin
@step "L59" @rec "L59" res
# harness:end


### the standard errors computed in this way can now be used to construct
### CIs for the betas (here, the difference is relatively small)

############################################################################

### copy data into 'dat'

### construct dataset and var-cov matrix of the correlations
const LV = ["acog.perf", "asom.perf", "conf.perf", "acog.asom", "acog.conf", "asom.conf"]
tmp = rcalc(RFormula("ri ~ var1 + var2 | study"); ni=:ni, data=load_dataset("dat.craft2003"))
d = Dict{Symbol,Any}(Symbol(nm) => c for (nm, c) in zip(tmp.dat.names, tmp.dat.columns))   # rma_mv() looks variables up by Symbol
lab = [string(v) for v in (d[Symbol("var1.var2")] isa RFactor ? Metafor.Reshape.labels(d[Symbol("var1.var2")]) : d[Symbol("var1.var2")])]

### turn var1.var2 into a factor with the desired order of levels
# Julia: rma_mv() takes the levels of a character column in alphabetical order and rejects HFactor, so the desired level order is
# forced by prefixing the labels with their position (the coefficient names differ from R, the order is R's).
d[Symbol("var1.var2")] = ["$(findfirst(==(l), LV)):$l" for l in lab]

### multivariate random-effects model
res = rma_mv(d[:yi], Matrix{Float64}(tmp.V); mods="~ 0 + var1.var2", random="~ var1.var2 | study", struct_="UN", data=d)
@rec "L80" res

### restructure estimated mean correlations into a 4x4 matrix
Rm = vec2mat(vec(res.beta))
@rec "L85" round.(Rm; digits=3)

### check that order in vcov(res) corresponds to order in R
@rec "L88" round.(res.vb; digits=4)
names4 = ["perf", "acog", "asom", "conf"]

### fit regression model with 'perf' as outcome and 'acog', 'asom', and 'conf' as predictors
@step "L91" @rec "L91" matreg(1, 2:4; R=(mat=Rm, names=names4), V=res.vb)

### can also specify variable names
@step "L94" @rec "L94" matreg("perf", ["acog", "asom", "conf"]; R=(mat=Rm, names=names4), V=res.vb)
# the r-to-z block is in R's not-run block; its translation is in the not-run block below


############################################################################

### a different example based on van Houwelingen et al. (2002)

### create dataset in long format
dl = to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=load_dataset("dat.colditz1994"), append=false)
dlc = Dict{Symbol,Any}(Symbol(nm) => c for (nm, c) in zip(dl.names, dl.columns))
es = escalc("PLO"; xi=dlc[:out1], mi=dlc[:out2])
grp = [string(v) == "2" ? "con" : "exp" for v in (dlc[:group] isa RFactor ? Metafor.Reshape.labels(dlc[:group]) : dlc[:group])]   # factor(group, levels=c(2,1), labels=c("con","exp"))
lblv(v) = [string(x) for x in (v isa RFactor ? Metafor.Reshape.labels(v) : v)]
dat_long = (study=lblv(dlc[:study]), group=grp, out1=dlc[:out1], out2=dlc[:out2], yi=es.yi, vi=es.vi)
@rec "L119" dat_long

### fit bivariate model
res = rma_mv(dat_long.yi, dat_long.vi; mods="~ 0 + group", random="~ group | study", struct_="UN", data=dat_long, method="ML")
@rec "L124" res

### regression of log(odds)_exp on log(odds)_con
@step "L127" @rec "L127" matreg(2, 1; R=res.G, cov=true, means=vec(res.beta), n=res.g_levels_comb_k[1])

### but the SE of the 'con' coefficient is not computed correctly, since we treat res$G above as if
### it was a var-cov matrix computed from raw data based on res$g.levels.comb.k (= 13) data points

### fit bivariate model and get the var-cov matrix of the estimates in res$G
# Julia: R passes control=list(nearpd=TRUE) here; that control is not available yet, so the fit is run without it.
# Without it the Hessian of this fit cannot be inverted, res.vvc stays empty, and the last call below stops.
res = rma_mv(dat_long.yi, dat_long.vi; mods="~ 0 + group", random="~ group | study", struct_="UN", data=dat_long, method="ML",
             cvvc="varcov")

### now use res$vvc as the var-cov matrix of the estimates in res$G
@step "L137" @rec "L137" matreg(2, 1; R=res.G, cov=true, means=vec(res.beta), V=res.vvc)
