# Examples of R help page coef.matreg (topic methods.matreg, metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

# mtcars (R datasets package): exported to $METADAT_CSV_DIR/mtcars.csv with write.csv(mtcars, row.names=FALSE)
mt_names = ["mpg", "cyl", "disp", "hp", "drat", "wt", "qsec", "vs", "am", "gear", "carb"]
_mtd = rd_data("mtcars")
mtcars = Float64.(hcat([getproperty(_mtd, Symbol(c)) for c in mt_names]...))
using Statistics: cov, mean
using LinearAlgebra: diag
### fit a regression model with lm() to the 'mtcars' dataset
### covariance matrix of the dataset
S = cov(mtcars)
# lines 10-19 of the R example fit the same model with lm(), which is base R; there is nothing to translate there.

### fit the same regression model using matreg()
res = matreg("mpg ~ hp + wt + am"; R=(mat=S, names=mt_names), cov=true, means=vec(mean(mtcars; dims=1)), n=size(mtcars, 1))
@step "L27" summary(res)
# harness:begin
@step "L27" @rec "L27" res
# harness:end
@step "L28" @rec "L28" coef(res)
@step "L29" @rec "L29" vcov(res)
@step "L30" @rec "L30" se(res)
@step "L31" @rec "L31" sigma(res)
@step "L32" @rec "L32" confint(res)
@step "L33" @rec "L33" logLik(res)
@step "L34" @rec "L34" AIC(res)
@step "L35" @rec "L35" BIC(res)
