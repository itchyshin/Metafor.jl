# Examples of R help page predict.matreg (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))


# mtcars (R datasets package): exported to $METADAT_CSV_DIR/mtcars.csv with write.csv(mtcars, row.names=FALSE)
mt_names = ["mpg", "cyl", "disp", "hp", "drat", "wt", "qsec", "vs", "am", "gear", "carb"]
_mtd = rd_data("mtcars")
mtcars = Float64.(hcat([getproperty(_mtd, Symbol(c)) for c in mt_names]...))
using Statistics: cov, mean
using LinearAlgebra: diag
### fit a regression model with lm() to the 'mtcars' dataset
### obtain a predicted value
### covariance matrix of the dataset
S = cov(mtcars)
# the lm() fit and predict(lm, ..., interval="confidence") (R line 12) have no counterpart in this package.
### fit the same regression model using matreg()
res = matreg("mpg ~ hp + wt + am"; R=(mat=S, names=mt_names), cov=true, means=vec(mean(mtcars; dims=1)), n=size(mtcars, 1))

### obtain the same predicted value (named vector newmods=c(hp=120, wt=4.2, am=1))
### obtain the same predicted value
@step "L22" @rec "L22" matreg_predict(res, [120, 4.2, 1]; names=["hp", "wt", "am"])
