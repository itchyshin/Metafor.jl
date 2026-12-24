# Examples of R help page robust (metafor 5.3-4), translated to Julia.
# The clubSandwich=TRUE calls (L21, L31, L46, L66) fail in R itself (clubSandwich not installed) and are skipped.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))


############################################################################

### copy data from Bangert-Drowns et al. (2004) into 'dat'
dat = load_dataset("dat.bangertdrowns2004")

### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat)
@rec "L15" res

### use cluster-robust inference methods
@rec "L18" robust(res, dat.id)

### use methods from the clubSandwich package
# Julia: skipped, clubSandwich=TRUE fails in R itself (package not installed)

### fit meta-regression model
res = rma(dat.yi, dat.vi; mods="~ length", data=dat)
@rec "L25" res

### use cluster-robust inference methods
@rec "L28" robust(res, dat.id)

### use methods from the clubSandwich package
# Julia: skipped, clubSandwich=TRUE fails in R itself (package not installed)

############################################################################

### copy data from Konstantopoulos (2011) into 'dat'
dat = load_dataset("dat.konstantopoulos2011")

### fit multilevel random-effects model
res = rma_mv(dat.yi, dat.vi; random="~ 1 | district/school", data=dat)
@rec "L40" res

### use cluster-robust inference methods
@rec "L43" robust(res, dat.district)

### use methods from the clubSandwich package
# Julia: skipped, clubSandwich=TRUE fails in R itself (package not installed)

############################################################################

### copy data from Berkey et al. (1998) into 'dat'
dat = load_dataset("dat.berkey1998")

### variables v1i and v2i correspond to the 2x2 var-cov matrices of the studies;
### so use these variables to construct the V matrix (note: since v1i and v2i are
### var-cov matrices and not correlation matrices, set vi=1 for all rows)
V = vcalc(1, dat.author; rvars=[:v1i, :v2i], data=dat)

### fit multivariate model
res = rma_mv(dat.yi, V; mods="~ 0 + outcome", random="~ outcome | trial", struct_="UN", data=dat)
@rec "L60" res

### use cluster-robust inference methods
@rec "L63" robust(res, dat.trial)

### use methods from the clubSandwich package
# Julia: skipped, clubSandwich=TRUE fails in R itself (package not installed)
