# Examples of R help page hettest (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### copy data from Bangert-Drowns et al. (2004) into 'dat'
dat = load_dataset("dat.bangertdrowns2004")
### fit a standard random-effects model
res = rma(dat.yi, dat.vi; data=dat)
@rec "L13" res
# hettest(res) is in \dontrun{} in the R example: not translated
