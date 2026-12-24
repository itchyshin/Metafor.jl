# Examples of R help page plot.vif.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### only the model fit runs in R: vif(sim=TRUE) and plot() are inside \dontrun{}, so they are not translated
### copy data from Bangert-Drowns et al. (2004) into 'dat'
dat = load_dataset("dat.bangertdrowns2004")
### fit mixed-effects meta-regression model
res = rma(dat.yi, dat.vi; mods="~ length + wic + feedback + info + pers + imag + meta", data=dat)

### use the simulation approach to analyze the size of the VIFs