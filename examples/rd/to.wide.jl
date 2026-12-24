# Examples of R help page to.wide (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### data in long format
dat = load_dataset("dat.senn2013")
dat = dat[:, [1, 4, 3, 2, 5, 6]]   # R: dat[c(1,4,3,2,5,6)]
@rec "L11" dat

### restructure to wide format
dat = to_wide(dat; study="study", grp="treatment", ref="placebo", grpvars=[4, 5, 6])
@rec "L15" dat

### data in long format
dat = load_dataset("dat.hasselblad1998")
@rec "L19" dat

### restructure to wide format
dat = to_wide(dat; study="study", grp="trt", ref="no_contact", grpvars=[6, 7])
@rec "L23" dat
