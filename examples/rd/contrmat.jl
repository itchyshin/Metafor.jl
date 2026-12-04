# Examples of R help page contrmat (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### restructure to wide format
dat = load_dataset("dat.senn2013")
dat = dat[:, [1, 4, 3, 2, 5, 6]]   # dat[c(1,4,3,2,5,6)]
dat = to_wide(dat; study="study", grp="treatment", ref="placebo", grpvars=4:6)

### add contrast matrix
dat = contrmat(dat; grp1="treatment.1", grp2="treatment.2")
@rec "L16" dat

### data in long format
dat = load_dataset("dat.hasselblad1998")

### restructure to wide format
dat = to_wide(dat; study="study", grp="trt", ref="no_contact", grpvars=6:7)

### add contrast matrix
dat = contrmat(dat; grp1="trt.1", grp2="trt.2", shorten=true, minlen=3)
@rec "L28" dat
