# Examples of R help page to.table (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### create tables
dat_bcg = load_dataset("dat.bcg")
slab = [string(a, ", ", Int(y)) for (a, y) in zip(dat_bcg.author, dat_bcg.year)]
dat = to_table("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, slab=slab,
               rows=["Vaccinated", "Not Vaccinated"], cols=["TB+", "TB-"])
@rec "L12" dat

### create tables
dat_hart = load_dataset("dat.hart1999")
slab = [string(a, ", ", Int(y)) for (a, y) in zip(dat_hart.study, dat_hart.year)]
dat = to_table("IRR"; x1i=:x1i, x2i=:x2i, t1i=:t1i, t2i=:t2i, data=dat_hart, slab=slab,
               rows=["Warfarin Group", "Placebo/Control Group"])
@rec "L18" dat

### create tables
dat_normand = load_dataset("dat.normand1999")
dat = to_table("MD"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dat_normand,
               slab=dat_normand.source, rows=["Specialized Care", "Routine Care"])
@rec "L24" dat
