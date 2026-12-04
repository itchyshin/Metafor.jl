# Examples of R help page to.long (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat_bcg = load_dataset("dat.bcg")
### convert data to long format
@rec "L9" dat_bcg
dat_long = to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
@rec "L11" dat_long

### extra long format
dat = to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, vlong=true)
@rec "L15" dat

### select variables to append
dat_long = to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, append=["author", "year"])
@rec "L20" dat_long
dat_long = to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, append=[2, 3])
@rec "L23" dat_long

### convert data to long format
dat_hart = load_dataset("dat.hart1999")
dat_long = to_long("IRR"; x1i=:x1i, x2i=:x2i, t1i=:t1i, t2i=:t2i, data=dat_hart, var_names=["id", "group", "events", "ptime"])
@rec "L28" dat_long

### convert data to long format
dat_normand = load_dataset("dat.normand1999")
dat_long = to_long("MD"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dat_normand,
                   var_names=["id", "group", "mean", "sd", "n"])
@rec "L34" dat_long
