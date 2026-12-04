# Examples of R help page addpoly.default (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
# Graphics only (R recorded no numbers for this topic): the plot calls record their primitives in a Recorder (draw=false).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat0 = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat0.author, dat0.year)]

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0)
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi

### fit mixed-effects model with absolute latitude as a moderator
res = rma(dat.yi, dat.vi; mods="~ ablat", slab=slab, data=dat)

### forest plot of the observed risk ratios
fo = nothing
@step "L15" (global fo = forest_trace(res; addfit=false, atransf=exp, xlim=[-9, 5], ylim=[-5, 16], cex=0.9,
                    order=Float64.(dat0.ablat), ilab=reshape(Float64.(dat0.ablat), :, 1), ilab_lab=["Lattitude"],
                    ilab_xpos=[-4.5], header="Author(s) and Year"))

### predicted average log risk ratios for 10, 30, and 50 degrees absolute latitude
x = predict(res; newmods=reshape([10.0, 30.0, 50.0], :, 1))

### add predicted average risk ratios to the forest plot
@step "L23" addpoly_default(Float64.(x.pred); sei=Float64.(x.se), rows=-2,
                            mlab=["- at 10 Degrees", "- at 30 Degrees", "- at 50 Degrees"], rec=fo.rec)
@step "L24" begin
    Metafor.abline!(fo.rec; h=0)
    Metafor.text!(fo.rec, -9, -1, "Model-Based Estimates:"; pos=4, cex=0.9, font=2)
end
@rec "DONE" nothing   # R recorded no numbers; this only (re)creates the output file so that errors are visible
