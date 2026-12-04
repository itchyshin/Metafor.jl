# Examples of R help page addpoly.predict.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
# Graphics only (R recorded no numbers for this topic): the plot calls record their primitives in a Recorder (draw=false).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat0 = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat0.author, dat0.year)]
alloc = String.(dat0.alloc)

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0, slab=slab)
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi

### forest plot of the observed risk ratios
fo = nothing
@step "L13" (global fo = forest_default_trace(Float64.(dat.yi); vi=Float64.(dat.vi), measure="RR", slab=slab, atransf=exp,
                    xlim=[-9, 5], ylim=[-5, 16], at=log.([0.05, 0.25, 1, 4]), cex=0.9, order=alloc,
                    ilab=reshape(alloc, :, 1), ilab_lab=["Allocation"], ilab_xpos=[-4.5], header="Author(s) and Year"))

### fit mixed-effects model with allocation method as a moderator
res = rma(dat.yi, dat.vi; mods="~ 0 + alloc", data=dat)

### predicted log risk ratios for the different allocation methods
x = predict(res; newmods=[1.0 0 0; 0 1 0; 0 0 1])

### add predicted average risk ratios to the forest plot
@step "L25" addpoly_predict(x; efac=1.2, col="gray", addpred=true,
                            mlab=["Alternate Allocation", "Random Allocation", "Systematic Allocation"], rec=fo.rec)
@step "L27" begin
    Metafor.abline!(fo.rec; h=0)
    Metafor.text!(fo.rec, -9, -1, "Model-Based Estimates:"; pos=4, cex=0.9, font=2)
end
@rec "DONE" nothing   # R recorded no numbers; this only (re)creates the output file so that errors are visible
