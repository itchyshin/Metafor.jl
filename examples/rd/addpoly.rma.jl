# Examples of R help page addpoly.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
# Graphics only (R recorded no numbers for this topic): the plot calls record their primitives in a Recorder (draw=false).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat0 = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat0.author, dat0.year)]
alloc = String.(dat0.alloc)

### meta-analysis of the log risk ratios using the Mantel-Haenszel method
res = rma_mh(; measure="RR", ai=dat0.tpos, bi=dat0.tneg, ci=dat0.cpos, di=dat0.cneg, slab=slab)

### forest plot of the observed risk ratios with the pooled estimate
fo = nothing
@step "L13" (global fo = forest_trace(res; atransf=exp, xlim=[-8, 6], ylim=[-3, 16]))

### meta-analysis of the log risk ratios using a random-effects model
res = rma(; measure="RR", ai=dat0.tpos, bi=dat0.tneg, ci=dat0.cpos, di=dat0.cneg)

### add the pooled estimate from the random-effects model to the forest plot
@step "L19" addpoly_rma(res; rec=fo.rec)

### forest plot with subgrouping of studies and summaries per subgroup
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0, slab=slab)
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; slab=slab)
ilab = hcat(Float64.(dat0.tpos), Float64.(dat0.tneg), Float64.(dat0.cpos), Float64.(dat0.cneg))
tmp = nothing
@step "L25" (global tmp = forest_trace(res; xlim=[-16, 4.6], at=log.([0.05, 0.25, 1, 4]), atransf=exp, ilab=ilab,
                    ilab_lab=["TB+", "TB-", "TB+", "TB-"], ilab_xpos=[-9.5, -8, -6, -4.5], cex=0.75, ylim=[-2, 27],
                    order=alloc, rows=vcat(3:4, 9:15, 20:23), mlab="RE Model for All Studies",
                    header="Author(s) and Year"))
@step "L31" begin
    Metafor.text!(tmp.rec, [-8.75, -5.25], tmp.ylim[2] - 0.2, ["Vaccinated", "Control"]; font=2)
    Metafor.text!(tmp.rec, -16, [24, 16, 5], ["Systematic Allocation", "Random Allocation", "Alternate Allocation"]; font=4, pos=4)
end
for (key, sub, row) in (("L36", "systematic", 18.5), ("L38", "random", 7.5), ("L40", "alternate", 1.5))
    @step key begin
        r = rma(dat.yi, dat.vi; data=dat, subset=alloc .== sub)
        addpoly_rma(r; row=row, mlab="RE Model for Subgroup", rec=tmp.rec)
    end
end
@rec "DONE" nothing   # R recorded no numbers; this only (re)creates the output file so that errors are visible
