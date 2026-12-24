# Examples of R help page forest.rma (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# draw=false returns R's layout list without needing a graphics package. par()/text()/abline() calls (L18-L20, L78, L106-L110,
# L135-L138) change R's graphics state only: nothing to translate.
using Statistics: mean

### meta-analysis of the log risk ratios using a random-effects model
dat_bcg = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat_bcg.author, dat_bcg.year)]
D = (draw=false,)
res = rma(; measure="RR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg, slab=slab)
### default forest plot of the log risk ratios and pooled estimate
@step "L13" forest(res; D...)

### pooled estimate in row -1; studies in rows k=13 through 1; horizontal
### lines in rows 0 and k+1; two extra lines of space at the top for headings,
### and other annotations; headings in line k+2
# Julia: the par() and text() calls that show the row numbers are not translated

### can also inspect defaults chosen
@step "L23" begin
    defaults = forest(res; D...)
    @rec "L24" defaults
end

### several forest plots illustrating the use of various arguments
@step "L27" forest(res; D...)
@step "L28" forest(res; alim=[-3, 3], D...)
@step "L29" forest(res; alim=[-3, 3], order="rev", D...)
@step "L30" forest(res; alim=[-3, 3], order="prec", D...)
@step "L31" forest(res; alim=[-3, 3], order="est", D...)
@step "L32" forest(res; alim=[-3, 3], order=dat_bcg.ablat, D...)

### various ways to show the prediction interval
@step "L35" forest(res; addpred=true, D...)
@step "L36" forest(res; predstyle="line", D...)  # same
@step "L37" forest(res; predstyle="line2", D...)  # also show the prediction interval bounds
@step "L38" forest(res; predstyle="polygon", D...)
@step "L39" forest(res; predstyle="polygon", col=["black", "white"], D...)
@step "L40" forest(res; predstyle="bar", D...)
@step "L41" forest(res; predstyle="shade", D...)
@step "L42" forest(res; predstyle="dist", D...)

### specify the predictive distribution via the 'preddist' argument
pred = predict(res)
xs = collect(range(-3, 3; length=10000))
mu = vec(res.beta)[1]; sd = pred.pi_se[1]
dens = (x=xs, y=exp.(-0.5 .* ((xs .- mu) ./ sd) .^ 2) ./ (sd * sqrt(2pi)))   # dnorm(x, mean, sd)
@step "L48" forest(res; predstyle="dist", preddist=dens, D...)

### adjust xlim values to see how that changes the plot
@step "L51" begin
    defaults = forest(res; D...)
    @rec "L52" defaults.xlim  # this shows what xlim values were chosen by default
end
# or use par("usr") to get the same values (Julia: not translated, this package returns no 'usr')
@step "L54" forest(res; xlim=[-12, 16], D...)
@step "L55" forest(res; xlim=[-18, 10], D...)
@step "L56" forest(res; xlim=[-6, 4], D...)

### illustrate the transf argument (note the asymmetric CI bounds)
@step "L59" forest(res; transf=exp, at=0:7, xlim=[-8, 12], refline=1, D...)

### illustrate the atransf argument (note that the CIs now look symmetric)
@step "L62" forest(res; atransf=exp, at=log.([0.05, 0.25, 1, 4, 20]), xlim=[-8, 7], D...)

### showweights argument
@step "L65" forest(res; atransf=exp, at=log.([0.05, 0.25, 1, 4, 20]), xlim=[-8, 8], order="prec", showweights=true, D...)

### illustrate the shade argument
@step "L69" forest(res; shade="zebra", D...)  # string
@step "L70" forest(res; shade=dat_bcg.year .>= 1970, D...)  # logical vector
@step "L71" forest(res; shade=[1, 5, 10], D...)  # numeric vector

ilab = hcat(dat_bcg.tpos, dat_bcg.tneg, dat_bcg.cpos, dat_bcg.cneg)
### forest plot with extra annotations
### note: may need to widen the plotting device to avoid overlapping text
@step "L75" forest(res; atransf=exp, at=log.([0.05, 0.25, 1, 4]), xlim=[-16, 6], ilab=ilab, ilab_lab=["TB+", "TB-", "TB+", "TB-"],
                   ilab_xpos=[-9.5, -8, -6, -4.5], cex=0.85, header="Author(s) and Year", D...)
# Julia: the text() call that adds the "Vaccinated" and "Control" headings is not translated

### mixed-effects model with absolute latitude as moderator
res = rma(; measure="RR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, mods="~ ablat", data=dat_bcg, slab=slab)

### forest plot with observed and fitted values
@step "L85" forest(res; xlim=[-9, 5], at=log.([0.05, 0.25, 1, 4]), order="fit", ilab=reshape(Float64.(dat_bcg.ablat), :, 1), ilab_xpos=[-4.5],
                   ilab_lab=["Latitude"], atransf=exp, header="Author(s) and Year", D...)

### meta-analysis of the log risk ratios using a random-effects model
res = rma(; measure="RR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg, slab=slab)
### for more complicated plots, the ylim and rows arguments may be useful
@step "L94" forest(res; D...)
@step "L95" forest(res; ylim=[-2, 16], D...)  # the default
@step "L96" forest(res; ylim=[-2, 20], D...)  # extra space in plot
@step "L97" forest(res; ylim=[-2, 20], rows=[17, 16, 15, 12, 11, 10, 9, 8, 7, 6, 3, 2, 1], D...)  # set positions

alloc_key = [findfirst(==(a), sort(unique(dat_bcg.alloc))) for a in dat_bcg.alloc]   # R: order=alloc (character): sort keys
### forest plot with subgrouping of studies
### note: may need to widen plotting device to avoid overlapping text
@step "L101" begin
    tmp = forest(res; xlim=[-16, 6], at=log.([0.05, 0.25, 1, 4]), atransf=exp, ilab=ilab, ilab_lab=["TB+", "TB-", "TB+", "TB-"],
                 ilab_xpos=[-9.5, -8, -6, -4.5], cex=0.85, ylim=[-2, 21], order=alloc_key,
                 rows=[1, 2, 5, 6, 7, 8, 9, 10, 11, 14, 15, 16, 17], header="Author(s) and Year", shade=[3, 12, 18], D...)
end
# Julia: the par() and text() calls that add the headings and subgroup labels are not translated

### see also the addpoly.rma function for an example where summaries
### for the three subgroups are added to such a forest plot

### illustrate the efac argument
@step "L116" forest(res; D...)
@step "L117" forest(res; efac=[0, 1, 1], D...)  # no vertical lines at the end of the CIs
@step "L118" forest(res; alim=[-3, 1], efac=[0, 1, 1], D...)  # still shows arrows when CIs extend beyond 'alim'

### illustrate use of the olim argument with a meta-analysis of raw proportions
### (data from Pritz, 1997); without olim=c(0,1), some of the CIs would have upper
### bounds larger than 1
pz = load_dataset("dat.pritz1997")
es = escalc("PR"; xi=pz.xi, ni=pz.ni)
res = rma(es.yi, es.vi; slab=["$(a)) $(b)" for (a, b) in zip(pz.study, pz.authors)])
@step "L125" forest(res; xlim=[-0.8, 1.6], alim=[0, 1], psize=1, refline=vec(res.beta)[1], olim=[0, 1], D...)

### an example of a forest plot where the data have a multilevel structure and
### we want to reflect this by grouping together estimates from the same cluster
dk = load_dataset("dat.konstantopoulos2011")
res = rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=dk, slab=["District $(a), School: $(b)" for (a, b) in zip(dk.district, dk.school)])
dd = vcat(0, diff(Float64.(dk.district))); dd[dd .> 0] .= 1
rows = (1:res.k) .+ cumsum(dd)
# Julia: the par() and abline() calls are not translated
@step "L136" forest(res; cex=0.5, rows=rows, ylim=[-2, maximum(rows) + 3], D...)

### another approach where clusters are shaded in a zebra style
@step "L141" forest(res; cex=0.6, shade=(indexin(dk.district, sort(unique(dk.district))) .% 2) .!= 0, D...)
