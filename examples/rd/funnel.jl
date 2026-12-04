# Examples of R help page funnel (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# draw=false: the plot data are returned and no graphics package is needed

### copy BCG vaccine data into 'dat'
dat0 = load_dataset("dat.bcg")

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi

### fit random-effects model
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat0.author, dat0.year)]
res = rma(dat.yi, dat.vi; data=dat, slab=slab)

### draw a standard funnel plot
@step "L18" funnel(res; draw=false)

### show risk ratio values on x-axis (log scale)
@step "L21" funnel(res; atransf=exp, draw=false)

### label points outside of the pseudo confidence interval region
@step "L24" funnel(res; atransf=exp, label="out", draw=false)

### passing log risk ratios and sampling variances directly to the function
### note: same plot, except that the reference line is centered at zero
@step "L28" funnel(dat.yi, dat.vi; draw=false)

### the with() function can be used to avoid having to retype dat$... over and over
@step "L31" funnel(dat.yi, dat.vi; draw=false)
# Julia: with() is not needed, the columns are passed directly

### can accomplish the same thing by setting refline=0
@step "L34" funnel(res; refline=0, draw=false)

### adjust the position of the x-axis labels, number of digits, and y-axis limits
@step "L37" funnel(res; atransf=exp, at=log.([0.125, 0.25, 0.5, 1, 2]), digits=3, ylim=(0, 0.8), draw=false)

### contour-enhanced funnel plot centered at 0 (see Peters et al., 2008)
@step "L40" funnel(res; level=[90, 95, 99], shade=["white", "gray55", "gray75"], refline=0, legend=true, draw=false)

### default shades are chosen if the argument is not specified
@step "L43" funnel(res; level=[90, 95, 99], refline=0, legend=true, draw=false)

### same, but show risk ratio values on the x-axis and some further adjustments
@step "L46" funnel(res; level=[90, 95, 99], digits=3, ylim=(0, 0.8), atransf=exp, at=log.([0.125, 0.25, 0.5, 1, 2, 4, 8]), refline=0, legend=true, draw=false)

### same, but show confidence interval levels in the legend
@step "L50" funnel(res; level=[90, 95, 99], digits=3, ylim=(0, 0.8), atransf=exp, at=log.([0.125, 0.25, 0.5, 1, 2, 4, 8]), refline=0, legend=Dict("show" => "cis"), draw=false)

### illustrate the use of vectors for 'pch' and 'col'
res = rma(dat.yi, dat.vi; data=dat, subset=2:10)
# Julia: as in R, pch and col have one value per row of the full data set (13), not per study in the subset
@step "L55" funnel(res; pch=ifelse.(dat.yi .> -1, 19, 21), col=ifelse.(sqrt.(dat.vi) .> 0.3, "red", "blue"), draw=false)

### can add a second funnel via (undocumented) argument refline2
@step "L58" funnel(res; atransf=exp, at=log.([0.125, 0.25, 0.5, 1, 2, 4]), digits=3, ylim=(0, 0.8), refline2=0, draw=false)

### mixed-effects model with absolute latitude in the model
res = rma(dat.yi, dat.vi; mods="~ ablat", data=dat)
### funnel plot of the residuals
@step "L64" funnel(res; draw=false)

### simulate a large meta-analytic dataset (correlations with rho = 0.2)
### with no heterogeneity or publication bias; then try out different
### versions of the funnel plot

# Julia: the data are simulated with Julia's own random number generator, so the simulated
# values are not R's (R shows no numbers for these lines)
using Random
rng = MersenneTwister(1234)
gencor(rhoi, ni) = (x1 = randn(rng, ni); x2 = randn(rng, ni); x3 = rhoi .* x1 .+ sqrt(1 - rhoi^2) .* x2; sum((x1 .- sum(x1) / ni) .* (x3 .- sum(x3) / ni)) / sqrt(sum((x1 .- sum(x1) / ni) .^ 2) * sum((x3 .- sum(x3) / ni) .^ 2)))

k = 200   # number of studies to simulate
ni = round.(Int, [sum(randn(rng, 2) .^ 2) for _ in 1:k] .* 20 .+ 20)   # simulate sample sizes (skewed distribution); chi-square with 2 df
ri = [gencor(0.2, n) for n in ni]   # simulate correlations

res = rma(; measure="ZCOR", ri=ri, ni=ni, method="EE")   # use r-to-z transformed correlations
for (key, ya) in zip(("L84", "L85", "L86", "L87", "L88", "L89", "L90", "L91", "L92", "L93"),
                     ("sei", "vi", "seinv", "vinv", "ni", "ninv", "sqrtni", "sqrtninv", "lni", "wi"))
    @step key funnel(res; yaxis=ya, draw=false)
end
