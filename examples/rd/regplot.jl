# Examples of R help page regplot (metafor 5.3-4), translated to Julia.
# CairoMakie is not available in the example server, so the plot calls return the plot data only.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy BCG vaccine data into 'dat'
dat_bcg = load_dataset("dat.bcg")

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

############################################################################
### fit mixed-effects model with absolute latitude as a moderator
res = rma(dat.yi, dat.vi; mods="~ ablat", data=dat)
@rec "L18" res

### draw plot
regplot(res; mod="ablat", xlab="Absolute Latitude")
### adjust x-axis limits and back-transform to risk ratios
regplot(res; mod="ablat", xlab="Absolute Latitude", xlim=(0, 60), transf=exp)
### also extend the prediction limits for the regression line
regplot(res; mod="ablat", xlab="Absolute Latitude", xlim=(0, 60), predlim=(0, 60), transf=exp)
### add the prediction interval to the plot, add a reference line at 1, and add a legend
regplot(res; mod="ablat", pi=true, xlab="Absolute Latitude", xlim=(0, 60), predlim=(0, 60), transf=exp, refline=1, legend=true)
### label points outside of the prediction interval
regplot(res; mod="ablat", pi=true, xlab="Absolute Latitude", xlim=(0, 60), predlim=(0, 60), transf=exp, refline=1,
        legend=true, label="piout", labsize=0.8)

############################################################################
### fit mixed-effects model with absolute latitude and publication year as moderators
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
@rec "L42" res

### plot the marginal relationships
regplot(res; mod="ablat", xlab="Absolute Latitude")
regplot(res; mod="year", xlab="Publication Year")

############################################################################
### fit a quadratic polynomial meta-regression model
res = rma(dat.yi, dat.vi; mods="~ ablat + I(ablat^2)", data=dat)
@rec "L52" res

### compute predicted values using predict()
xs = collect(range(0, 60; length=601))
tmp = predict(res; newmods=hcat(xs, xs .^ 2))

### can now pass these results to the 'pred' argument (and have to specify xvals accordingly)
@step "L59" regplot(res; mod="ablat", pred=tmp, xlab="Absolute Latitude", xlim=(0, 60), xvals=xs)
### back-transform to risk ratios and add reference line
@step "L62" regplot(res; mod="ablat", pred=tmp, xlab="Absolute Latitude", xlim=(0, 60), xvals=xs, transf=exp, refline=1)

############################################################################
### fit a model with an interaction between a quantitative and a categorical predictor
### (note: only for illustration purposes; this model is too complex for this dataset)
res = rma(dat.yi, dat.vi; mods="~ ablat * alloc", data=dat)
@rec "L70" res

### draw bubble plot but do not add regression line or CI
tmp = regplot(res; mod="ablat", xlab="Absolute Latitude", xlim=(0, 60), pred=false, ci=false)

### add regression lines for the three alloc levels (the lines() drawing calls are base R, not translated)
xs = collect(range(0, 60; length=100))
z = zeros(100); o = ones(100)
preds = predict(res; newmods=hcat(xs, z, z, z, z))
preds = predict(res; newmods=hcat(xs, o, z, xs, z))
preds = predict(res; newmods=hcat(xs, z, o, z, xs))

### add points back to the plot (so they are on top of the lines)
points_regplot(tmp)   # R: points(tmp)

############################################################################
### an example where we place a dichotomous variable on the x-axis

### dichotomize the 'random' variable
dat.random = Float64.(dat.alloc .== "random")

### fit mixed-effects model with this dummy variable as moderator
res = rma(dat.yi, dat.vi; mods="~ random", data=dat)
@rec "L96" res

### draw bubble plot
regplot(res; mod="random")
### draw bubble plot and add a nicer x-axis
regplot(res; mod="random", xlab="Method of Treatment Allocation")   # Julia: axis() is a base R graphics call, not translated

############################################################################
### an example where we place a categorical variable with more than two levels
### on the x-axis; this is done with a small trick, representing the moderator
### as a polynomial regression model

### fit mixed-effects model with a three-level factor
res = rma(dat.yi, dat.vi; mods="~ alloc", data=dat)
@rec "L113" res

### compute the predicted pooled effect for each level of the factor
@rec "L116" predict(res; newmods=[0.0 0.0; 1.0 0.0; 0.0 1.0])

### represent the three-level factor as a quadratic polynomial model
levs = sort(unique(dat.alloc))
dat.anum = Float64[findfirst(==(a), levs) for a in dat.alloc]
res = rma(dat.yi, dat.vi; mods="~ poly(anum, degree=2, raw=TRUE)", data=dat)
@rec "L121" res

### compute the predicted pooled effect for each level of the factor
### (note that these values are exactly the same as above)
pred = predict(res; newmods=[1.0 1.0; 2.0 4.0; 3.0 9.0])
@rec "L126" pred

### draw bubble plot, placing the linear (1:3) term on the x-axis and add a
### nicer x-axis for the three levels
@step "L130" regplot(res; mod=2, pred=pred, xvals=[1, 2, 3], xlim=(1, 3), xlab="Allocation Method")
