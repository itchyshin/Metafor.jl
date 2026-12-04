# Examples of R help page vif (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

# harness:begin
# For the comparison with R only: R's result is a list with nested components (vif$<coef name>$m / vif / sif), so
# vifrec() re-keys the Julia result in that layout before it is recorded. The page shows the plain vif() calls.
function vifrec(v; rename=false)
    nm = [string(n) for n in v["names"]]
    rename && (nm = [replace(n, r"^u_(\w+)$" => s"u(\1)") for n in nm])
    flat = Dict{String,Any}("vif\$" * n => Dict("m" => it["m"], "vif" => it["vif"], "sif" => it["sif"]) for (n, it) in zip(nm, v["vif"]))
    flat["vifs"] = v["vifs"]
    for a in ("bttspec", "attspec")
        haskey(v, a) && (flat[a] = v[a])
    end
    haskey(v, "table") && (flat["table"] = v["table"])
    flat
end
# harness:end

### copy data from Bangert-Drowns et al. (2004) into 'dat'
dat = load_dataset("dat.bangertdrowns2004")

### fit mixed-effects meta-regression model
res = rma(dat.yi, dat.vi; mods="~ length + wic + feedback + info + pers + imag + meta", data=dat)

### get variance inflation factors
@rec "L15" vifrec(vif(res))

### use the simulation approach to analyze the size of the VIFs
# Julia: vif(res; sim=true, seed=1234) is in the not-run block below (not run by default, as in R)

### get variance inflation factors using the re-estimation approach
@rec "L23" vifrec(vif(res; reestimate=true))

### show that VIFs are not influenced by scaling of the predictors
### to standardize the predictors (R: u <- scale)
# this package's formula parser does not support scale() (or user functions), so the standardized predictors are made by hand
# (R's scale(): mean and sd over the non-missing values) and the coefficient names are mapped back to "u(<var>)"
function scl(x)
    v = collect(skipmissing(x)); m = sum(v) / length(v); sd = sqrt(sum((v .- m) .^ 2) / (length(v) - 1))
    [ismissing(z) ? missing : (z - m) / sd for z in x]
end
for n in (:length, :wic, :feedback, :info, :pers, :imag, :meta)
    dat[!, Symbol("u_", n)] = scl(dat[!, n])
end
res = rma(dat.yi, dat.vi; mods="~ u_length + u_wic + u_feedback + u_info + u_pers + u_imag + u_meta", data=dat)
@rec "L29" vifrec(vif(res; reestimate=true); rename=true)

### get full table
@rec "L32" vifrec(vif(res; reestimate=true, table=true); rename=true)

############################################################################
### an example where the VIFs are close to 1, but actually reflect considerable
### multicollinearity as can be seen based on the simulation approach
dat0 = load_dataset("dat.mcdaniel1994")
es = escalc("ZCOR"; ri=:ri, ni=:ni, data=dat0)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; mods="~ factor(type) + factor(struct)", data=dat)
@rec "L41" res
@rec "L42" vifrec(vif(res))

### use the simulation approach to analyze the size of the VIFs
### an example for a location-scale model
res = rma(dat.yi, dat.vi; mods="~ factor(type) + factor(struct)", scale="~ factor(type) + factor(struct)", data=dat)
@rec "L54" res
v = vif(res)
@rec "L55" Dict("beta" => vifrec(v["beta"]), "alpha" => vifrec(v["alpha"]))

############################################################################
### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### fit meta-regression model where one predictor (alloc) is a three-level factor
res = rma(dat.yi, dat.vi; mods="~ ablat + alloc + year", data=dat)

### get variance inflation factors for all individual coefficients
@rec "L66" vifrec(vif(res; table=true))

### generalized variance inflation factor for the 'alloc' factor
@rec "L69" vifrec(vif(res; btt=3:4))

### can also specify a string to grep for
@rec "L72" vifrec(vif(res; btt="alloc"))

### can also specify a list for the 'btt' argument (and use the simulation approach)
