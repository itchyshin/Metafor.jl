# Examples of R help page aggregate.escalc (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy data into 'dat' and examine data  (the metadat data sets are escalc objects in R; wrap them here)
dk = load_dataset("dat.konstantopoulos2011")
dat = escalc("GEN"; yi=:yi, vi=:vi, data=dk)

### aggregate estimates to the district level, assuming independent sampling
### errors for multiples studies/schools within the same district
agg = aggregate(dat; cluster=:district, struct_="ID", addk=true)
@rec "L15" agg

### copy data into 'dat' and examine data
da = load_dataset("dat.assink2016")

### note: 'dat' is an 'escalc' object
# Julia: class(dat) is not translated

### turn 'dat' into a regular data frame
# Julia: as.data.frame() is not needed, da holds plain columns

### turn data frame into an 'escalc' object
dat = escalc("SMD"; yi=:yi, vi=:vi, data=da)

### aggregate the estimates to the study level, assuming a CS structure for
### the sampling errors within studies with a correlation of 0.6
agg = aggregate(dat; cluster=:study, rho=0.6)
@rec "L35" agg

### use vcalc() and then the V argument
V = vcalc(:vi, :study; obs=:esid, data=da, rho=0.6)
agg = aggregate(dat; cluster=:study, V=V)
@rec "L40" agg

### use a correlation of 0.7 for effect sizes corresponding to the same type of
### delinquent behavior and a correlation of 0.5 for effect sizes corresponding
### to different types of delinquent behavior
V = vcalc(:vi, :study; type=:deltype, obs=:esid, data=da, rho=[0.7, 0.5])
agg = aggregate(dat; cluster=:study, V=V)
@rec "L47" agg

### reshape 'dat.ishak2007' into long format (R: reshape(direction="long", ...), then order, drop NA yi)
di = load_dataset("dat.ishak2007")
rows = Tuple{String,Float64,Float64,Float64,Float64,Float64}[]
for t in 1:4, i in eachindex(di.study)
    y = getproperty(di, Symbol("y$(t)i"))[i]; v = getproperty(di, Symbol("v$(t)i"))[i]
    push!(rows, (String(di.study[i]), Float64(di.mdur[i]), Float64(di.mbase[i]), Float64(t),
                 ismissing(y) ? NaN : y, ismissing(v) ? NaN : v))
end
sort!(rows; by=r -> (r[1], r[4]))
filter!(r -> !isnan(r[5]), rows)
long = (study=[r[1] for r in rows], mdur=[r[2] for r in rows], mbase=[r[3] for r in rows], time=[r[4] for r in rows],
        yi=[r[5] for r in rows], vi=[r[6] for r in rows])
@rec "L56" (yi=long.yi[1:8], vi=long.vi[1:8])   # head(dat, 8)
# Julia: wrap the long data in an escalc object, as reshape() keeps that class in R
dat = escalc("GEN"; yi=:yi, vi=:vi, data=long)

### aggregate the estimates to the study level, assuming a CAR structure for
### the sampling errors within studies with an autocorrelation of 0.9
agg = aggregate(dat; cluster=:study, struct_="CAR", time=:time, phi=0.9)
@rec "L61" (yi=agg.yi[1:5], vi=agg.vi[1:5])   # head(agg, 5)
