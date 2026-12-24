# Examples of R help page conv.fivenum (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
na(v...) = Union{Missing,Float64}[x === nothing ? missing : float(x) for x in v]
# NamedTuple of columns <-> the data-frame type that the conv_*() functions take and return (HelperFrame)
hf(x::NamedTuple) = HelperFrame(String.(collect(keys(x))), Any[collect(v) for v in values(x)])
nt(x::HelperFrame) = (; (Symbol(n) => Metafor.getcol(x, n) for n in x.names)...)
nt(x) = x
withyv(d, es) = merge(d, (yi=es.yi, vi=es.vi))

mkdat(; q3=(nothing, 10, 10, nothing), mx=(14, nothing, 14, nothing)) =
    (case=na(1, 2, 3, nothing), min=na(2, nothing, 2, nothing), q1=na(nothing, 4, 4, nothing),
     median=na(6, 6, 6, nothing), q3=na(q3...), max=na(mx...), mean=na(nothing, nothing, nothing, 7.0),
     sd=na(nothing, nothing, nothing, 4.2), n=na(20, 20, 20, 20))

# R: data.frame(attributes(dat$mean)) rounded to 3 digits: the per-column attributes tval and crit
function attrs_of(x::HelperFrame, col)
    a = Metafor.colattr(x, col)
    (; (Symbol(k) => Union{Missing,Float64}[ismissing(v) || (v isa Number && isnan(v)) ? missing : round(Float64(v); digits=3) for v in a[k]] for k in ("tval", "crit") if haskey(a, k))...)
end

# example data frame
dat = mkdat()
@rec "L13" dat

# note that study 4 provides the mean and SD directly, while studies 1-3 provide five-number
# summary values or a subset thereof (corresponding to cases 1-3 above)

# estimate means/SDs (note: existing values in 'mean' and 'sd' are not touched)
fr = nothing
@step "L19" begin
    global fr = conv_fivenum(; min=:min, q1=:q1, median=:median, q3=:q3, max=:max, n=:n, data=hf(dat))
    global dat = nt(fr)
    @rec "L20" dat
end

# check attributes (none of the tests are significant, so means/SDs are estimated for studies 1-3)
@step "L23" @rec "L23" attrs_of(fr, "mean")

# calculate the log transformed coefficient of variation and corresponding sampling variance
@step "L26" begin
    es = escalc("CVLN"; mi=:mean, sdi=:sd, ni=:n, data=dat)
    global dat = withyv(dat, es)
    @rec "L27" dat
end

# fit equal-effects model to the estimates
res = nothing
@step "L30" begin
    global res = rma(dat.yi, dat.vi; method="EE")
    @rec "L31" res
end

# estimated coefficient of variation (with 95% CI)
@step "L34" @rec "L34" predict(res; transf=exp, digits=2)

############################################################################

# example data frame
dat = mkdat()
@rec "L42" dat

# try out different methods
@step "L45" @rec "L45" nt(conv_fivenum(; min=:min, q1=:q1, median=:median, q3=:q3, max=:max, n=:n, data=hf(dat)))
# L46-L50 (set.seed(1234); conv.fivenum(..., method="qe"/"bc"/"mln"/"blue")) ERROR in R itself (the optional R
# packages estmeansd and metaBLUE are not installed), so they are skipped.

############################################################################

# example data frame
dat = mkdat(q3=(nothing, 10, 14, nothing), mx=(14, nothing, 20, nothing))
@rec "L58" dat

# for study 3, the third quartile and maximum value suggest that the data have
# a right skewed distribution (they are much further away from the median than
# the minimum and first quartile)

# estimate means/SDs
@step "L65" begin
    global fr = conv_fivenum(; min=:min, q1=:q1, median=:median, q3=:q3, max=:max, n=:n, data=hf(dat))
    global dat = nt(fr)
    @rec "L66" dat
end

# note that the mean and SD are not estimated for study 3; this is because the
# test for skewness is significant for this study
@step "L70" @rec "L70" attrs_of(fr, "mean")

# estimate means/SDs, but assume that the data for study 3 come from a log-normal distribution
# and back-transform the estimated mean/SD of the log-transformed data back to the raw data
@step "L74" begin
    global fr = conv_fivenum(; min=:min, q1=:q1, median=:median, q3=:q3, max=:max, n=:n, data=hf(dat),
                             dist=["norm", "norm", "lnorm", "norm"], replace="all")
    global dat = nt(fr)
    @rec "L76" dat
end

# this works now because the test for skewness of the log-transformed data is not significant
@step "L79" @rec "L79" attrs_of(fr, "mean")
