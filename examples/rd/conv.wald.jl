# Examples of R help page conv.wald (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
na(v...) = Union{Missing,Float64}[x === nothing ? missing : float(x) for x in v]
# NamedTuple of columns <-> the data-frame type that the conv_*() functions take and return (HelperFrame)
hf(x::NamedTuple) = HelperFrame(String.(collect(keys(x))), Any[collect(v) for v in values(x)])
nt(x::HelperFrame) = (; (Symbol(n) => Metafor.getcol(x, n) for n in x.names)...)
nt(x) = x

### a very simple example
dat = (or=[1.37, 1.89], or_lb=[1.03, 1.60], or_ub=[1.82, 2.23])
@rec "L11" dat   # R names or.lb/or.ub are or_lb/or_ub here

### convert the odds ratios and CIs into log odds ratios with corresponding sampling variances
@step "L14" begin
    out = nt(conv_wald(; out=:or, ci_lb=:or_lb, ci_ub=:or_ub, data=hf(dat), transf=log))
    @rec "L15" out
end

############################################################################

### a more elaborate example based on the BCG vaccine dataset
d0 = load_dataset("dat.bcg")
dat = (author=d0.author, year=d0.year, tpos=d0.tpos, tneg=d0.tneg, cpos=d0.cpos, cneg=d0.cneg)   # dat.bcg[, c(2:7)]

### with complete data, we can use escalc() in the usual way
dat1 = escalc("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat)
@rec "L25" dat1

### random-effects model fitted to these data
res1 = rma(dat1.yi, dat1.vi)
@rec "L29" res1

### now suppose that the 2x2 table data are not reported in all studies, but that the
### following dataset could be assembled based on information reported in the studies
dat2 = nothing
@step "L33" begin
    s1 = summary(dat1)
    s2 = summary(dat1; transf=exp)
    r2(v) = round.(Float64.(v); digits=2)
    d2 = Dict{Symbol,Any}(:author => collect(dat.author), :year => Float64.(dat.year))
    for k in (:tpos, :tneg, :cpos, :cneg)
        d2[k] = na(getproperty(dat, k)...)
    end
    d2[:or] = na(r2(s2.yi)...); d2[:pval] = na(r2(getproperty(s1, :pval))...); d2[:ci_lb] = na(r2(getproperty(s2, Symbol("ci.lb")))...); d2[:ci_ub] = na(r2(getproperty(s2, Symbol("ci.ub")))...)
    d2[:ntot] = na((d2[:tpos] .+ d2[:tneg] .+ d2[:cpos] .+ d2[:cneg])...)
    four = (:tpos, :tneg, :cpos, :cneg)
    for i in (1, 12), k in (four..., :ci_lb, :ci_ub); d2[k][i] = missing; end        # dat2[c(1,12), c(3:6, 9:10)] <- NA
    for i in (4, 9), k in (four..., :pval); d2[k][i] = missing; end                  # dat2[c(4,9), c(3:6, 8)] <- NA
    for i in (2, 3, 5, 6, 7, 8, 10, 11, 13), k in (:or, :pval, :ci_lb, :ci_ub); d2[k][i] = missing; end  # c(7:10) <- NA
    for i in eachindex(d2[:ntot]); ismissing(d2[:tpos][i]) || (d2[:ntot][i] = missing); end   # ntot[!is.na(tpos)] <- NA
    global dat2 = (author=d2[:author], year=d2[:year], tpos=d2[:tpos], tneg=d2[:tneg], cpos=d2[:cpos], cneg=d2[:cneg],
                   or=d2[:or], pval=d2[:pval], ci_lb=d2[:ci_lb], ci_ub=d2[:ci_ub], ntot=d2[:ntot])
    @rec "L43" dat2
end

### in studies 1 and 12, authors reported only the odds ratio and the corresponding p-value
### in studies 4 and 9, authors reported only the odds ratio and the corresponding 95% CI

### use the escalc() function first to compute log odds ratios and corresponding sampling
### variances for the studies for which we have 2x2 table data
@step "L50" begin
    es = escalc("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat2)
    global dat2 = merge(dat2, (yi=es.yi, vi=es.vi))
    @rec "L51" dat2
end

### fill in the missing log odds ratios and sampling variances using conv.wald()
@step "L54" begin
    global dat2 = merge(dat2, nt(conv_wald(; out=:or, ci_lb=:ci_lb, ci_ub=:ci_ub, pval=:pval, n=:ntot, data=hf(dat2), transf=log)))
    @rec "L55" dat2
end

### random-effects model fitted to these data
@step "L58" begin
    res2 = rma(dat2.yi, dat2.vi)
    @rec "L59" res2
end

### any differences between res1 and res2 are a result of or, ci_lb, ci_ub, and pval being
### rounded in dat2 to two decimal places; without rounding, the results would be identical
