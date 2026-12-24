# Examples of R help page print.escalc (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=load_dataset("dat.bcg"))
@rec "L10" es
### apply summary function
@step "L13" @rec "L13" summary(es)
@step "L14" begin
    s14 = summary(es; transf=exp)
    # with transf this package stores the interval bounds under the column names "ci.lb"/"ci.ub" (without transf: ci_lb/ci_ub)
    @rec "L14" s14 ci_lb=getproperty(s14, Symbol("ci.lb")) ci_ub=getproperty(s14, Symbol("ci.ub"))
end
