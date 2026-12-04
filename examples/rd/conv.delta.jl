# Examples of R help page conv.delta (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
na(v...) = Union{Missing,Float64}[x === nothing ? missing : float(x) for x in v]
# NamedTuple of columns <-> the data-frame type that the conv_*() functions take and return (HelperFrame)
hf(x::NamedTuple) = HelperFrame(String.(collect(keys(x))), Any[collect(v) for v in values(x)])
nt(x::HelperFrame) = (; (Symbol(n) => Metafor.getcol(x, n) for n in x.names)...)
_nt(df) = (; (Symbol(n) => df[!, n] for n in names(df))...)   # a DataFrame as a NamedTuple of columns
nt(x) = x
# R: escalc(..., data=dat) fills yi/vi of a NamedTuple data set; here the Escalc result is merged back into the NamedTuple
withyv(d, es) = merge(d, (yi=es.yi, vi=es.vi))
dropcols(d, names...) = (; (k => v for (k, v) in pairs(d) if !(k in names))...)

############################################################################

### the following examples illustrate that the use of the delta method (with numeric derivatives)
### yields essentially identical results as the analytic calculations that are done by escalc()

### compute logit transformed proportions and corresponding sampling variances for two studies
@rec "L15" escalc("PLO"; xi=[5, 12], ni=[40, 80])

### compute raw proportions and corresponding sampling variances for the two studies
dat = escalc("PR"; xi=[5, 12], ni=[40, 80])
@rec "L19" dat

### apply the logit transformation (note: this yields the same values as above with measure="PLO")
@step "L22" @rec "L22" nt(conv_delta(; yi=dat.yi, vi=dat.vi, transf=transf_logit))

### using the 'data' argument
d2 = hf((yi=collect(dat.yi), vi=collect(dat.vi)))
@step "L25" @rec "L25" nt(conv_delta(; yi=:yi, vi=:vi, data=d2, transf=transf_logit, var_names=["yi.t", "vi.t"]))

### or replace the existing 'yi' and 'vi' values
@step "L28" @rec "L28" nt(conv_delta(; yi=:yi, vi=:vi, data=d2, transf=transf_logit, replace="all"))

######################################

### use escalc() with measure D2ORN which transforms standardized mean differences (computed
### from means and standard deviations) into the corresponding log odds ratios
dn = load_dataset("dat.normand1999")
@step "L34" @rec "L34" escalc("D2ORN"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dn)

### use escalc() to compute standardized mean differences (without the usual bias correction) and
### then apply the same transformation to the standardized mean differences
es = escalc("SMD"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dn, correct=false)
dat = hf(merge(_nt(dn), (yi=collect(es.yi), vi=collect(es.vi))))
@step "L41" @rec "L41" nt(conv_delta(; yi=:yi, vi=:vi, data=dat, transf=transf_dtolnor_norm, replace="all"))

######################################

### an example where the transformation function takes additional arguments

### use escalc() with measure RPB which transforms standardized mean differences (computed
### from means and standard deviations) into the corresponding point-biserial correlations
@step "L49" @rec "L49" escalc("RPB"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dn)

### use escalc() to compute standardized mean differences (without the usual bias correction) and
### then apply the same transformation to the standardized mean differences
@step "L56" @rec "L56" nt(conv_delta(; yi=:yi, vi=:vi, data=dat, transf=transf_dtorpb, n1i=:n1i, n2i=:n2i, replace="all"))

############################################################################

### a more elaborate example showing how this function could be used in the data
### preparation steps for a meta-analysis of standardized mean differences (SMDs)

# Julia: a NamedTuple of columns stands in for data.frame()
dat = (study=collect(1.0:6),
       m1i=na(2.03, nothing, nothing, nothing, nothing, nothing), sd1i=na(0.95, nothing, nothing, nothing, nothing, nothing),
       n1i=na(32, 95, 145, nothing, nothing, nothing),
       m2i=na(1.25, nothing, nothing, nothing, nothing, nothing), sd2i=na(1.04, nothing, nothing, nothing, nothing, nothing),
       n2i=na(30, 99, 155, nothing, nothing, nothing),
       tval=na(nothing, 2.12, nothing, nothing, nothing, nothing), dval=na(nothing, nothing, 0.37, nothing, nothing, nothing),
       ai=na(nothing, nothing, nothing, 26, nothing, nothing), bi=na(nothing, nothing, nothing, 58, nothing, nothing),
       ci=na(nothing, nothing, nothing, 11, nothing, nothing), di=na(nothing, nothing, nothing, 74, nothing, nothing),
       or=na(nothing, nothing, nothing, nothing, 2.56, nothing), lower=na(nothing, nothing, nothing, nothing, 1.23, nothing),
       upper=na(nothing, nothing, nothing, nothing, 5.30, nothing),
       corr=na(nothing, nothing, nothing, nothing, nothing, 0.32), ntot=na(nothing, nothing, nothing, nothing, nothing, 86))
@rec "L71" dat

### study types:
### 1) reports means and SDs so that the SMD can be directly calculated
### 2) reports the t-statistic from an independent samples t-test (and group sizes)
### 3) reports the standardized mean difference directly (and group sizes)
### 4) dichotomized the continuous dependent variable and reports the resulting 2x2 table
### 5) dichotomized the continuous dependent variable and reports an odds ratio with 95% CI
### 6) treated the group variable continuously and reports a Pearson product-moment correlation

### use escalc() to directly compute the SMD and its variance for studies 1, 2, and 3
@step "L82" begin
    es = escalc("SMD"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, ti=:tval, di=:dval, data=dat)
    global dat = withyv(dat, es)
    @rec "L84" dat
end

### use escalc() with measure OR2DN to compute the SMD value for study 4
@step "L87" begin
    es = escalc("OR2DN"; ai=:ai, bi=:bi, ci=:ci, di=:di, data=dat, replace=false)
    global dat = withyv(dat, es)
    @rec "L88" dat
end

### use conv.wald() to convert the OR and CI into the log odds ratio and its variance for study 5
@step "L91" begin
    global dat = merge(dat, nt(conv_wald(; out=:or, ci_lb=:lower, ci_ub=:upper, data=hf(dat), transf=log, var_names=["lnor", "vlnor"])))
    @rec "L93" dat
end

### use conv.delta() to transform the log odds ratio into the SMD value for study 5
@step "L96" begin
    global dat = merge(dat, nt(conv_delta(; yi=:lnor, vi=:vlnor, data=hf(dat), transf=transf_lnortod_norm, var_names=["yi", "vi"])))
    @rec "L98" dat
end

### remove the lnor and vlnor variables (no longer needed)
dat = dropcols(dat, :lnor, :vlnor)

### use escalc() with measure COR to compute the sampling variance of ri for study 6
@step "L105" begin
    es = escalc("COR"; ri=:corr, ni=:ntot, data=dat, var_names=["ri", "vri"])
    global dat = merge(dat, (ri=es.yi, vri=es.vi))   # var_names=c("ri","vri"): the estimates are stored under ri/vri
    @rec "L106" dat
end

### use conv.delta() to transform the correlation into the SMD value for study 6
@step "L109" begin
    global dat = merge(dat, nt(conv_delta(; yi=:ri, vi=:vri, data=hf(dat), transf=transf_rtod, var_names=["yi", "vi"])))
    @rec "L110" dat
end

### remove the ri and vri variables (no longer needed)
dat = dropcols(dat, :ri, :vri)

### now variable 'yi' is complete with the SMD values for all studies
@rec "L117" dat

### fit an equal-effects model to the SMD values
@step "L120" @rec "L120" rma(dat.yi, dat.vi; method="EE")

############################################################################

### a more elaborate example showing how this function could be used in the data
### preparation steps for a meta-analysis of correlation coefficients

dat = (study=collect(1.0:6),
       ri=na(0.42, nothing, nothing, nothing, nothing, nothing), tval=na(nothing, 2.85, nothing, nothing, nothing, nothing),
       phi=na(nothing, nothing, nothing, 0.27, nothing, nothing), ni=na(93, 182, nothing, 112, nothing, nothing),
       ai=na(nothing, nothing, nothing, nothing, 61, nothing), bi=na(nothing, nothing, nothing, nothing, 36, nothing),
       ci=na(nothing, nothing, nothing, nothing, 39, nothing), di=na(nothing, nothing, nothing, nothing, 57, nothing),
       or=na(nothing, nothing, nothing, nothing, nothing, 1.86), lower=na(nothing, nothing, nothing, nothing, nothing, 1.12),
       upper=na(nothing, nothing, nothing, nothing, nothing, 3.10),
       m1i=na(nothing, nothing, 54.1, nothing, nothing, nothing), sd1i=na(nothing, nothing, 5.79, nothing, nothing, nothing),
       n1i=na(nothing, nothing, 66, 75, nothing, nothing),
       m2i=na(nothing, nothing, 51.7, nothing, nothing, nothing), sd2i=na(nothing, nothing, 6.23, nothing, nothing, nothing),
       n2i=na(nothing, nothing, 65, 88, nothing, nothing))
@rec "L137" dat

### study types:
### 1) reports the correlation coefficient directly
### 2) reports the t-statistic from a t-test of H0: rho = 0
### 3) dichotomized one variable and reports means and SDs for the two corresponding groups
### 4) reports the phi coefficient, marginal counts, and total sample size
### 5) dichotomized both variables and reports the resulting 2x2 table
### 6) dichotomized both variables and reports an odds ratio with 95% CI

### use escalc() to directly compute the correlation and its variance for studies 1 and 2
@step "L148" begin
    es = escalc("COR"; ri=:ri, ni=:ni, ti=:tval, data=dat)
    global dat = withyv(dat, es)
    @rec "L149" dat
end

### use escalc() with measure RBIS to compute the biserial correlation for study 3
@step "L152" begin
    es = escalc("RBIS"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dat, replace=false)
    global dat = withyv(dat, es)
    @rec "L154" dat
end

### use conv.2x2() to reconstruct the 2x2 table for study 4
@step "L157" begin
    global dat = merge(dat, nt(conv_2x2(; ri=:phi, ni=:ni, n1i=:n1i, n2i=:n2i, data=hf(dat))))
    @rec "L158" dat
end

### use escalc() with measure RTET to compute the tetrachoric correlation for studies 4 and 5
@step "L161" begin
    es = escalc("RTET"; ai=:ai, bi=:bi, ci=:ci, di=:di, data=dat, replace=false)
    global dat = withyv(dat, es)
    @rec "L162" dat
end

### use conv.wald() to convert the OR and CI into the log odds ratio and its variance for study 6
@step "L165" begin
    global dat = merge(dat, nt(conv_wald(; out=:or, ci_lb=:lower, ci_ub=:upper, data=hf(dat), transf=log, var_names=["lnor", "vlnor"])))
    @rec "L167" dat
end

### use conv.delta() to estimate the tetrachoric correlation from the log odds ratio for study 6
@step "L170" begin
    global dat = merge(dat, nt(conv_delta(; yi=:lnor, vi=:vlnor, data=hf(dat), transf=transf_lnortortet_pearson, var_names=["yi", "vi"])))
    @rec "L172" dat
end

### remove the lnor and vlnor variables (no longer needed)
dat = dropcols(dat, :lnor, :vlnor)

### now variable 'yi' is complete with the correlations for all studies
@rec "L179" dat

### fit an equal-effects model to the correlations
@step "L182" @rec "L182" rma(dat.yi, dat.vi; method="EE")
