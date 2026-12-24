# Examples of R help page conv.2x2 (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
na(v...) = Union{Missing,Float64}[x === nothing ? missing : float(x) for x in v]
# NamedTuple of columns <-> the data-frame type that the conv_*() functions take and return (HelperFrame)
hf(x::NamedTuple) = HelperFrame(String.(collect(keys(x))), Any[collect(v) for v in values(x)])
nt(x::HelperFrame) = (; (Symbol(n) => Metafor.getcol(x, n) for n in x.names)...)
nt(x) = x

# R: chisq.test(2x2 table): statistic (with Yates' correction by default) and p-value (df = 1)
function chisq_test(tab; correct=true)
    tab = Float64.(tab)
    E = (sum(tab; dims=2) * sum(tab; dims=1)) ./ sum(tab)
    yates = correct ? min(0.5, minimum(abs.(tab .- E))) : 0.0
    stat = sum((abs.(tab .- E) .- yates) .^ 2 ./ E)
    (stat, 2 * Metafor.cdf(Metafor.Normal(), -sqrt(stat)))
end
r2(x) = round(x; digits=2)

# Julia: block() builds the data.frame of the R example, fill_block!() does the dat$... <- ... assignments
function block(scale)
    (ai=na(36scale, nothing, nothing, nothing), bi=na(86scale, nothing, nothing, nothing),
     ci=na(20scale, nothing, nothing, nothing), di=na(98scale, nothing, nothing, nothing),
     oddsratio=na(nothing, nothing, nothing, nothing), phi=na(nothing, nothing, nothing, nothing),
     chisq=na(nothing, nothing, nothing, nothing), ni=na(nothing, nothing, nothing, nothing),
     n1i=na(nothing, nothing, nothing, nothing), n2i=na(nothing, nothing, nothing, nothing))
end
function fill_block!(dat)
    dat.oddsratio[2] = r2(exp(escalc("OR"; ai=:ai, bi=:bi, ci=:ci, di=:di, data=dat).yi[1]))
    dat.phi[3] = r2(escalc("PHI"; ai=:ai, bi=:bi, ci=:ci, di=:di, data=dat).yi[1])
    dat.chisq[4] = r2(chisq_test([dat.ai[1] dat.bi[1]; dat.ci[1] dat.di[1]])[1])
    dat.ni[2:4] .= dat.ai[1] + dat.bi[1] + dat.ci[1] + dat.di[1]
    dat.n1i[2:4] .= dat.ai[1] + dat.bi[1]
    dat.n2i[2:4] .= dat.ai[1] + dat.ci[1]
    dat
end

############################################################################

### demonstration that the reconstruction of the 2x2 table works
### (note: the values in rows 2, 3, and 4 correspond to those in row 1)
dat = fill_block!(block(1))
@rec "L20" dat

### reconstruct cell frequencies for rows 2, 3, and 4
@step "L24" begin
    global dat = nt(conv_2x2(; ri=:phi, ori=:oddsratio, x2i=:chisq, ni=:ni, n1i=:n1i, n2i=:n2i, data=hf(dat)))
    @rec "L24" dat
end

### same example but with cell frequencies that are 10 times as large
dat = fill_block!(block(10))
@step "L36" begin
    global dat = nt(conv_2x2(; ri=:phi, ori=:oddsratio, x2i=:chisq, ni=:ni, n1i=:n1i, n2i=:n2i, data=hf(dat)))
    @rec "L36" dat   # slight inaccuracy in row 3 due to rounding
end

### demonstrate what happens when a true marginal count is guestimated
@step "L39" @rec "L39" escalc("PHI"; ai=[176], bi=[24], ci=[72], di=[128])
@step "L40" @rec "L40" nt(conv_2x2(; ri=0.54, ni=400, n1i=200, n2i=248))   # using the true marginal counts
@step "L41" @rec "L41" nt(conv_2x2(; ri=0.54, ni=400, n1i=200, n2i=200))   # marginal count for variable 2 is guestimated
@step "L42" @rec "L42" nt(conv_2x2(; ri=0.54, ni=400, n1i=200, n2i=50))    # marginal count for variable 2 is incompatible

### demonstrate that using the correct sign for the chi-square statistic is important
chisq = r2(chisq_test([40 60; 60 40])[1])
@step "L46" @rec "L46" nt(conv_2x2(; x2i=-chisq, ni=200, n1i=100, n2i=100))   # correct reconstruction
@step "L47" @rec "L47" nt(conv_2x2(; x2i=chisq, ni=200, n1i=100, n2i=100))    # incorrect reconstruction

### demonstrate use of the 'correct' argument
tab = [28 14; 12 18]
chisq = r2(chisq_test(tab)[1])   # chi-square test with Yates' continuity correction
@step "L52" @rec "L52" nt(conv_2x2(; x2i=chisq, ni=72, n1i=42, n2i=40))   # correct reconstruction
chisq = r2(chisq_test(tab; correct=false)[1])   # without Yates' continuity correction
@step "L54" @rec "L54" nt(conv_2x2(; x2i=chisq, ni=72, n1i=42, n2i=40))   # incorrect reconstruction
@step "L55" @rec "L55" nt(conv_2x2(; x2i=chisq, ni=72, n1i=42, n2i=40, correct=false))   # correct reconstruction

### recalculate chi-square statistic based on p-value
pval = r2(chisq_test(tab)[2])
chisq = Metafor.quantile(Metafor.Normal(), 1 - pval / 2)^2   # R: qchisq(pval, df=1, lower.tail=FALSE)
@step "L60" @rec "L60" nt(conv_2x2(; x2i=chisq, ni=72, n1i=42, n2i=40))

############################################################################

### reconstruct the 2x2 table counts for a diagnostic study
tab = [28.0 5; 7 18]

### reconstruct from the diagnostic odds ratio and the marginals
dor = tab[1, 1] * tab[2, 2] / (tab[1, 2] * tab[2, 1])
cases = tab[1, 1] + tab[2, 1]
pos = tab[1, 1] + tab[1, 2]
n = sum(tab)
@step "L73" @rec "L73" nt(conv_2x2(; ori=dor, n1i=pos, n2i=cases, ni=n))

### reconstruct from the diagnostic accuracy measures
sens = tab[1, 1] / sum(tab[:, 1])
spec = tab[2, 2] / sum(tab[:, 2])
ppv = tab[1, 1] / sum(tab[1, :])
npv = tab[2, 2] / sum(tab[2, :])
@step "L81" @rec "L81" nt(conv_2x2(; sens=sens, spec=spec, ppv=ppv, npv=npv, ni=n))

### show that only three out of the four diagnostic statistics are needed
@step "L84" @rec "L84" nt(conv_2x2(; sens=sens, spec=spec, ppv=ppv, ni=n))
@step "L85" @rec "L85" nt(conv_2x2(; sens=sens, spec=spec, npv=npv, ni=n))
@step "L86" @rec "L86" nt(conv_2x2(; sens=sens, ppv=ppv, npv=npv, ni=n))
@step "L87" @rec "L87" nt(conv_2x2(; spec=spec, ppv=ppv, npv=npv, ni=n))

### reconstruct the 2x2 table counts from rounded statistics
dor, sens, spec, ppv, npv = r2(dor), r2(sens), r2(spec), r2(ppv), r2(npv)
@step "L95" @rec "L95" nt(conv_2x2(; ori=dor, n1i=pos, n2i=cases, ni=n))
@step "L96" @rec "L96" nt(conv_2x2(; sens=sens, spec=spec, ppv=ppv, npv=npv, ni=n))
