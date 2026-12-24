# SPDX-License-Identifier: GPL-2.0-only
# selmodel(type = "stepcon"), default optimizer (Rsolnp), against a full-precision oracle on two forms of the data
# (22 December 2026).
#
# Why: the oracle of runtests_jlfix15.jl holds R's results for R's own doubles but stores the data with 15 significant
# digits, so that test feeds the port slightly different data than R fitted. Its pinned case mol3 (dat.molloy2014,
# steps 0.05, 0.3, 1) kept R's upper-tail quantile out of the default optimizer (commit 6402f0d4 was taken back).
# oracle_stepcon_fullprec/oracle.tsv (make-oracle.R, R 4.6.0, metafor 5.3-4, Rsolnp 2.0.1, macOS arm64) runs R on both
# forms, with inputs and results in hexadecimal:
#   full : the doubles R holds;   s15 : the doubles read from the 15-digit text (inputs-s15.tsv, make-inputs.jl).
# What R gives for mol3: the standard error on the s15 form is 6.5e-5 from the one on the full form, the same distance
# the port is from the pinned number with the upper tail on. So R supports the upper tail on both forms, and the
# pinned case of runtests_jlfix15.jl (tolerance 1e-5 against the full-form number) cannot pass on its 15-digit data.
#
# With R's upper-tail quantile for every optimizer the port equals R bit for bit on 22 of the 28 fits (19 before):
# full 10 of 14 (9 before; mol3 joins), s15 12 of 14 (10 before; mol3 and mcd4 join). The six that differ are recorded
# as broken bitwise and are checked at their measured distance: mcd4 and bcgmod on the full form (deltas on the bound 1,
# a flat ridge), raud3 (tau^2 at 0, 3.9e-11 in beta) and hacktau (tau^2 fixed, 2.9e-7) on both forms.
# The bitwise comparison runs only where the R-order path is on (macOS arm64 with R's libraries).
using Test, Logging
using Metafor
const MF = Metafor
const FP_IN = Dict{Tuple{String,String,String},Vector{Float64}}(); const FP_OUT = Dict{Tuple{String,String,String},Vector{Float64}}()
const FP_ERR = Dict{Tuple{String,String},String}()
fpv(s) = [z == "NA" ? NaN : parse(Float64, z) for z in split(s)]
for l in readlines(joinpath(@__DIR__, "oracle_stepcon_fullprec", "oracle.tsv"))
    startswith(l, "#") && continue
    f = split(l, '\t')
    f[1] == "in" ? (FP_IN[(f[2], f[3], f[4])] = fpv(f[5])) : f[4] == "error" ? (FP_ERR[(f[2], f[3])] = f[5]) : (FP_OUT[(f[2], f[3], f[4])] = fpv(f[5]))
end
const FP_CASES = [
    ("hack3", "hack", (;), (type="stepcon", steps=[0.025, 0.5, 1])), ("bd4", "bd", (;), (type="stepcon", steps=[0.025, 0.10, 0.50, 1])),
    ("bask2", "bask", (;), (type="stepcon", steps=[0.05, 1])), ("mcd4", "mcd", (;), (type="stepcon", steps=[0.01, 0.05, 0.2, 1])),
    ("mol3", "mol", (;), (type="stepcon", steps=[0.05, 0.3, 1])), ("bcgmod", "bcg", (mods=true,), (type="stepcon", steps=[0.05, 0.5, 1], alternative="less")),
    ("hack2s", "hack", (;), (type="stepcon", steps=[0.05, 0.2, 1], alternative="two.sided")), ("hackEE", "hack", (method="EE",), (type="stepcon", steps=[0.025, 0.5, 1])),
    ("bcgless", "bcg", (;), (type="stepcon", steps=[0.05, 0.5, 1], alternative="less")), ("raud3", "raud", (;), (type="stepcon", steps=[0.05, 0.10, 1])),
    ("hackREML", "hack", (method="REML",), (type="stepcon", steps=[0.025, 0.5, 1])), ("hacktau", "hack", (tau2=0.02,), (type="stepcon", steps=[0.025, 0.5, 1])),
    ("precdec", "hack", (;), (type="stepcon", steps=[0.025, 0.5, 1], prec="sei", decreasing=true)),
    ("delta2fix", "bd", (;), (type="stepcon", steps=[0.025, 0.10, 0.50, 1], delta=[NaN, 0.8, NaN, NaN]))]
# not bitwise: (form, case) => largest relative distance allowed over beta, se, tau2, delta, se.delta (measured: 5.1e-7 ... 2.6e-2)
const FP_NOT_BITWISE = Dict(("full", "mcd4") => 1e-5, ("full", "bcgmod") => 5e-2, ("full", "raud3") => 1e-9, ("full", "hacktau") => 1e-6,
                            ("s15", "raud3") => 1e-9, ("s15", "hacktau") => 1e-6)
const FP_FIELDS = ["beta", "se", "tau2", "delta", "se.delta", "ll"]
fprel(a, b) = maximum((isnan(a[i]) && isnan(b[i])) ? 0.0 : abs(a[i] - b[i]) / max(abs(b[i]), 1e-300) for i in eachindex(b); init=0.0)
fpbit(a, b) = length(a) == length(b) && all(i -> a[i] === b[i] || (isnan(a[i]) && isnan(b[i])), eachindex(b))
function fpfit(form, d, fk, sk)
    kw = Dict{Symbol,Any}(:method => get(fk, :method, "ML"))
    get(fk, :mods, false) && (kw[:mods] = (ablat=FP_IN[(form, d, "ablat")],))
    haskey(fk, :tau2) && (kw[:tau2] = fk.tau2)
    r = with_logger(NullLogger()) do
        MF.selmodel(MF.rma(FP_IN[(form, d, "yi")], FP_IN[(form, d, "vi")]; kw...); sk...)
    end
    Dict("beta" => vec(Float64.(r.beta)), "se" => vec(Float64.(r.se)), "tau2" => [Float64(r.tau2)], "delta" => vec(Float64.(r.delta)),
         "se.delta" => vec(Float64.(collect(r.se_delta))), "ll" => [Float64(r.ll)])
end

@testset "the oracle: R on the two forms of mol3" begin
    sf = FP_OUT[("full", "mol3", "se")][1]; ss = FP_OUT[("s15", "mol3", "se")][1]
    @test sf === 0x1.4a703e8ece728p-3                       # the number behind the pinned case of runtests_jlfix15.jl
    @test 6e-5 < abs(ss - sf) / sf < 7e-5                   # R itself, on the 15-digit data: outside that test's 1e-5
    @test all(haskey(FP_OUT, (form, c[1], "ll")) for form in ("full", "s15") for c in FP_CASES)
    @test FP_ERR[("full", "nosteps")] == FP_ERR[("s15", "nosteps")] == "Must specify the 'steps' argument for this type of selection model."
end

@testset "stepcon, default optimizer: bit for bit against R on both forms of the data" begin
    if MF._selr_on()
        nbit = 0
        for form in ("full", "s15"), (id, d, fk, sk) in FP_CASES
            got = fpfit(form, d, fk, sk)
            allbit = all(fpbit(got[f], FP_OUT[(form, id, f)]) for f in FP_FIELDS)
            nbit += allbit
            @testset "$form $id" begin
                if haskey(FP_NOT_BITWISE, (form, id))
                    @test_broken allbit
                    @test maximum(fprel(got[f], FP_OUT[(form, id, f)]) for f in FP_FIELDS[1:5]) <= FP_NOT_BITWISE[(form, id)]
                    @test fprel(got["ll"], FP_OUT[(form, id, "ll")]) <= 1e-4
                else
                    for f in FP_FIELDS
                        @test fpbit(got[f], FP_OUT[(form, id, f)])
                    end
                end
            end
        end
        @test nbit == 22
    else
        @info "selmodel R-order path is off here: the bitwise stepcon comparison is skipped"
        @test_skip false
    end
end
