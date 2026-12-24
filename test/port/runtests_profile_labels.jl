# SPDX-License-Identifier: GPL-2.0-only
# plot(profile(fit)): the axis labels and titles on the default path, against R metafor 5.3-4. profile() stores R's
# `xlab`, `title` and `exp` in its result (profile.rma.uni, profile.rma.ls, profile.rma.uni.selmodel, profile.rma.mv), so
# plot() and plot_profile() write R's labels without the fitted model being handed over: the position of a component
# when the model has several of its kind (also when another one is fixed, or when one is named in the call), and
# "Likelihood" instead of "Log-Likelihood" for exp=true.
# Oracle: oracle_profile_labels/oracle-profile-labels.json (make_profile_labels.R); labels are compared as exact strings.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_profile_labels.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_profile_labels", "oracle-profile-labels.json"))["cases"]
q(f) = with_logger(f, NullLogger())
labels(tr) = [(string(c.args["xlab"]), string(c.args["ylab"]), string(c.args["main"])) for c in tr if c.fn == "plot"]
rlabels(name) = [(String(p["xlab"]), String(p["ylab"]), String(p["main"])) for p in (OR[name] isa AbstractVector ? OR[name] : [OR[name]])]

bcg = load_dataset("dat.bcg")
dat = q(() -> escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg))
yi = Float64.(dat.yi); vi = Float64.(dat.vi); ablat = Float64.(bcg.ablat)
kn0 = load_dataset("dat.konstantopoulos2011")
kn = (yi=Float64.(kn0.yi[1:40]), vi=Float64.(kn0.vi[1:40]), district=kn0.district[1:40], school=kn0.school[1:40])
bk = load_dataset("dat.berkey1998")

u = q(() -> rma_uni(yi, vi)); uml = q(() -> rma_uni(yi, vi; method="ML"))
l1 = q(() -> rma_uni(yi, vi; scale=ones(length(yi), 1)))
l2 = q(() -> rma_uni(yi, vi; scale="~ ablat", data=(ablat=ablat,)))
s1 = q(() -> selmodel(uml; type="logistic")); s2 = q(() -> selmodel(uml; type="beta"))
m2 = q(() -> rma_mv(:yi, :vi; random=["~ 1 | district/school"], data=kn))
m2f = q(() -> rma_mv(:yi, :vi; random=["~ 1 | district/school"], data=kn, sigma2=[0.05, NaN]))
m1 = q(() -> rma_mv(:yi, :vi; random=["~ 1 | district"], data=kn))
h = q(() -> rma_mv(:yi, :vi; mods="~ 0 + outcome", random=["~ outcome | trial"], struct_="HCS", data=bk))
hf = q(() -> rma_mv(:yi, :vi; mods="~ 0 + outcome", random=["~ outcome | trial"], struct_="HCS", data=bk, tau2=[0.01, NaN]))

const CASES = Pair{String,Any}[
    "uni" => (u, (;)), "uni.sqrt" => (u, (; sqrt=true)), "uni.exp" => (u, (; exp=true)), "uni.ml.exp" => (uml, (; exp=true)),
    "ls.q1" => (l1, (;)), "ls.q2" => (l2, (;)), "ls.q2.alpha2" => (l2, (; alpha=2)), "ls.q2.exp" => (l2, (; alpha=1, exp=true)),
    "sel.d1" => (s1, (;)), "sel.d1.tau2" => (s1, (; tau2=1)), "sel.d1.delta" => (s1, (; delta=1)), "sel.d2" => (s2, (;)),
    "sel.d2.delta2" => (s2, (; delta=2)),
    "mv2" => (m2, (;)), "mv2.sigma2.2" => (m2, (; sigma2=2)), "mv2.sigma2.1" => (m2, (; sigma2=1)), "mv2.fixed" => (m2f, (;)),
    "mv2.exp" => (m2, (; exp=true)), "mv2.sigma2.2.exp" => (m2, (; sigma2=2, exp=true)), "mv1" => (m1, (;)), "mv1.exp" => (m1, (; exp=true)),
    "hcs" => (h, (;)), "hcs.tau2.2" => (h, (; tau2=2)), "hcs.rho" => (h, (; rho=1)), "hcs.fixed" => (hf, (;)),
    "hcs.fixed.tau2.2" => (hf, (; tau2=2)),
]

@testset "labels of plot(profile(fit)) without the fit" begin
    @test sort(first.(CASES)) == sort(collect(keys(OR)))
    for (name, (fit, kw)) in CASES
        @testset "$name" begin
            p = q(() -> profile(fit; steps=3, kw...))
            got = labels(q(() -> MP.plot_profile(p)).trace)
            got == rlabels(name) || println("  $name: R ", rlabels(name), "\n  ", " "^length(name), " jl ", got)
            @test got == rlabels(name)
            @test labels(q(() -> MP.plot(p; draw=false)).trace) == rlabels(name)        # the generic plot()
        end
    end
end
