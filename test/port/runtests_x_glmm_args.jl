# SPDX-License-Identifier: GPL-2.0-only
# Argument handling of rma_peto(), rma_glmm() and the location-scale rma_uni() against live R (metafor 5.3-4):
# R's error messages word for word, and R's match.arg() for `link`, control$optimizer and control$optmethod
# (an exact name, a unique abbreviation, otherwise an error). Oracle test/port/oracle_x_glmm/oracle.json (generator
# make_x_glmm.R beside it; simulated data stored in the oracle). Fits: rtol 1e-6 (nlminb / constrOptim estimates).
# Run: julia --project=. test/port/runtests_x_glmm_args.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const XO = JSON.parsefile(joinpath(@__DIR__, "oracle_x_glmm", "oracle.json"))
const XD = (; (Symbol(k) => Float64.(v) for (k, v) in XO["d"])...)
const XT = (; (Symbol(k) => Float64.(v) for (k, v) in XO["tb"])...)
xquiet(f) = with_logger(f, NullLogger())
xls(; kw...) = rma_uni(XD.yi, XD.vi; data=XD, kw...)
xtab(f; kw...) = f(; ai=XT.ai, bi=XT.bi, ci=XT.ci, di=XT.di, kw...)
const XCALLS = Dict(
    "peto_add3" => () -> xtab(rma_peto; add=[1, 2, 3]),
    "peto_to3" => () -> xtab(rma_peto; to=["all", "all", "all"]),
    "peto_drop3" => () -> xtab(rma_peto; drop00=[true, true, true]),
    "mh_add3" => () -> xtab(rma_mh; add=[1, 2, 3]),
    "glmm_nomeas" => () -> xtab(rma_glmm),
    "link_bad" => () -> xls(scale="~ z", link="bad"),
    "link_bad_uni" => () -> xls(link="bad"),
    "link_abbrev" => () -> xls(scale="~ z", link="ident"),
    "link_l" => () -> xls(scale="~ z", link="l"),
    "link_uni" => () -> xls(link="ident"),
    "opt_bogus" => () -> xls(scale="~ z", control=Dict("optimizer" => "bogus")),
    "opt_ambig" => () -> xls(scale="~ z", control=Dict("optimizer" => "n")),
    "opt_abbrev" => () -> xls(scale="~ z", control=Dict("optimizer" => "nlmi")),
    "opt_full" => () -> xls(scale="~ z", control=Dict("optimizer" => "nlminb")),
    "optm_bogus" => () -> xls(scale="~ z", control=Dict("optmethod" => "bogus")),
    "optm_bogus2" => () -> xls(scale="~ z", control=Dict("optimizer" => "optim", "optmethod" => "bogus")))
xnum(v) = Float64[parse(Float64, z) for z in (v isa AbstractVector ? v : [v])]

@testset "x-glmm argument handling" begin
    @test Set(keys(XCALLS)) == Set(keys(XO["cases"]))
    for (id, want) in sort!(collect(XO["cases"]); by=first)
        @testset "$id" begin
            got = try xquiet(XCALLS[id]) catch e; e end
            if haskey(want, "error")
                @test got isa Exception
                got isa Exception && @test occursin(want["error"], sprint(showerror, got))
            else
                @test !(got isa Exception)
                got isa Exception && continue
                @test isapprox(vec(got.beta), xnum(want["beta"]); rtol=1e-6)
                @test isapprox(vec(collect(got.tau2)), xnum(want["tau2"]); rtol=1e-6)
                if want["class"] == "rma.ls"
                    @test got.link == want["link"]
                    @test isapprox(vec(got.alpha), xnum(want["alpha"]); rtol=1e-6)
                end
            end
        end
    end
    # the abbreviation is the same fit as the full name
    @test xquiet(XCALLS["opt_abbrev"]).alpha == xquiet(XCALLS["opt_full"]).alpha
end
