# SPDX-License-Identifier: GPL-2.0-only
# J32 (14 December 2026): ranef() of an FE rma.mv fit. R 5.3-4 (ranef.rma.mv): `out <- NULL` is filled only inside the loop over the random-effects
# terms, so an FE fit gives NULL; with a transf FUNCTION, `out <- lapply(out, transf)` turns the NULL into list(), and R returns list() (is.null(list()) is FALSE).
# Oracle: oracle_j32/oracle-j32.json (make_j32_mv_fe_ranef.R, live R 4.6.0 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j32_mv_fe_ranef.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j32", "oracle-j32.json"))
D = O["data"]
fl(v) = Union{Missing,Float64}[x === nothing ? missing : Float64(x) for x in v]
dat = (yi=fl(D["yi"]), vi=Float64.(D["vi"]), ablat=Float64.(D["ablat"]), trial=Int.(D["trial"]))
fe  = quiet(() -> MP.rma_mv(dat.yi, dat.vi; method="FE", data=dat))
fem = quiet(() -> MP.rma_mv(dat.yi, dat.vi; mods="~ ablat", method="FE", data=dat))
re  = quiet(() -> MP.rma_mv(dat.yi, dat.vi; random=["~ 1 | trial"], method="REML", data=dat))
fit = Dict("fe" => fe, "fe-mods" => fem, "fe-level90" => fe, "fe-digits" => fe, "fe-transf" => fe, "fe-expand" => fe,
           "fe-na.exclude" => fe, "re-control" => re)
kw = Dict("fe" => (;), "fe-mods" => (;), "fe-level90" => (; level=90), "fe-digits" => (; digits=3), "fe-transf" => (; transf=exp),
          "fe-expand" => (; expand=true), "fe-na.exclude" => (; na_action="na.exclude"), "re-control" => (;))
@testset "J32 ranef of an FE rma.mv fit (live-R oracle)" begin
    for c in O["cases"]
        id = c["id"]; out = c["out"]
        res = quiet(() -> MP.ranef(fit[id]; kw[id]...))
        @testset "$id" begin
            if out["is_null"]
                @test res === nothing                       # R: NULL
            elseif id == "re-control"
                @test res isa MP.RmaList && length(res) >= 1      # R: a list with one table per random-effects term
            else
                @test res isa MP.RmaList && length(res) == 0       # R: list() (transf function applied to NULL)
            end
        end
    end
end
