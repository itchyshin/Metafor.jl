# SPDX-License-Identifier: GPL-2.0-only
# J31 trimfill-deep (13 December 2026): the element names of R's rma.uni.trimfill object against live R 5.3-4.
# R's trimfill.rma.uni() returns the rma.uni refit itself plus six elements (fill, k0, se.k0, side, k0.est, p.k0): it has no
# element "fit", and the RmaUni fields user_control and coefnames are not elements of an R rma.uni object. The port keeps them
# for its own use (x["fit"], x.coefnames, x.user_control) but does not list them among the R-facing property names
# (propertynames(x, true) lists them). The eight R-internal elements (chksumyi, chksumvi, chksumX, outdat.f, data, version, call,
# time) are not carried (contract of runtests_j27_trimfill.jl).
# Oracle: oracle_j31_trimfill_deep/oracle-j31-trimfill-deep.json (make_j31_trimfill_deep.R, live R 4.6 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j31_trimfill_deep.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_trimfill_deep", "oracle-j31-trimfill-deep.json"))
const R_INTERNAL = ["chksumyi", "chksumvi", "chksumX", "outdat.f", "data", "version", "call", "time"]
norm(s) = replace(String(s), "." => "_")
function build(c)
    r = quiet(() -> MP.rma_uni(Float64.(c["yi"]), Float64.(c["vi"]); method=c["method"]))
    return c["side"] === nothing ? quiet(() -> MP.trimfill(r)) : quiet(() -> MP.trimfill(r; side=c["side"]))
end

@testset "trimfill deep: R-facing names" begin
    for (id, c) in sort(collect(O["cases"]); by=first)
        t = build(c)
        @testset "$id" begin
            @test t["k0"] == c["k0"]
            pn = [String(s) for s in propertynames(t)]
            rn = Set(norm(n) for n in c["names"])
            @test allunique(pn)                                        # R's names are unique
            @test isempty([n for n in pn if !(n in rn)])                # no element that R's object lacks
            @test isempty([n for n in c["names"] if !(n in R_INTERNAL) && !(norm(n) in pn)])   # every other R element is there
            @test all(n -> !(norm(n) in pn), R_INTERNAL)
            # the hidden port fields stay reachable
            @test t["fit"] isa MP.RmaUni && t.fit === t["fit"]
            @test t.coefnames == vcat(c["coef_names"])
            @test t.user_control isa AbstractDict
            @test hasproperty(t, :coefnames) && hasproperty(t, :fit) && hasproperty(t, :user_control)
            pp = Set(propertynames(t, true))
            @test :fit in pp && :coefnames in pp && :user_control in pp
            @test MP.coef(t) == MP.coef(t["fit"])
        end
    end
end

@testset "trimfill deep: consumers of the hidden fields" begin
    for (id, c) in sort(collect(O["cases"]); by=first)
        t = build(c)
        @testset "$id" begin
            dm = quiet(() -> MP.deltamethod(t; fun=x -> exp.(x)))
            est = dm isa AbstractDict ? dm["tab"] : dm.tab
            @test isapprox(Float64(only(collect(est.coef))), Float64(only(c["dm_est"])); rtol=1e-9)
            txt = sprint(show, MIME"text/plain"(), t)
            @test occursin("Estimated number of missing studies on the $(t["side"]) side: $(c["k0"])", txt)
        end
    end
end
