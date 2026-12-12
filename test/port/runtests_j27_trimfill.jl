# SPDX-License-Identifier: GPL-2.0-only
# J27 (12 December 2026): trimfill() of rma.uni fits against live R 5.3-4: 63 fits (3 data sets x methods / estimators / sides /
# test / level / ilim / weighted / maxiter) and the elements R returns that the port carries. The 37 name-set failures of the
# old record TrimfillRma_fresh_r4 are the R-internal elements chksumyi, chksumvi, chksumX, outdat.f, data, version, call, time
# (not carried, see the last testset).
# Oracle: oracle_j27/oracle-j27-trimfill.json (make_j27_trimfill.R, live R 4.6 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j27_trimfill.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j27", "oracle-j27-trimfill.json"))
fl(v) = Float64[x isa Number ? x : (x == "NA" || x === nothing ? NaN : x == "Inf" ? Inf : x == "-Inf" ? -Inf : NaN) for x in (v isa AbstractVector ? v : [v])]
fl(::Union{Missing,Nothing}) = [NaN]
const CT = Dict("DL" => 1e-9, "FE" => 1e-9, "HS" => 1e-9, "HE" => 1e-9)
tolof(c) = get(CT, get(c["fit"], "method", "DL"), 1e-6)
near(a, b, rt) = all(zip(fl(a), fl(b))) do (p, q)
    (isnan(p) && isnan(q)) || p == q || abs(p - q) <= 1e-10 + rt * abs(q)
end
@testset "trimfill rma.uni vs R" begin
    for (id, c) in sort(collect(O["cases"]); by=first)
        D = O["D"][c["d"]]
        fk = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in c["fit"])
        tk = Dict{Symbol,Any}(Symbol(k) => (v isa AbstractVector ? Tuple(Float64.(v)) : v) for (k, v) in c["tf"])
        haskey(tk, :ilim) && (tk[:ilim] = collect(tk[:ilim]))
        haskey(tk, :maxiter) && (tk[:maxiter] = Int(tk[:maxiter]))
        r = quiet(() -> MP.rma_uni(fl(D["yi"]), fl(D["vi"]); fk...))
        if haskey(c, "error")
            @test_throws ErrorException quiet(() -> MP.trimfill(r; tk...))
            continue
        end
        t = quiet(() -> MP.trimfill(r; tk...))
        rt = tolof(c)
        @testset "$id" begin
            @test t["k0"] == c["k0"]
            @test t["side"] == c["side"] && t["k0.est"] == c["k0.est"]
            @test t["k.all"] == c["k.all"]
            @test near(t["se.k0"], c["se.k0"], 1e-9)
            @test near(t["p.k0"], c["p.k0"], 1e-9)
            for k in ("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "tau2", "se.tau2", "I2", "H2", "QE", "QEp", "yi", "vi", "weights")
                haskey(c, k) || continue
                v = getproperty(t, Symbol(replace(k, "." => "_")))
                @test near(v isa AbstractMatrix ? vec(v) : v, c[k], rt)
            end
            @test near(vec(t["b"]), c["b"], rt)
            @test t["fill"] == Bool.(c["fill"])
            @test t["ids"] == Int.(c["ids"])
            @test string.(t["slab"]) == string.(c["slab"])
            @test t["slab.null"] === c["slab.null"]
            @test t.k == c["k"] && t.k_f == c["k.f"]
            @test t.method == c["method"] && t.test == c["test"] && near(t.level, c["level"], 1e-12)
            @test t.weighted === c["weighted"]
        end
    end
end

# Element names. R's rma.uni.trimfill has 83 names. The port carries every one of them (as a key or as a property, dots written as
# underscores) except the eight R-internal ones: digests of R objects (chksumyi, chksumvi, chksumX), outdat.f (a list of NA for
# measure "GEN"), data (an R environment), version (the metafor version), call (R's call object) and time (the run time of the fit).
# The plain rma_uni fit does not carry them either, so TrimfillRma follows it. These eight are what the old comparison counted as
# "missing" in 37 of 50 cases; it also counted fit, user_control and coefnames (Julia-side fields) as "extra".
@testset "trimfill: element names" begin
    R_INTERNAL = ["chksumyi", "chksumvi", "chksumX", "outdat.f", "data", "version", "call", "time"]
    for id in ("bcg/DL", "asym/REML", "ties/DL/R0/left", "asym/DL/L0/left")
        c = O["cases"][id]
        D = O["D"][c["d"]]
        fk = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in c["fit"])
        t = quiet(() -> MP.trimfill(quiet(() -> MP.rma_uni(fl(D["yi"]), fl(D["vi"]); fk...)); (Symbol(k) => v for (k, v) in c["tf"])...))
        have = Set(String(s) for s in propertynames(t))
        missing_names = [n for n in c["nms_has_R"] if !(n in R_INTERNAL) && !(replace(n, "." => "_") in have)]
        @test isempty(missing_names)
        @test all(n -> !(replace(n, "." => "_") in have), R_INTERNAL)   # the contract: R-internal elements are not carried
    end
end
