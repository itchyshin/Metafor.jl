# SPDX-License-Identifier: GPL-2.0-only
# Slice S1 (effect sizes): compare Metafor against the golden oracle generated from R metafor 5.3-4.
# Run: julia --project=. test/port/runtests_s1.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/oracle-s1.json")
oracle = JSON.parsefile(ORACLE)

na(v) = v === nothing ? missing : float(v)
function samevec(got, want; rtol=1e-10, atol=1e-12)
    length(got) == length(want) || return false
    all(eachindex(got)) do i
        (ismissing(got[i]) || ismissing(want[i])) ? (ismissing(got[i]) && ismissing(want[i])) :
            isapprox(got[i], want[i]; rtol=rtol, atol=atol)
    end
end

# Documented exceptions (see src/port/PROVENANCE.md). RTET maximises a likelihood with R's optim()
# (Nelder-Mead, reltol 1e-8) and takes a finite-difference Hessian with step 1e-3 of a function that
# is evaluated near double-precision round-off; matching R's pmvnorm bit for bit is impossible, so
# vi agrees only to ~1e-9 relative. Row 4 (a zero cell) has a flat likelihood: R's Hessian is
# singular (vi = NA) while round-off in this port leaves it positive definite.
const TOL = Dict("bin-RTET" => 1e-8)
const KNOWN_BROKEN = Dict("bin-RTET" => (:vi, [4]))

kw(c) = begin
    d = Dict{Symbol,Any}(Symbol(k) => [na(x) for x in v] for (k, v) in c["data"])
    opts = c["opts"] isa AbstractDict ? c["opts"] : Dict()   # R serialises an empty list as []
    for (k, v) in opts
        d[Symbol(k)] = v isa AbstractString ? String(v) : v
    end
    d
end

@testset "escalc vs R oracle" begin
    for c in oracle["cases"]
        @testset "$(c["id"])" begin
            args = kw(c)
            if haskey(c, "error")
                err = try
                    with_logger(NullLogger()) do
                        escalc(c["measure"]; args...)
                    end
                    nothing
                catch e
                    e
                end
                @test err isa ArgumentError
                err isa ArgumentError && @test err.msg == c["error"]
            else
                res = with_logger(NullLogger()) do
                    escalc(c["measure"]; args...)
                end
                tol = get(TOL, c["id"], 1e-10)
                want_y, want_v = [na(x) for x in c["yi"]], [na(x) for x in c["vi"]]
                got_v, mask = copy(res.vi), trues(length(want_v))
                if haskey(KNOWN_BROKEN, c["id"])
                    rows = KNOWN_BROKEN[c["id"]][2]
                    @test got_v[rows[1]] === want_v[rows[1]]   # now matches R since the exact pmvnorm port (clean-up)
                    mask[rows] .= false
                end
                @test samevec(res.yi, want_y; rtol=tol)
                @test samevec(got_v[mask], want_v[mask]; rtol=tol)
                @test [ismissing(x) for x in res.yi] == [x === nothing for x in c["yi"]]
                @test [ismissing(x) for x in res.vi][mask] == [x === nothing for x in c["vi"]][mask]
            end
        end
    end
end

@testset "transforms vs R oracle" begin
    t = oracle["transforms"]; inp = oracle["inputs"]
    tin, pin, rin = Float64.(inp["tin"]), Float64.(inp["pin"]), Float64.(inp["rin"])
    chk(f, x, key) = @test isapprox(f.(x), Float64.(t[key]); rtol=1e-10, atol=1e-12)
    chk(transf_logit, pin, "transf.logit")
    chk(transf_ilogit, tin, "transf.ilogit")
    chk(transf_rtoz, rin, "transf.rtoz")
    chk(transf_ztor, tin, "transf.ztor")
    chk(transf_arcsin, pin, "transf.arcsin")
    # oracle records no inputs for iarcsin; the outputs correspond to c(0.1, 0.5, 1.2) (sin(x)^2)
    @test isapprox(transf_iarcsin.([0.1, 0.5, 1.2]), Float64.(t["transf.iarcsin"]); rtol=1e-10, atol=1e-12)
    @test transf_iarcsin(-1.0) == 0.0 && transf_iarcsin(2.0) == 1.0   # R's clamping
end
