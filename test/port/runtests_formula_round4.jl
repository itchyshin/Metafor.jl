# SPDX-License-Identifier: GPL-2.0-only
# Formula engine, round 4: numbers as operands of * and /, 2L and hexadecimal powers, the intercept marker of a minus, variables of
# deleted terms, a model with no term but an intercept, and a scale model without columns. Values from live R (metafor 5.3-4, R 4.6.0,
# macOS arm64; simulated data) as hexadecimal doubles; generator: oracle_formula_round4/make_round4.R. Where R stops the port stops
# (with R's message where the port has one); where R fits the port gives the same coefficient names and numbers (1e-8, relative).
using Test, Logging
using Metafor
const MP = isdefined(Metafor, :MetaforPort) ? Metafor.MetaforPort : Metafor
const R4DIR = joinpath(@__DIR__, "oracle_formula_round4")

function r4_data()
    L = readlines(joinpath(R4DIR, "data.csv")); hdr = split(L[1], ","); rows = [split(l, ",") for l in L[2:end]]
    d = Dict{Symbol,Any}()
    for (j, h) in enumerate(hdr)
        v = [r[j] for r in rows]
        d[Symbol(h)] = if h == "id" || h in ("ai", "bi", "ci", "di"); parse.(Int, v)
        elseif h in ("yi", "vi", "x", "z", "w", "tanh", "relevel"); Union{Missing,Float64}[x == "" ? missing : parse(Float64, x) for x in v]
        elseif h == "b"; Union{Missing,Bool}[x == "" ? missing : x == "TRUE" for x in v]
        elseif h == "ch"; Union{Missing,String}[x == "" ? missing : String(x) for x in v]
        else
            lv = h == "g" ? ["a", "b", "c", "u"] : h == "droplevels" ? ["m", "n", "o", "pp"] : sort(unique(filter(!isempty, v)))
            MP.EsFactor(lv, Union{Missing,String}[x == "" ? missing : String(x) for x in v], false)
        end
    end
    (; d...)
end
r4_hex(s) = isempty(s) ? Float64[] : [parse(Float64, z) for z in split(s, ";")]

@testset "formula engine round 4 against R" begin
    D = r4_data()
    cs = [split(l, "\t") for l in readlines(joinpath(R4DIR, "cases.txt")) if !isempty(l)]
    R = [split(l, "\t"; keepempty=true) for l in readlines(joinpath(R4DIR, "round4_R.tsv")) if !isempty(l)]
    for (j, (ctx, f)) in enumerate(cs)
        r = R[j]
        @testset "$ctx ~ $f" begin
            fo = "~ " * f
            fit = nothing; err = nothing
            try
                fit = with_logger(NullLogger()) do
                    ctx == "uni" ? MP.rma_uni(D.yi, D.vi; mods=fo, data=D, method="REML") :
                                   MP.rma_uni(D.yi, D.vi; mods="~ x", scale=fo, data=D, method="REML")
                end
            catch e
                err = e
            end
            if r[2] == "ok"
                @test err === nothing
                if err === nothing
                    nm = ctx == "uni" ? fit.coefnames : fit.alphanames
                    b = ctx == "uni" ? fit.beta : fit.alpha; s = ctx == "uni" ? fit.se : fit.se_alpha
                    @test join(nm, "|") == r[3]
                    @test isapprox(b, r4_hex(r[4]); rtol=1e-8, atol=1e-10)
                    @test isapprox(s, r4_hex(r[5]); rtol=1e-8, atol=1e-10)
                end
            else
                @test err !== nothing
                err !== nothing && @test !(err isa Union{BoundsError,MethodError,KeyError,UndefVarError,DimensionMismatch})
                err !== nothing && r[3] in ("invalid power in formula", "0 x 0 matrix", "'ref' must be an existing level") &&
                    @test occursin(r[3], sprint(showerror, err))
            end
        end
    end
end
