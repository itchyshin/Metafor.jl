# SPDX-License-Identifier: GPL-2.0-only
# Formula functions (offset, relevel, droplevels, %in%, comparisons, as.numeric, as.integer, pi) of rma() against live R (metafor 5.3-4, R 4.6.0, macOS arm64; simulated data only).
# Each oracle_fn22/<item>_cases.tsv lists cases (id, data variant, formula, newmods for predict(), na.action for predict()); <item>_R.tsv holds what
# R returned for them (generator: oracle_fn22/make_fn22.R; numbers as hexadecimal doubles).
# Rule: where R stops the port stops (the wording of the message is not compared); where R returns a fit the port returns the same number of studies,
# the same coefficient names, the same warning and estimates equal to 1e-10 (relative); the same for predict().
# Run: julia --project=. test/port/runtests_fn22_formula.jl   (from the repository root)
using Test, Logging, Printf
using Metafor

const DIR = joinpath(@__DIR__, "oracle_fn22")

function read_data()
    lines = readlines(joinpath(DIR, "data.csv"))
    hdr = split(lines[1], ",")
    cols = Dict{String,Vector{String}}(h => String[] for h in hdr)
    for l in lines[2:end], (h, v) in zip(hdr, split(l, ","))
        push!(cols[h], String(v))
    end
    numc = ["yi", "vi", "x", "z", "w", "c", "t", "log", "mean", "df", "sum"]
    d = Dict{Symbol,Any}()
    for h in hdr
        v = cols[h]
        d[Symbol(h)] = h in numc ? Union{Missing,Float64}[x == "NA" ? missing : parse(Float64, x) for x in v] :
                       h == "lg" ? Union{Missing,Bool}[x == "NA" ? missing : x == "TRUE" for x in v] :
                       Union{Missing,String}[x == "NA" ? missing : String(x) for x in v]
    end
    return (; d...)
end

conv(s) = s == "NA" ? NaN : parse(Float64, s)
nums(s) = isempty(s) ? Float64[] : Float64[s == "NA" ? NaN : parse(Float64, s) for s in split(s, ",")]
function close_to(a, b; tol=1e-10)
    length(a) == length(b) || return false
    all(zip(a, b)) do (x, y)
        (isnan(x) && isnan(y)) || (x == y) || abs(x - y) <= tol * max(1.0, abs(y))
    end
end

function newmods_of(sp)
    p = split(sp, "|"; keepempty=true); while length(p) < 3; push!(p, ""); end
    nms = isempty(p[1]) ? nothing : String.(split(p[1], r",(?! )"))
    if p[2] == "vec"
        v = [conv(s) for s in split(p[3], ",")]
        return nms === nothing ? v : NamedTuple{Tuple(Symbol.(nms))}(Tuple(v))
    end
    m = reduce(vcat, [permutedims([conv(s) for s in split(r, ",")]) for r in split(p[3], ";")])
    nms === nothing && return m
    return NamedTuple{Tuple(Symbol.(nms))}(Tuple(m[:, j] for j in 1:size(m, 2)))
end

const D = read_data()
const MP = isdefined(Metafor, :MetaforPort) ? Metafor.MetaforPort : Metafor
fac(v, lv; ord=false) = MP.EsFactor(lv, Union{Missing,String}[ismissing(x) ? missing : String(x) for x in v], ord)
function variant(var)
    n = length(D.yi)
    var == "std" && return D
    var == "reldata" && return merge(D, (cat=fac(D.cat, ["c", "a", "b", "d"]),))
    var == "unused" && return merge(D, (cat=fac(D.cat, ["a", "b", "c", "d", "e"]),))
    var == "ordfac" && return merge(D, (cat=fac(D.cat, ["a", "b", "c", "d"]; ord=true),))
    var == "pi" && return merge(D, (pi=Union{Missing,Float64}[0.5 + 2.5 * (i - 1) / (n - 1) for i in 1:n],))
    var == "strnum" && return merge(D, (n=Union{Missing,String}[string(i % 4 + 1) for i in 0:n-1],))
    var == "allna" && return merge(D, (allna=Union{Missing,Float64}[missing for _ in 1:n],))
    var == "intcol" && return merge(D, (n=Int[i % 4 + 1 for i in 0:n-1],))
    error("data variant '$var' is not available in this test")
end

@testset "fn22 formulas and newmods against R" begin
    for cf in sort(filter(f -> endswith(f, "_cases.tsv"), readdir(DIR)))
        item = replace(cf, "_cases.tsv" => "")
        cases = [split(l, "\t"; keepempty=true) for l in readlines(joinpath(DIR, cf)) if !isempty(l)]
        oracle = Dict{String,Vector{String}}()
        for l in readlines(joinpath(DIR, item * "_R.tsv"))
            isempty(l) && continue
            f = split(l, "\t"; keepempty=true); while length(f) < 10; push!(f, ""); end
            oracle[f[1]] = f
        end
        @testset "$item" begin
            for c in cases
                while length(c) < 5; push!(c, ""); end
                id, var, fm, sp, na = c
                Dv = variant(var)
                R = oracle[id]
                rstatus, rk, rnames, rbeta, rse, rll, rpred, rmsg = R[2], R[3], R[5], R[6], R[7], R[8], R[9], R[10]
                @testset "$id  $fm" begin
                    logger = Test.TestLogger(; min_level=Logging.Warn)
                    fit = nothing; err = nothing
                    try
                        fit = with_logger(logger) do
                            Metafor.rma(D.yi, D.vi; mods=fm, data=Dv, method="REML")
                        end
                    catch e
                        err = e
                    end
                    ws = [string(l.message) for l in logger.logs]
                    if rstatus == "err"
                        @test err !== nothing
                    else
                        @test err === nothing
                        if err === nothing
                            @test string(fit.k) == rk
                            @test join(fit.coefnames, "|") == rnames
                            @test close_to(Float64.(vec(fit.beta)), nums(rbeta))
                            @test close_to(Float64.(vec(fit.se)), nums(rse))
                            @test close_to([Float64(Metafor.logLik(fit))], nums(rll))
                            rw = startswith(strip(rmsg), "W:") ? strip(rmsg)[3:end] : ""
                            @test (isempty(ws) ? "" : ws[1]) == rw
                            if !isempty(sp)
                                if startswith(rpred, "ERR:")
                                    @test_throws Exception Metafor.predict(fit; newmods=newmods_of(sp), na_action=isempty(na) ? "na.omit" : na)
                                else
                                    q = Metafor.predict(fit; newmods=newmods_of(sp), na_action=isempty(na) ? "na.omit" : na)
                                    pv = vec(permutedims(hcat(q.pred, q.se, q.ci_lb, q.ci_ub, q.pi_lb, q.pi_ub)))
                                    @test close_to(Float64.(pv), nums(rpred))
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end

