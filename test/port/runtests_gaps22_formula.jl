# SPDX-License-Identifier: GPL-2.0-only
# Formulas and newmods of rma() against live R (metafor 5.3-4, R 4.6.0, macOS arm64; simulated data only).
# Each oracle_gaps22/<item>_cases.tsv lists cases (id, data variant, formula, newmods for predict(), na.action for predict()); <item>_R.tsv holds what
# R returned for them (generator: oracle_gaps22/make_gaps22.R; numbers as hexadecimal doubles).
# Rule: where R stops the port stops with R's message; where R returns a fit the port returns the same number of studies,
# the same coefficient names, the same warning and estimates equal to 1e-10 (relative); the same for predict().
# Run: julia --project=. test/port/runtests_gaps22_formula.jl   (from the repository root)
using Test, Logging, Printf
using Metafor

const DIR = joinpath(@__DIR__, "oracle_gaps22")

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

@testset "gaps22 formulas and newmods against R" begin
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
                var == "std" || error("data variant '$var' is not available in this test")
                R = oracle[id]
                rstatus, rk, rnames, rbeta, rse, rll, rpred, rmsg = R[2], R[3], R[5], R[6], R[7], R[8], R[9], R[10]
                @testset "$id  $fm" begin
                    logger = Test.TestLogger(; min_level=Logging.Warn)
                    fit = nothing; err = nothing
                    try
                        fit = with_logger(logger) do
                            Metafor.rma(D.yi, D.vi; mods=fm, data=D, method="REML")
                        end
                    catch e
                        err = e
                    end
                    ws = [string(l.message) for l in logger.logs]
                    if rstatus == "err"
                        @test err !== nothing
                        err === nothing || @test occursin(strip(replace(rmsg, r" W:.*$" => "")), replace(sprint(showerror, err), r"[\t\n]" => " "))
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

# a term without a variable in the other fitters (oracle_gaps22/make_gaps22_other.R)
@testset "gaps22: I(1) in rma_mv, scale and rma_glmm" begin
    msg(f) = try; with_logger(f, NullLogger()); "no error"; catch e; replace(sprint(showerror, e), r"^\w+Error: " => ""); end
    d = merge(D, (id=collect(1:24),))
    @test msg(() -> Metafor.rma_mv(d.yi, d.vi; mods="~I(1)", random="~ 1 | id", data=d)) ==
          "Number of rows in the model matrix (1) does not match the length of the outcome vector (24)."
    @test msg(() -> Metafor.rma_mv(d.yi, d.vi; mods="~z+I(1)", random="~ 1 | id", data=d)) == "variable lengths differ (found for 'I(1)')"
    @test msg(() -> Metafor.rma(d.yi, d.vi; scale="~I(1)", data=d)) ==
          "Number of rows in the model matrix specified via the 'scale' argument (1) does not match the length of the outcome vector (24)."
    @test msg(() -> Metafor.rma(d.yi, d.vi; scale="~z+I(1)", data=d)) == "variable lengths differ (found for 'I(1)')"
    t = (ai=[4, 6, 3, 9, 5, 7], bi=[96, 94, 97, 91, 95, 93], ci=[8, 9, 7, 12, 10, 11], di=[92, 91, 93, 88, 90, 89])
    @test msg(() -> Metafor.rma_glmm(; measure="OR", t..., mods="~I(1)", model="UM.FS", method="EE", data=t)) ==
          "Number of rows in the model matrix (1) does not match the length of the the outcome vector (6)."
end
