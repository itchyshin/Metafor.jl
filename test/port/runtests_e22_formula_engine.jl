# SPDX-License-Identifier: GPL-2.0-only
# Formula engine against R's model.matrix() (na.action = "na.pass", as rma.uni() calls it): column names, values and
# the rows with a missing value, for the generated formulas and data sets of oracle_e22/formula_engine.json
# (generator oracle_e22/make_formula_engine.R; simulated data only; R version and collation in the "meta" entry).
# Rule: where R returns a matrix the port returns the same matrix (bit for bit; 4 ulp for log/exp/log10 and a power other than a whole positive one, 1e-10 for
# orthogonal poly() and the polynomial contrasts of an ordered factor) or stops with NotImplementedInPort; where R stops
# the port stops. A silent difference fails. The data set "na" is run twice: a missing number as NaN and as `missing`.
# Run: julia --project=test/port test/port/runtests_e22_formula_engine.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_e22", "formula_engine.json"))
unhex(s) = s == "NA" || s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# the R column -> the Julia column; `miss` chooses how a missing number is written (NaN or `missing`)
function jcol(c, miss::Bool)
    v = c["values"]; ty = c["type"]
    if ty == "int"
        # an integer column has no NaN: a missing whole number is `missing` in both encodings
        return any(isnothing, v) ? Union{Missing,Int}[x === nothing ? missing : Int(x) for x in v] : Int[Int(x) for x in v]
    elseif ty == "num"
        v = Any[s == "NA" ? nothing : unhex(s) for s in v]
        anyna = any(isnothing, v)
        allint = all(x -> x === nothing || isinteger(x), v)
        if miss
            return anyna ? Union{Missing,Float64}[x === nothing ? missing : Float64(x) for x in v] :
                   allint ? Int[Int(x) for x in v] : Float64[Float64(x) for x in v]
        end
        return Float64[x === nothing ? NaN : Float64(x) for x in v]
    elseif ty == "lgl"
        return any(isnothing, v) ? Union{Missing,Bool}[x === nothing ? missing : Bool(x) for x in v] : Bool[Bool(x) for x in v]
    elseif ty == "chr"
        return any(isnothing, v) ? Union{Missing,String}[x === nothing ? missing : String(x) for x in v] : String[String(x) for x in v]
    else
        return MP._LevelCol(Union{Missing,String}[x === nothing ? missing : String(x) for x in v], String.(c["levels"]), ty == "ord")
    end
end
jdata(dn, miss) = (; (Symbol(c["name"]) => jcol(c, miss) for c in O["data"][dn])...)
const DATA = Dict((dn, miss) => jdata(dn, miss) for dn in keys(O["data"]) for miss in (false, true))

ulps(a, b) = a == b ? 0.0 : abs(a - b) / eps(max(abs(a), abs(b)))
function compare(c, M, nms)
    rn = [n == "(Intercept)" ? "intrcpt" : n for n in String.(c["names"])]
    size(M) == (c["nrow"], c["ncol"]) || return "size $(size(M)) vs R ($(c["nrow"]), $(c["ncol"])); names $(nms) vs R $(rn)"
    nms == rn || return "names $(nms) vs R $(rn)"
    R = reshape(Float64[unhex(s) for s in c["x"]], c["nrow"], c["ncol"])
    f = c["formula"]
    # orthogonal polynomials (poly(), the contrasts of an ordered factor) come from a QR decomposition: 1e-10
    tol = (occursin("poly(", f) && !occursin("raw = TRUE", f)) || any(n -> occursin(r"\.[LQC](:|$)|\^\d+(:|$)", n), rn) ? Inf :
          occursin(r"log|exp|\^-?\d*\.\d|\d\^[a-z]|\^-|\^\(", f) ? 4.0 : 0.0
    for i in axes(R, 1)
        rna = any(isnan, R[i, :]); jna = any(isnan, M[i, :])
        rna == jna || return "row $i: missing in $(rna ? "R" : "Julia") only"
        rna && continue
        for j in axes(R, 2)
            if tol == Inf
                isapprox(M[i, j], R[i, j]; rtol=1e-10, atol=1e-12) || return "value [$i,$j] $(M[i, j]) vs R $(R[i, j])"
            else
                ulps(M[i, j], R[i, j]) <= tol || return "value [$i,$j] $(M[i, j]) vs R $(R[i, j])"
            end
        end
    end
    return ""
end

counts = Dict{String,Int}(); bad = String[]; notported = String[]; status = String[]
bump(k) = (counts[k] = get(counts, k, 0) + 1; push!(status, k))
for c in O["cases"], miss in (false, true)
    id = "$(c["data"])/$(miss ? "missing" : "NaN")  $(c["formula"])"
    res = try
        with_logger(NullLogger()) do
            MP._formula_matrix(String(c["formula"]), DATA[(c["data"], miss)])
        end
    catch e
        e
    end
    if res isa Exception
        if !c["ok"]
            bump("both stop")
        elseif res isa MP.NotImplementedInPort
            bump("R matrix, port NotImplementedInPort"); push!(notported, id * "  -> " * first(sprint(showerror, res), 110))
        else
            bump("BAD: R matrix, port error"); push!(bad, id * "  -> " * first(sprint(showerror, res), 160))
        end
    elseif !c["ok"]
        bump("BAD: R stops, port returns"); push!(bad, id * "  -> R: " * c["error"] * "; port names " * string(res[2]))
    else
        msg = compare(c, res[1], res[2])
        isempty(msg) ? bump("same matrix") : (bump("BAD: different matrix"); push!(bad, id * "  -> " * msg))
    end
end
for k in sort(collect(keys(counts))); println(rpad(k, 40), counts[k]); end
println("formulas: ", O["meta"]["n_formulas"], "; cases (two encodings of a missing number each): ", 2 * length(O["cases"]))
# E22_DUMP=<file>: one line per case with its outcome (to compare two versions of the engine)
haskey(ENV, "E22_DUMP") && open(ENV["E22_DUMP"], "w") do io
    i = 0
    for c in O["cases"], miss in (false, true)
        println(io, status[i += 1], "\t", c["data"], "/", miss ? "missing" : "NaN", "\t", c["formula"])
    end
end
get(ENV, "E22_SHOW_NOTPORTED", "") == "1" && foreach(println, notported)
foreach(s -> println("BAD  ", s), first(bad, parse(Int, get(ENV, "E22_SHOW_BAD", "60"))))
@testset "formula engine against model.matrix()" begin
    @test isempty(bad)
    @test get(counts, "same matrix", 0) >= 2800
end
