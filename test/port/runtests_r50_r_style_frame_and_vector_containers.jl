# SPDX-License-Identifier: GPL-2.0-only
# R 5.0-1 cross-check: RFrame, RList, RArray, RFactor, NamedVec, head, ncol, nrow, rownames, colattrs,
# attr, setattr!, rclass, rwidth against test/port/oracle_r50/r_style_frame_and_vector_containers.json
# (made by make_r_style_frame_and_vector_containers.R; R 4.6.0, metafor 5.0.1, seed 20260101).
# Run: julia --project=test/port test/port/runtests_r50_r_style_frame_and_vector_containers.jl   (from the repository root)
# Tolerance: rtol 1e-8 for numbers, exact for strings/integers. Failures are recorded, never loosened.
# Each case is evaluated with `ev`, which turns a Julia exception (missing method / feature) into a failing
# comparison instead of aborting the file. `Any` is used for the Julia-side value so a thrown error shows up.

using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
using .Metafor.EscalcMethods: EscalcFrame, EFactor
const MP = Metafor
const RS = Metafor.Reshape

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "r_style_frame_and_vector_containers" * get(ENV, "METAFOR_ORACLE_SUFFIX", "") * ".json"))
const IN = O["inputs"]
const OUT = O["outputs"]
const RTOL = 1e-8

struct Err; e; end
ev(f) = try f() catch e; Err(sprint(showerror, e)) end
txt(x) = sprint(show, MIME("text/plain"), x)
# capture.output() splits the printed text at newlines and drops only the final one, so trailing blank lines
# (list and array prints end in one) are kept; chomp() removes exactly that final newline.
lines(s) = split(chomp(s), '\n')
num(v) = Float64[x === nothing ? NaN : Float64(x) for x in v]
strs(v) = String[string(x) for x in v]
function numeq(a, b)
    (a isa AbstractVector && b isa AbstractVector && length(a) == length(b)) || return false
    all(i -> (isnan(a[i]) && isnan(b[i])) || isapprox(a[i], b[i]; rtol=RTOL, atol=0), eachindex(a))
end

# ---- inputs rebuilt from the oracle --------------------------------------------------------------------
const yi = num(IN["df"]["yi"]); const vi = num(IN["df"]["vi"])
const lev = strs(IN["df"]["grp_levels"])
const gcodes = Union{Missing,Int}[findfirst(==(g), lev) for g in IN["df"]["grp"]]
const rn = strs(IN["df"]["rownames"])
const cattrs = [Dict{String,Any}(), Dict{String,Any}("label" => "effect"), Dict{String,Any}(), Dict{String,Any}()]
mkdf() = EscalcFrame(strs(IN["df"]["names"]), Any[strs(IN["df"]["study"]), copy(yi), copy(vi), EFactor(copy(gcodes), copy(lev))];
                     rn=rn, colattrs=cattrs, attrs=Dict{String,Any}("measure" => "SMD"))
df = mkdf()
rf = RS.RFrame(strs(IN["df"]["names"]), Any[strs(IN["df"]["study"]), Union{Missing,Float64}[yi...], Union{Missing,Float64}[vi...],
                RS.RFactor(lev, copy(gcodes))], rn)

adim = Tuple(Int.(IN["array"]["dim"]))
avals = num(IN["array"]["values_colmajor"])
adn = Tuple(strs.(IN["array"]["dimnames"]))
ra = RS.RArray(reshape(avals, adim); dimnames=adn)
fvals = IN["factor"]["values"]
flev = strs(IN["factor"]["levels"])
rfac = RS.RFactor(flev, Union{Missing,Int}[v == "NA" ? missing : findfirst(==(v), flev) for v in fvals])
nv = MP.NamedVec(strs(IN["named_vec"]["names"]), num(IN["named_vec"]["values"]))
rl = RS.RList(Any[[1, 2, 3], "x", RS.RList(Any[2.5, Union{Missing,Bool}[true, missing]], Union{Missing,String}["d", "e"])],
              Union{Missing,String}["a", "b", "c"])

@testset "R 5.0-1: r_style_frame_and_vector_containers" begin

@testset "RFrame" begin
    o = OUT["RFrame"]
    @test ev(() -> RS.nrow(rf)) == o["nrow"]
    @test ev(() -> RS.ncol(rf)) == o["ncol"]
    @test ev(() -> rf.names) == strs(o["names"])
    @test ev(() -> rf.rownames) == strs(o["rownames"])
    @test ev(() -> collect(size(rf))) == Int.(o["dim"])
    @test ev(() -> nrow(df)) == o["nrow"]                                 # EscalcFrame form
    @test ev(() -> rclass(df)) == [o["class"]]
    @test ev(() -> rf.columns[4].levels) == strs(o["factor_levels"])
    @test ev(() -> typeof.(rf.columns) .<: Any) == fill(true, 4)           # sanity: 4 columns
    @test ev(() -> lines(txt(df))) == o["print"]                          # exact print comparison
    @test ev(() -> rownames(df)) == strs(o["str_row_names"])
end

@testset "RList" begin
    o = OUT["RList"]
    @test ev(() -> length(rl)) == o["length"]
    @test ev(() -> String.(rl.names)) == strs(o["names"])
    @test ev(() -> String.(rl[3].names)) == strs(o["nested_names"])
    @test ev(() -> rclass(rl)) == [o["class"]]
    @test ev(() -> lines(txt(rl))) == o["print"]
end

@testset "RArray" begin
    o = OUT["RArray"]
    @test ev(() -> collect(size(ra))) == Int.(o["dim"])
    @test ev(() -> [String.(d) for d in ra.dimnames]) == [strs(d) for d in o["dimnames"]]
    @test ev(() -> length(ra)) == o["length"]
    @test numeq(ev(() -> vec(collect(ra))), num(o["values_colmajor"]))
    @test ev(() -> rclass(ra)) == [o["class"]]
    @test ev(() -> lines(txt(ra))) == o["print"]
    @test ev(() -> lines(txt(RS.RArray(ra.data[:, :, 1]; dimnames=(adn[1], adn[2]))))) == o["slice_k1"]
    # character matrices: left-justified incl. headers (literal R 5.0-1 print(matrix(c("a","bb","ccc","d"),2)) output)
    cm = ["a" "ccc"; "bb" "d"]
    @test lines(txt(RS.RArray(cm))) == ["     [,1] [,2] ", "[1,] \"a\"  \"ccc\"", "[2,] \"bb\" \"d\"  "]
    @test lines(txt(RS.RArray(cm; dimnames=(["r1", "r2"], ["A", "BBB"])))) == ["   A    BBB  ", "r1 \"a\"  \"ccc\"", "r2 \"bb\" \"d\"  "]
end

@testset "RFactor" begin
    o = OUT["RFactor"]
    @test ev(() -> rfac.levels) == strs(o["levels"])
    @test ev(() -> [ismissing(c) ? "NA" : string(c) for c in rfac.codes]) == strs(o["codes"])
    @test ev(() -> rclass(rfac)) == [o["class"]]
    @test ev(() -> length(rfac)) == o["n"]
    @test ev(() -> length(rfac.levels)) == o["nlevels"]
    @test ev(() -> lines(txt(rfac))) == o["print"]
end

@testset "NamedVec" begin
    o = OUT["NamedVec"]
    @test numeq(ev(() -> nv.values), num(o["values"]))
    @test ev(() -> nv.names) == strs(o["names"])
    @test ev(() -> lines(txt(nv))) == o["print"]
    @test ev(() -> rclass(nv)) == [o["class"]]
    @test ev(() -> length(nv.values)) == o["length"]
end

@testset "head" begin
    o = OUT["head"]
    @test ev(() -> lines(txt(head(df)))) == o["default"]
    @test ev(() -> lines(txt(head(df, 3)))) == o["n3"]
    @test ev(() -> lines(txt(head(df, 0)))) == o["n0"]
    @test ev(() -> nrow(head(df, 3))) == o["nrow_n3"]
    @test ev(() -> nrow(head(df, -2))) == o["neg2_nrow"]
    @test ev(() -> nrow(head(df, 100))) == 8                              # n > nrow keeps all rows (n_gt)
    @test numeq(ev(() -> num(head(nv, 2).values)), num(o["vec"]))         # head() of a named vector
    @test ev(() -> lines(txt(head(nv, 2)))) == o["vec_print"]
end

@testset "ncol / nrow / rownames" begin
    o = OUT["ncol"]; p = OUT["nrow"]; r = OUT["rownames"]
    empty = EscalcFrame(String[], Any[])
    @test ev(() -> ncol(df)) == o["df"]
    @test ev(() -> ncol(empty)) == o["df_empty"]
    @test ev(() -> size(ra, 2)) == o["arr_dim2"]
    @test ev(() -> nrow(df)) == p["df"]
    @test ev(() -> nrow(empty)) == p["df_empty"]
    @test ev(() -> size(ra, 1)) == p["arr_dim1"]
    @test ev(() -> rownames(df)) == strs(r["df"])
    @test ev(() -> rownames(EscalcFrame(["a"], Any[[1.0, 2.0, 3.0]]))) == strs(r["default"])
    @test ev(() -> String.(ra.dimnames[1])) == strs(r["arr"])
    @test ev(() -> nv.names) == strs(r["vec"])
    @test ev(() -> rownames(nv)) === nothing                              # R: rownames() of a named vector is NULL
end

@testset "colattrs / attr / setattr!" begin
    c = OUT["colattrs"]
    for nm in ("study", "yi", "vi", "grp")
        exp = c[nm]
        got = ev(() -> colattrs(df, nm))
        want = exp === nothing ? Dict{String,Any}() : Dict{String,Any}(k => (v isa AbstractVector ? strs(v) : v) for (k, v) in exp)
        @test got == want
    end
    a = OUT["attr"]
    @test ev(() -> attr(df, "measure")) == a["measure"]
    @test ev(() -> attr(df, "missing")) === a["missing"]
    @test ev(() -> attr(df, "names")) == strs(a["names"])
    @test ev(() -> attr(df, "class")) == a["class"]
    @test ev(() -> attr(df, "row.names")) == strs(a["row_names"])
    @test ev(() -> attr(ra, "dim")) == Int.(a["dim_arr"])
    @test ev(() -> attr(rfac, "levels")) == strs(a["levels"])
    s = OUT["setattr!"]
    d2 = mkdf()
    before = ev(() -> attr(d2, "tag"))
    @test before === s["before"]
    ev(() -> setattr!(d2, "tag", "t1"))
    @test ev(() -> attr(d2, "tag")) == s["after"]
    @test ev(() -> names(d2)) == strs(s["names_after"])
    @test ev(() -> lines(txt(d2)) == lines(txt(df))) == s["print_unchanged"]
    @test ev(() -> sort(collect(keys(getfield(d2, :_attrs))))) == sort(setdiff(strs(s["all_attr_names"]), ["names", "row.names", "class"]))
end

@testset "rclass" begin
    o = OUT["rclass"]
    @test ev(() -> rclass(df)) == [o["df"]]
    @test ev(() -> rclass(rl)) == [o["list"]]
    @test ev(() -> rclass(ra)) == [o["arr"]]
    @test ev(() -> rclass(ra.data[:, :, 1])) == strs(o["mat"])
    @test ev(() -> rclass(rfac)) == [o["factor"]]
    @test ev(() -> rclass(nv.values)) == [o["numeric"]]
    @test ev(() -> rclass([1, 2, 3])) == [o["int"]]
    @test ev(() -> rclass(["a", "b"])) == [o["chr"]]
    @test ev(() -> rclass([true, false])) == [o["lgl"]]
end

@testset "rwidth" begin
    o = OUT["rwidth"]; ws = strs(IN["width_strings"])
    @test ev(() -> rwidth()) == o["width_option"]
    @test ev(() -> length.(ws)) == [x == "NA" ? 2 : x for x in o["nchar_chars"]]    # nchar(NA_character_) is 2 only for type="width"
    @test ev(() -> textwidth.(ws)) == Int.(o["nchar_width"])
    @test ev(() -> sizeof.(ws)) == [x == "NA" ? 2 : x for x in o["nchar_bytes"]]
    @test ev(() -> lpad.(ws[1:2], 5)) == strs(o["formatC_pad"])
    @test ev(() -> rpad.(ws[1:2], 5)) == strs(o["format_pad"])
end

end
