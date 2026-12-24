# SPDX-License-Identifier: GPL-2.0-only
# contrmat / pairmat / vec2mat / cmicalc against test/port/oracle_tr/Contrast_pair_vector_matrix_helpers.json
# (metafor 5.3-4; generator make_Contrast_pair_vector_matrix_helpers.R; simulated data).
# Tolerance rtol 1e-8 (atol 1e-12); none of these is iterative. Failures are recorded, never loosened.
# src/port/tr_contrast_pair_vector_matrix_helpers.jl is not yet included by Metafor.jl, so it is included here.
# Run: julia --project=test/port test/port/runtests_tr_contrast_pair_vector_matrix_helpers.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :contrmat) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_contrast_pair_vector_matrix_helpers.jl"))
const RS = MP.Reshape

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "Contrast_pair_vector_matrix_helpers.json"))
const IN = O["inputs"]; const OUT = O["outputs"]
lst(v) = v isa AbstractVector ? v : (v === nothing ? Any[] : Any[v])
tofl(v) = (v === nothing || v isa AbstractString) ? NaN : Float64(v)
num(v) = Float64[tofl(x) for x in lst(v)]
close_(a, b) = length(a) == length(b) && all(((isnan(x) && isnan(y)) || isapprox(x, y; rtol=1e-8, atol=1e-12)) for (x, y) in zip(a, b))

function mkframe(spec, levels=nothing)
    cols = Any[]
    for c in spec["cols"]
        c = lst(c)
        if levels !== nothing
            push!(cols, RS.RFactor(String.(levels), Union{Missing,Int}[findfirst(==(s), levels) for s in c]))
        elseif any(v -> v isa AbstractString && v != "NA", c)
            push!(cols, Union{Missing,String}[String(v) for v in c])
        else
            push!(cols, Union{Missing,Float64}[tofl(v) for v in c])
        end
    end
    RS.RFrame(String.(spec["names"]), cols)
end
const DATA = Dict(k => mkframe(v, k == "d3" ? IN["contrmat"]["d3_levels"] : nothing) for (k, v) in IN["contrmat"]["data"])
kw(a) = (; (Symbol(k) => (v == "NA" ? missing : v isa AbstractVector ? collect(v) : v) for (k, v) in a)...)

nfail = 0; npass = 0; failures = String[]
function record(id, f)
    global nfail, npass
    msg = try
        f()
    catch e
        sprint(showerror, e)[1:min(end, 300)]
    end
    ok = msg === true
    ok ? (npass += 1) : (nfail += 1; push!(failures, "$id: $msg"))
    println(rpad(ok ? "ok" : "FAIL", 5), id, ok ? "" : "  $msg")
end
dnm(d) = d === nothing ? nothing : String.(d)
function check_mat(res, e)
    size(res) == Tuple(lst(e["dim"])) || return "dim $(size(res)) vs $(e["dim"])"
    close_(vec(Matrix(parent(res))), num(e["values"])) || return "values $(vec(parent(res))) vs $(e["values"])"
    rn = isempty(lst(e["rownames"])) ? nothing : String.(lst(e["rownames"]))
    cn = isempty(lst(e["colnames"])) ? nothing : String.(lst(e["colnames"]))
    dnm(res.dimnames[1]) == rn || return "rownames $(res.dimnames[1]) vs $rn"
    dnm(res.dimnames[2]) == cn || return "colnames $(res.dimnames[2]) vs $cn"
    true
end
function raises(f, msg)
    try
        f()
    catch e
        m = e isa ArgumentError ? e.msg : sprint(showerror, e)
        return m == msg ? true : "message '$m' vs '$msg'"
    end
    "no error; expected '$msg'"
end

for (name, cs) in IN["contrmat"]["cases"]
    record("contrmat:$name", () -> begin
        e = OUT["contrmat"][name]
        res = MP.contrmat(DATA[cs["data"]]; kw(cs["args"])...)
        e["type"] == "matrix" && return check_mat(res, e["value"])
        ev = e["value"]
        res.names == String.(ev["names"]) || return "names $(res.names) vs $(ev["names"])"
        for j in (RS.ncol(DATA[cs["data"]]) + 1):length(ev["names"])
            close_(Float64.(res.columns[j]), num(ev["cols"][j])) || return "col $j"
        end
        true
    end)
end
for (name, cs) in IN["contrmat"]["error_cases"]
    record("contrmat_err:$name", () -> raises(() -> MP.contrmat(DATA[cs["data"]]; kw(cs["args"])...), OUT["contrmat_errors"][name]))
end
record("contrmat_err:na_grp1", () -> begin
    d = copy(DATA["d1"]); c = copy(d.columns[2]); c[3] = missing; d.columns[2] = c
    raises(() -> MP.contrmat(d; grp1="t1", grp2="t2"), OUT["contrmat_errors"]["na_grp1"])
end)

pdv = IN["pairmat"]["data"]
const PD = (; (Symbol(n) => num(c) for (n, c) in zip(pdv["names"], pdv["cols"]))...)
const FITS = quiet_fits = with_logger(NullLogger()) do
    Dict("int" => MP.rma_uni(PD.yi, PD.vi; mods="~ x1 + x2 + x3 + z12", data=PD),
         "noint" => MP.rma_uni(PD.yi, PD.vi; mods="~ x1 + x2 + x3 - 1", data=PD),
         "io" => MP.rma_uni(PD.yi, PD.vi))
end
btt_(v) = v isa AbstractVector ? collect(v) : v
for (name, cs) in IN["pairmat"]["cases"]
    record("pairmat:$name", () -> begin
        a = (; btt=btt_(cs["btt"]))
        haskey(cs, "btt2") && (a = merge(a, (; btt2=btt_(cs["btt2"]))))
        haskey(cs, "fixed") && (a = merge(a, (; fixed=cs["fixed"])))
        check_mat(MP.pairmat(FITS[cs["fit"]]; a...), OUT["pairmat"][name])
    end)
end
PMERR = Dict("int_only" => () -> MP.pairmat(FITS["io"]; btt=1), "single" => () -> MP.pairmat(FITS["int"]; btt=2),
             "no_btt" => () -> MP.pairmat(FITS["int"]), "nonexist" => () -> MP.pairmat(FITS["int"]; btt=9),
             "mix" => () -> MP.pairmat(FITS["int"]; btt=[-1, 2]), "nomatch" => () -> MP.pairmat(FITS["int"]; btt="w"),
             "fixed_nomatch" => () -> MP.pairmat(FITS["int"]; btt="x.", fixed=true))
for (name, msg) in OUT["pairmat_errors"]
    record("pairmat_err:$name", () -> raises(PMERR[name], msg))
end

for (name, cs) in IN["vec2mat"]["cases"]
    record("vec2mat:$name", () -> begin
        a = (; (Symbol(k) => (k == "dimnames" ? String.(lst(v)) : v) for (k, v) in cs if k != "x")...)
        check_mat(MP.vec2mat(num(cs["x"]); a...), OUT["vec2mat"][name])
    end)
end
VMERR = Dict("len4" => () -> MP.vec2mat([1, 2, 3, 4]), "diag_len4" => () -> MP.vec2mat([1, 2, 3, 4]; diag=true),
             "dimn" => () -> MP.vec2mat([0.3, 0.5, 0.2]; dimnames=["a", "b"]))
for (name, msg) in OUT["vec2mat_errors"]
    record("vec2mat_err:$name", () -> raises(VMERR[name], msg))
end

# cmicalc is already exported by Metafor (keyword `correct`, R's `method`)
const MI = num(IN["cmicalc"]["mi"])
for (name, ev) in OUT["cmicalc"]
    record("cmicalc:$name", () -> begin
        res = name == "default" ? MP.cmicalc(MI) : name == "scalar" ? MP.cmicalc(10) :
              MP.cmicalc(MI; correct=IN["cmicalc"]["cases"][name]["method"])
        close_(Float64.(res), num(ev)) || return "$(res) vs $(ev)"
        true
    end)
end
for (name, m) in (("bad", "foo"), ("empty", ""))
    record("cmicalc_err:$name", () -> raises(() -> MP.cmicalc(MI; correct=m), OUT["cmicalc_errors"][name]))
end

println("\n$npass passed, $nfail failed")
foreach(println, failures)
@testset "contrmat/pairmat/vec2mat/cmicalc vs R 5.3-4" begin
    @test nfail == 0
end
