# SPDX-License-Identifier: GPL-2.0-or-later
# W2: rma_mh() and rma_peto() (all options) against real R metafor 5.3-4. Oracle: planning/w2/oracle-w2-mhpeto.json
# (137 cases, make-w2-mhpeto.R). Error cases pass only if the port raises a real error.
# Run: JULIA_NUM_THREADS=4 julia --project=test/port test/port/runtests_w2_mhpeto.jl   (optional arg: id substring)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "w2_common.jl"))
using .W2C
include(joinpath(@__DIR__, "w2_loadnew.jl"))

const O = load("mhpeto")
const DATA = O["meta"]["data"]
const OVER = Dict{Tuple{String,String},Tuple{Float64,Float64}}()   # documented in PROVENANCE-W2-mhpeto.md
const NUM = ("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "I2", "H2", "QE", "QEp", "CO", "COp", "MH", "MHp",
             "BD", "BDp", "TA", "TAp", "yi", "vi", "yi.f", "vi.f", "ni", "ni.f", "level", "add")
const INT = ("k", "k.f", "k.yi", "k.pos", "k.eff", "k.all", "p", "parms")

function fit_case(sp)
    dd, kw = build_args(sp, DATA)
    fn = sp["fn"] == "mh" ? MP.rma_mh : MP.rma_peto
    with_logger(NullLogger()) do
        fn(; data=dd, kw...)
    end
end

function check_case(c)
    probs = String[]; cid = c["id"]
    f = try
        fit_case(c["spec"])
    catch e
        e isa MP.NotImplementedInPort && return ["NotImplementedInPort: $(first(e.msg, 120))"]
        haskey(c, "error") && return String[]
        return ["port raised $(typeof(e)): $(first(first(split(sprint(showerror, e), '\n')), 200))"]
    end
    haskey(c, "error") && return ["R raised $(repr(first(c["error"], 90))) but the port returned a fit"]
    for nm in INT
        get(c, nm, nothing) === nothing && continue
        try
            v = pget(f, nm)
            if c[nm] isa Number && isnan(c[nm])
                (ismissing(v) || v === nothing || (v isa Number && isnan(v))) || push!(probs, "$nm: $v vs NA")
            else
                (ismissing(v) || v === nothing) ? push!(probs, "$nm: missing/NA in port, R $(c[nm])") :
                    (Int(v) == Int(c[nm]) || push!(probs, "$nm: $v vs $(c[nm])"))
            end
        catch e
            push!(probs, "$nm: $(first(sprint(showerror, e), 60))")
        end
    end
    for nm in NUM
        (haskey(c, nm) && c[nm] !== nothing) || continue
        try
            cmp_num(cid, nm, pget(f, nm), c[nm], probs, OVER)
        catch e
            push!(probs, "$nm: $(first(sprint(showerror, e), 60))")
        end
    end
    for nm in ("measure", "method", "test")
        get(c, nm, nothing) === nothing && continue
        try
            string(pget(f, nm)) == c[nm] || push!(probs, "$nm: $(repr(pget(f, nm))) vs $(repr(c[nm]))")
        catch e
            push!(probs, "$nm: $(first(sprint(showerror, e), 60))")
        end
    end
    if get(c, "not.na", nothing) !== nothing
        try
            Bool.(pget(f, "not.na")) == Bool.(c["not.na"] isa AbstractVector ? c["not.na"] : [c["not.na"]]) || push!(probs, "not.na differs")
        catch e
            push!(probs, "not.na: $(first(sprint(showerror, e), 60))")
        end
    end
    if get(c, "slab", nothing) !== nothing
        exp = c["slab"] isa AbstractVector ? c["slab"] : [c["slab"]]
        try
            string.(f.slab) == string.(exp) || push!(probs, "slab: $(f.slab[1:min(end,3)]) vs $(exp[1:min(end,3)])")
        catch e
            push!(probs, "slab: $(first(sprint(showerror, e), 60))")
        end
    end
    fit = get(c, "fit", nothing)
    if fit isa AbstractDict
        for col in ("ML", "REML")
            get(fit, col, nothing) === nothing && continue
            try
                cmp_num(cid, "fit." * col, getfield(f.fit_stats, Symbol(col)), fit[col], probs, OVER)
            catch e
                push!(probs, "fit.$col: $(first(sprint(showerror, e), 60))")
            end
        end
    end
    return probs
end

pat = isempty(ARGS) ? "" : ARGS[1]
cases = [c for c in O["cases"] if occursin(pat, c["id"])]
nf = report("mhpeto", cases, check_case)
@testset "W2 mhpeto" begin
    @test nf == 0
end
