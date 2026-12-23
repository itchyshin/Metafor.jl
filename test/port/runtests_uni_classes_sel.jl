# SPDX-License-Identifier: GPL-2.0-only
# selmodel() of a trimfill() result against R (metafor 5.3-4; oracle_uni_classes_sel/make_oracle.R): R's object keeps the class
# "rma.uni.trimfill", so print() and summary() begin with the number of missing studies. (R shows the wrong number there, because selmodel() stores its own
# element 'k0' in the object: 0 studies left out by 'subset'. The port shows the number of the trimfill() result; COMPATIBILITY.md.)
# trimfill() and robust() results, and what is made from them, own their arrays: changing them never changes the source.
using Test, Logging
isdefined(Main, :Metafor) || @eval using Metafor

@testset "selmodel() of trimfill() results; results own their arrays" begin
    M = Main.Metafor
    B = M.load_dataset("dat.bcg")
    E = M.escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=B)
    yi, vi = Float64.(E.yi), Float64.(E.vi)
    quiet(f) = with_logger(f, NullLogger())
    lines_(s) = filter(!isempty, rstrip.(split(s, '\n')))
    txt(x) = lines_(sprint(show, MIME"text/plain"(), x))
    want = Dict{String,Vector{String}}(); key = ""
    for l in eachline(joinpath(@__DIR__, "oracle_uni_classes_sel", "oracle.txt"))
        startswith(l, "## ") ? (key = l[4:end]; want[key] = String[]) : isempty(rstrip(l)) || push!(want[key], rstrip(l))
    end
    for m in ("FE", "ML", "REML")
        x = quiet(() -> M.selmodel(M.trimfill(M.rma_uni(yi, vi; method=m); estimator=m == "FE" ? "R0" : "L0"); type="stepfun", steps=0.5))
        @test M.anova(x; btt=1).class == want["$m class"]
        k0 = m == "FE" ? 4 : 1                # R: trimfill(...)$k0
        fix(v) = replace.(v, " side: 0 (SE" => " side: $k0 (SE")
        @test txt(x) == fix(want["$m print"])
        @test txt(summary(x)) == fix(want["$m summary"])
    end

    # overwrite every array of a result (not the containers it was made from, field `rx`) and look at the source
    wipe!(v::Array{<:Number}) = fill!(v, zero(eltype(v)))
    wipe!(v::BitArray) = fill!(v, false)
    wipe!(v::Union{AbstractDict,NamedTuple}) = foreach(wipe!, values(v))
    wipe!(v::Array) = foreach(wipe!, v)
    wipe!(x::Union{M.RmaUni,M.RmaUniSelmodel}) = foreach(f -> f === :rx || wipe!(getfield(x, f)), fieldnames(typeof(x)))
    wipe!(v) = nothing
    state(x) = (repr(M.coef(x)), repr(M.se(x)), sprint(show, MIME"text/plain"(), x), M.residuals(x), M.weights(x), M.blup(x).pred)
    g(x) = [mod1(i, 5) for i in 1:x.k_all]
    G = [mod1(i, 5) for i in 1:13]
    src = ["rma" => () -> M.rma_uni(yi, vi; digits=5), "trimfill" => () -> M.trimfill(M.rma_uni(yi, vi)), "trimfill, none filled in" => () -> M.trimfill(M.rma_uni(yi, vi); side="left"),
           "robust" => () -> M.robust(M.rma_uni(yi, vi); cluster=G), "clubSandwich" => () -> M.robust(M.rma_uni(yi, vi); cluster=G, clubSandwich=true)]
    made = ["trimfill" => x -> M.trimfill(x), "trimfill left" => x -> M.trimfill(x; side="left"), "robust" => x -> M.robust(x; cluster=g(x)),
            "clubSandwich" => x -> M.robust(x; cluster=g(x), clubSandwich=true)]
    for (n, mk) in src, (n2, f) in made
        x = quiet(mk)
        x isa M.RobustRma && startswith(n2, "trimfill") && continue
        a = state(x)
        r = quiet(() -> f(x))
        @test isequal(M.formula(r; type="yi"), M.formula(x; type="yi"))
        wipe!(r); r isa M.RobustRma && wipe!(getfield(r, :fit))
        @test isequal(state(x), a)
    end
end
