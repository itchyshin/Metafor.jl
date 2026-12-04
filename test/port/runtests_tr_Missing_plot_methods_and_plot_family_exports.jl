# SPDX-License-Identifier: GPL-2.0-only
# Oracle tests: plot.permutest.rma.uni, plot.vif.rma, points.regplot, the plot/qqnorm stubs for rma.mv / rma.glmm,
# gosh() and the addpoly() generic (metafor 5.3-4) vs src/port/tr_Missing_plot_methods_and_plot_family_exports.jl.
# Golden: test/port/oracle_tr/Missing_plot_methods_and_plot_family_exports.json (make_...R; simulated data).
# The plot ports are run on R's own permutest / vif / regplot objects (permutations and VIF simulations use R's RNG);
# traces are compared with the planning/w3/TRACE-SPEC.md rule (rtol 1e-10; nested histogram / density objects field
# by field). gosh: closed-form DL/FE and MH/Peto at rtol 1e-10; REML (iterative, threshold 1e-12) at rtol 1e-8, with
# tau2 at the 0 boundary compared to the 1e-12 convergence threshold (tau not compared there).
# Run: julia --project=test/port test/port/runtests_tr_Missing_plot_methods_and_plot_family_exports.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :plot_permutest) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_Missing_plot_methods_and_plot_family_exports.jl"))   # not yet included

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "Missing_plot_methods_and_plot_family_exports.json"))
const C = O["cases"]; const D = O["data"]
num(v) = (v === nothing || v == "NA" || v == "NaN") ? NaN : v == "Inf" ? Inf : v == "-Inf" ? -Inf : Float64(v)
nums(v) = Float64[num(e) for e in (v isa AbstractVector ? v : [v])]
const RTOL = 1e-10
const KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side",
              "xlim", "ylim", "col", "border", "bg", "lty", "pch", "lwd", "labels", "legend")
const NESTED = ("breaks", "counts", "density", "mids", "x", "y", "bw")

function cmpv(r, p, rtol, what, errs)
    rv = r isa AbstractVector ? r : [r]
    pv = p isa AbstractVector ? collect(p) : [p]
    length(rv) == length(pv) || (push!(errs, "$what: length $(length(rv)) vs $(length(pv))"); return)
    for (a, b) in zip(rv, pv)
        if a isa AbstractString && !(a in ("NA", "NaN", "Inf", "-Inf"))
            string(b) == a || (b isa Real && tryparse(Float64, a) == b) || push!(errs, "$what: R $a vs port $b")
        elseif a === nothing
            b === nothing || push!(errs, "$what: R NULL vs port $b")
        else
            x = num(a isa Bool ? Float64(a) : a); y = b isa Bool ? Float64(b) : b isa AbstractString ? tryparse(Float64, b) : float(b)
            y === nothing && (push!(errs, "$what: R $x vs port $b"); continue)
            (isnan(x) && isnan(y)) || x == y || abs(x - y) <= 1e-12 + rtol * abs(x) || push!(errs, "$what: R $x vs port $y")
        end
    end
end

function cmp_trace(ref, port; rtol=RTOL)
    errs = String[]
    rfn = [t["fn"] for t in ref]; pfn = [c.fn for c in port]
    rfn == pfn || return ["fn sequence: R $rfn vs port $pfn"]
    for (i, (rt, pc)) in enumerate(zip(ref, port))
        w = "$i:$(rt["fn"])"
        for k in KEYS
            haskey(rt["args"], k) || continue
            haskey(pc.args, k) || (push!(errs, "$w missing $k"); continue)
            rv = rt["args"][k]; pv = pc.args[k]
            if rv isa AbstractDict
                for sk in NESTED
                    (haskey(rv, sk) && rv[sk] !== nothing) || continue
                    pv isa AbstractDict && haskey(pv, sk) || (push!(errs, "$w missing $k.$sk"); continue)
                    cmpv(rv[sk], pv[sk], rtol, "$w.$k.$sk", errs)
                end
            else
                cmpv(rv, pv, rtol, "$w.$k", errs)
            end
        end
        if haskey(rt, "usr") && rt["usr"] !== nothing
            pc.usr === nothing ? push!(errs, "$w missing usr") : cmpv(rt["usr"], pc.usr, rtol, "$w.usr", errs)
        end
    end
    errs
end

kw(; k...) = k
const PERM = Dict(
    "perm.int.default" => ("pI", kw()), "perm.int.dens" => ("pI", kw(lwd=[2, 1, 1, 4], legend=true)),
    "perm.int.lwd1" => ("pI", kw(lwd=1)), "perm.int.lwd2" => ("pI", kw(lwd=[3, 2], legend="topleft")),
    "perm.int.lwd3" => ("pI", kw(lwd=[1, 0, 2], legend=Dict("x" => "bottomright", "cex" => 0.8, "inset" => 0.05))),
    "perm.int.freq" => ("pI", kw(freq=true, lwd=[2, 1, 1, 4])), "perm.int.trim" => ("pI", kw(trim=0.1, lwd=[2, 1, 1, 0])),
    "perm.int.breaks" => ("pI", kw(breaks=8, col="gray", border="white", col_out="orange", col_ref="black",
                                   col_density="green", adjust=0.5, lwd=[2, 1, 1, 4])),
    "perm.int.greater" => ("pI", kw(alternative="greater")), "perm.int.less" => ("pI", kw(alternative="less")),
    "perm.int.px2" => ("pI", kw(p2defn="px2")), "perm.int.coef" => ("pI", kw(stat="coef", lwd=[2, 1, 1, 4])),
    "perm.int.err.trim" => ("pI", kw(trim=0.5)), "perm.int.err.legend" => ("pI", kw(legend=3, lwd=[2, 1, 1, 4])),
    "perm.int.err.none" => ("pI", kw(beta=NaN)), "perm.mods.default" => ("pM", kw()),
    "perm.mods.QM" => ("pM", kw(QM=true, lwd=[2, 1, 1, 4], legend=true)),
    "perm.mods.QM.only" => ("pM", kw(QM=true, beta=NaN, lwd=[2, 1, 1, 4])),
    "perm.mods.QM.trim" => ("pM", kw(QM=true, beta=2, trim=0.2)), "perm.mods.beta1" => ("pM", kw(beta=1)),
    "perm.mods.beta.str" => ("pM", kw(beta="x2", stat="coef")),
    "perm.mods.beta.neg" => ("pM", kw(beta=-1, p2defn="px2", lwd=[2, 1, 1, 4])), "perm.mods.err.btt" => ("pM", kw(beta=7)),
    "perm.knha.QM" => ("pMk", kw(QM=true, lwd=[2, 1, 1, 4])),
    "perm.knha.coef" => ("pMk", kw(beta=[2, 3], stat="coef", alternative="less")), "perm.ls.default" => ("pLS", kw()),
    "perm.ls.QMQS" => ("pLS", kw(QM=true, QS=true, lwd=[2, 1, 1, 4])),
    "perm.ls.alpha12" => ("pLS", kw(alpha=[1, 2], beta=NaN, alternative="greater", lwd=[2, 1, 1, 4])),
    "perm.ls.alpha.px2" => ("pLS", kw(alpha=2, beta=NaN, p2defn="px2", trim=0.1)),
    "perm.ls.alpha.NA" => ("pLS", kw(alpha=NaN, beta=2, stat="coef")), "perm.ls.alpha.str" => ("pLS", kw(alpha="z1")))
const VIF = Dict(
    "vif.default" => ("vM", kw()), "vif.dens" => ("vM", kw(lwd=[2, 1])), "vif.lwd1" => ("vM", kw(lwd=3)),
    "vif.freq" => ("vM", kw(freq=true, lwd=[2, 1])),
    "vif.trim" => ("vM", kw(trim=0.2, lwd=[2, 1], breaks=10, col="gray", border="white", col_out="orange",
                            col_density="green", adjust=2)),
    "vif.nolines" => ("vM", kw(lwd=0)), "vif.btt" => ("vMb", kw(lwd=[2, 1])), "vif.ls" => ("vL", kw(lwd=[2, 1])),
    "vif.err.nosim" => ("vM0", kw()), "vif.err.trim" => ("vM", kw(trim=0.5)))
const PTS = Dict("pts.default" => ("rp1", kw()), "pts.label" => ("rp2", kw()), "pts.label.all" => ("rp3", kw()),
                 "pts.dots" => ("rp2", kw(col="red")))

function run_case(case, f, obj, k)
    ref = C[case]
    if haskey(ref, "error")
        err = try
            with_logger(NullLogger()) do; f(obj; k...); end; nothing
        catch e
            e
        end
        @test err !== nothing
        err === nothing || @test sprint(showerror, err) |> s -> occursin(ref["error"], s)
        return
    end
    res = with_logger(NullLogger()) do; f(obj; k...); end
    errs = cmp_trace(ref["trace"], res.trace)
    isempty(errs) || println(case, ": ", join(errs[1:min(end, 6)], " | "))
    @test isempty(errs)
end

vifobj(n) = (v = O["vif"][n]; haskey(v, "beta") && !haskey(v, "class") ? merge(v, Dict("class" => ["vif.rma"])) : v)

@testset "plot.permutest.rma.uni" begin
    for (case, (n, k)) in sort(collect(PERM); by=first)
        @testset "$case" begin run_case(case, MP.plot_permutest, O["permutest"][n], k) end
    end
    @test_throws ArgumentError MP.plot_permutest(Dict("class" => ["rma.uni"]))
    # end to end: the port's own exact permutest() (2^6 sign flips, DL closed form)
    res = MP.rma_uni(nums(D["yi"]), nums(D["vi"]); method="DL")
    pp = with_logger(NullLogger()) do; MP.permutest(res; exact=true); end
    for case in ("perm.int.dens", "perm.int.px2", "perm.int.trim")
        errs = cmp_trace(C[case]["trace"], MP.plot_permutest(pp; PERM[case][2]...).trace)
        isempty(errs) || println("e2e ", case, ": ", join(errs[1:min(end, 6)], " | "))
        @test isempty(errs)
    end
end

@testset "plot.vif.rma" begin
    for (case, (n, k)) in sort(collect(VIF); by=first)
        @testset "$case" begin run_case(case, MP.plot_vif, vifobj(n), k) end
    end
    @test_throws ArgumentError MP.plot_vif(Dict("class" => ["rma.uni"]))
end

@testset "points.regplot" begin
    for (case, (n, k)) in sort(collect(PTS); by=first)
        @testset "$case" begin run_case(case, MP.points_regplot, merge(O["regplot"][n], Dict("class" => "regplot")), k) end
    end
    e = try MP.points_regplot(Dict("class" => ["rma.uni"])) catch e; e end
    @test e isa ArgumentError && e.msg == C["pts.err.class"]["error"]
end

@testset "stubs" begin
    yi = nums(D["yi"]); vi = nums(D["vi"])
    uni = MP.rma_uni(yi, vi; method="DL")
    mv = with_logger(NullLogger()) do; MP.rma_mv(yi, vi; random="~ 1 | id", data=(id=collect(1:6),)); end
    for (case, f, obj) in (("stub.plot.rma.mv", MP.plot_rma_mv, mv), ("stub.qqnorm.rma.mv", MP.qqnorm_rma_mv, mv),
                           ("stub.plot.rma.mv.wrong", MP.plot_rma_mv, uni), ("stub.qqnorm.rma.glmm.wrong", MP.qqnorm_rma_glmm, uni),
                           ("stub.plot.rma.glmm", MP.plot_rma_glmm, Dict("class" => ["rma.glmm", "rma"])),
                           ("stub.qqnorm.rma.glmm", MP.qqnorm_rma_glmm, Dict("class" => ["rma.glmm", "rma"])))
        e = try f(obj) catch e; e end
        @test e isa ArgumentError && e.msg == C[case]["error"]
    end
end

function gosh_cmp(name, g)
    ref = O["gosh"][name]; errs = String[]
    reml = name == "gosh.REML"
    t2 = nums(ref["res"]["tau2"]); edge = reml .& (t2 .< 1e-10)
    pk = collect(keys(g.res))
    for (j, (col, rv)) in enumerate(ref["res"])
        pv = Float64.(g.res[Symbol(col) in pk ? Symbol(col) : pk[j]])
        r = nums(rv)
        if reml && col in ("tau2", "tau")
            col == "tau2" && (all(abs.(pv[edge] .- r[edge]) .<= 1e-12) || push!(errs, "REML boundary tau2"))
            pv = pv[.!edge]; r = r[.!edge]
        end
        cmpv(r, pv, reml ? 1e-8 : RTOL, "res.$col", errs)
    end
    cmpv(nums(ref["incl"]["data"]), vec(Float64.(g.incl)), 0.0, "incl", errs)
    cmpv(Float64.(ref["fit"]), Float64.(g.fit), 0.0, "fit", errs)
    errs
end

@testset "gosh" begin
    yi = nums(D["yi"]); vi = nums(D["vi"]); x1 = nums(D["x1"])
    cnt = (ai=nums(D["ai"]), bi=nums(D["bi"]), ci=nums(D["ci"]), di=nums(D["di"]))
    fits = Dict("gosh.DL" => MP.rma_uni(yi, vi; method="DL"), "gosh.FE" => MP.rma_uni(yi, vi; method="FE"),
                "gosh.REML" => MP.rma_uni(yi, vi; method="REML", control=(threshold=1e-12, maxiter=1000)),
                "gosh.mods" => MP.rma_uni(yi, vi; mods="~ x1", data=(x1=x1,), method="DL"),
                "gosh.MH" => MP.rma_mh(; cnt..., measure="OR"), "gosh.PETO" => MP.rma_peto(; cnt...),
                "gosh.subsets.big" => MP.rma_uni(yi, vi; method="DL"))
    for (name, f) in sort(collect(fits); by=first)
        g = with_logger(NullLogger()) do; MP.gosh(f; progbar=false, (name == "gosh.subsets.big" ? (subsets=1000,) : ())...); end
        errs = gosh_cmp(name, g)
        isempty(errs) || println(name, ": ", join(errs[1:min(end, 6)], " | "))
        @test isempty(errs)
    end
    e = try MP.gosh(fits["gosh.DL"]; subsets=1) catch e; e end
    @test e isa ArgumentError && e.msg == O["gosh"]["gosh.err.subsets"]["error"]
    mv = with_logger(NullLogger()) do; MP.rma_mv(yi, vi; random="~ 1 | id", data=(id=collect(1:6),)); end
    e = try MP.gosh(mv) catch e; e end
    @test e isa ArgumentError && e.msg == O["gosh"]["gosh.err.mv"]["error"]
    e = try MP.gosh(MP.rma_uni(yi[1:1], vi[1:1]; method="DL")) catch e; e end
    @test e isa ArgumentError && e.msg == O["gosh"]["gosh.err.k1"]["error"]
end

@testset "addpoly generic" begin
    yi = nums(D["yi"]); vi = nums(D["vi"])
    res = MP.rma_uni(yi, vi; method="DL")
    r1 = MP.Recorder(); r2 = MP.Recorder()
    MP.addpoly(res; row=-1, mlab="RE Model", rec=r1); MP.addpoly_rma(res; row=-1, mlab="RE Model", rec=r2)
    @test [c.fn for c in r1.calls] == [c.fn for c in r2.calls] && isequal([c.args for c in r1.calls], [c.args for c in r2.calls])
    # R: addpoly(res) and addpoly.rma(res) record the same calls
    @test [t["fn"] for t in C["addpoly.generic.rma"]["trace"]] == [t["fn"] for t in C["addpoly.method.rma"]["trace"]]
    r3 = MP.Recorder(); r4 = MP.Recorder()
    MP.addpoly([0.1, 0.3]; vi=[0.01, 0.02], rows=[-1, -2], mlab=["A", "B"], rec=r3)
    MP.addpoly_default([0.1, 0.3]; vi=[0.01, 0.02], rows=[-1, -2], mlab=["A", "B"], rec=r4)
    @test isequal([c.args for c in r3.calls], [c.args for c in r4.calls])
    @test [c.fn for c in r3.calls] == [t["fn"] for t in C["addpoly.generic.default"]["trace"]]
    @test [c.fn for c in r1.calls] == [t["fn"] for t in C["addpoly.generic.rma"]["trace"]]
end
