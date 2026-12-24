# SPDX-License-Identifier: GPL-2.0-only
# Further calls that take the result of another call (review of the repair of HUNT-chained-calls-23dec): labels, measure and sample
# sizes of a selection model, forest() and funnel() of an escalc() column, rbind(), cbind() and print of conv_*() results, labels of
# a numeric column, and results that must not share memory with their source.
# Every expected value comes from R 4.6.0 with metafor 5.3-4: oracle_chained_calls_23dec_review/make_oracle.R wrote oracle.tsv.
# Run: julia --project=. test/port/runtests_chained_calls_23dec_review.jl   (from the package root)

using Test, Logging
using Metafor
const MP = Metafor

const O = Dict{String,String}(split(l, '\t'; limit=2)[1] => split(l, '\t'; limit=2)[2] for l in eachline(joinpath(@__DIR__, "oracle_chained_calls_23dec_review", "oracle.tsv")))
txt(key) = String.(split(O[key], '|'))
f64(x) = Float64[ismissing(v) || v === nothing ? NaN : v for v in x]
near(x, key; rtol=1e-8) = (a = vec(f64(x)); b = parse.(Float64, txt(key)); length(a) == length(b) && all(isapprox.(a, b; rtol=rtol, atol=1e-10)))
quiet(f) = with_logger(f, NullLogger())
printed(x) = filter(!isempty, String.(rstrip.(split(sprint(show, MIME"text/plain"(), x; context=:displaysize => (100, 80)), '\n'))))

const DB = load_dataset("dat.bcg")
const Q = (ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg)
const e = escalc("RR"; data=DB, slab=:author, Q...)
const e0 = escalc("RR"; data=DB, Q...)
const eN = let x = copy(e), y = x.yi; y[3] = missing; x.yi = y; x end
const pr = escalc("PR"; xi=:xi, ni=:ni, data=load_dataset("dat.pritz1997"), slab=:authors)
const cd = conv_delta(yi=:yi, vi=:vi, data=pr, transf=transf_logit)

@testset "chained calls, 23 December 2026, review" begin

@testset "selmodel(): labels, measure and sample sizes ($n)" for (n, f) in (
        "esc" => () -> rma(:yi, :vi; data=e), "arg" => () -> rma(:yi, :vi; data=e0, slab=:author), "sub" => () -> rma(:yi, :vi; data=e, subset=-3),
        "na" => () -> rma(:yi, :vi; data=eN), "ML" => () -> rma(:yi, :vi; data=e, subset=-3, method="ML"))
    s = quiet(() -> selmodel(f(); type="halfnorm"))
    @test string.(s.slab) == txt("$n.slab")
    @test s.measure == O["$n.measure"]
    @test s.ids == parse.(Int, txt("$n.ids"))
    @test near(s.beta, "$n.beta"; rtol=1e-5)
    z = funnel(s; draw=false)
    @test near(z.x, "$n.fun.x")
    @test string.(z.slab) == txt("$n.fun.slab")
    @test near(funnel(s; yaxis="ni", draw=false).y, "$n.fun.ni")
    @test near(forest(s; draw=false).xlim, "$n.for.xlim")
end

@testset "selmodel(): labels in print(predict())" begin
    @test printed(predict(quiet(() -> selmodel(rma(:yi, :vi; mods="~ ablat", data=e); type="halfnorm")))) == txt("sel.pred")
end

@testset "forest() and funnel() of an outcome column" begin
    @test near(forest(e.yi, e.vi; draw=false).xlim, "yi.for.xlim")
    @test near(forest(e.yi, e.vi; slab=1:13, draw=false).xlim, "yi.for.xlim.slab")
    @test funnel(e.yi, e.vi; draw=false).slab == txt("yi.fun.slab")
    @test funnel(e.yi, e.vi; subset=2:7, draw=false).slab == txt("yi.fun.sub")
    @test near(funnel(e.yi, e.vi; yaxis="ni", draw=false).y, "yi.fun.ni")
    @test near(forest(cd.yi, cd.vi; draw=false).xlim, "cd.for.xlim")
    @test funnel(cd.yi, cd.vi; draw=false).slab == txt("cd.fun.slab")
end

@testset "rbind(), cbind() and print of conv_*() results" begin
    @test printed(cd) == txt("cd.print")
    r = rma(:yi, :vi; data=rbind(cd, cd))
    @test near(r.beta, "rb.beta")
    @test r.slab == txt("rb.slab")
    @test near(rma(:yi, :vi; data=rbind(pr, cd)).beta, "rbe.beta")
    c2 = conv_2x2(ori=:ori, ri=:ri, ni=:ni, n1i=:n1i, n2i=:n2i, data=(ori=[missing, 1.5], ri=[0.2, missing], ni=[100, 200], n1i=[50, 100], n2i=[40, 90]))
    @test printed(c2) == txt("c2.print")
    @test printed(cbind(c2; z=1:2)) == txt("c2.cbind")
    @test printed(rbind(c2, c2)) == txt("c2.rbind")
    s1 = summary(e); x = copy(e)
    x.est = s1.yi; x.lb = getproperty(s1, Symbol("ci.lb")); x.ub = getproperty(s1, Symbol("ci.ub"))
    r = rma(:yi, :vi; data=conv_wald(out=:est, ci_lb=:lb, ci_ub=:ub, data=x, replace="complete"))
    @test r.slab == txt("rep.slab")
    @test r.measure == O["rep.measure"]
end

@testset "labels of a numeric column, aggregate() of a factor" begin
    num = merge(NamedTuple(Symbol(n) => DB[!, n] for n in names(DB)), (y2=Float64.(DB.year), big=DB.year .* 1e5))
    @test rma(:yi, :vi; data=escalc("RR"; Q..., data=num, slab=:y2)).slab == txt("num.slab")
    @test rma(:yi, :vi; data=escalc("RR"; Q..., data=num, slab=:big)).slab == txt("big.slab")
    L = escalc("PLO"; xi=:out1, mi=:out2, data=to_long("OR"; Q..., data=DB))
    @test string.(aggregate(L; cluster=:study, struct_="ID").group) == txt("agg.group")
end

@testset "results do not share memory with their source" begin
    at = MP.EscalcMethods.attributes
    src = copy(pr); d = conv_delta(yi=:yi, vi=:vi, data=src, transf=transf_logit)
    at(d.yi)["slab"][1] = "x"; at(d.yi)["ni"][1] = -1; d.yi[1] = 9.0
    @test at(src.yi)["slab"][1] == "Giannotta et al." && at(src.yi)["ni"][1] == 17 && src.yi[1] < 1
    s = summary(d); b = cbind(d; z=1:14); c = copy(d); g = escalc("GEN"; yi=:yi, vi=:vi, data=d)
    for r in (s, b, c, g)
        at(r.yi)["slab"][2] = "changed"; r.yi[2] = 9.0
    end
    @test at(d.yi)["slab"][2] == "Haraguchi and Ebina" && d.yi[2] < 9
    @test d.attrs["digits"].values !== conv_delta(yi=[0.5], vi=[0.1], transf=log).attrs["digits"].values
    W = to_wide(load_dataset("dat.senn2013"); study="study", grp="treatment", ref="placebo", grpvars=4:6)
    m = contrmat(W; grp1="treatment.1", grp2="treatment.2"); v = W["mi.1"][1]; m["mi.1"][1] = -1
    @test W["mi.1"][1] == v
    L = to_long("OR"; Q..., data=DB); w = to_wide(L; study="study", grp="group", ref=2, grpvars=["out1", "out2"])
    w["study"].levels[1] = "changed"
    @test L["study"].levels[1] == "1"
    f = quiet(() -> selmodel(rma(:yi, :vi; data=e); type="halfnorm")); x11 = f.X[1, 1]
    f2 = quiet(() -> selmodel(f; type="beta")); f2.X[1, 1] = 5.0
    @test f.X[1, 1] == x11
end

end
