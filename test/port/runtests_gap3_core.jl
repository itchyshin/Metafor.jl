# SPDX-License-Identifier: GPL-2.0-only
# R 5.3-4 cross-check (test/port/oracle_gap3_core/gap3_core.json, made by make_gap3_core.R; simulated data only) of
#   anova(X=) for an rma.mv fit with numeric, non-whole `dfs` (values and printed text),
#   rma.mv with dist="gcd" (great-circle distances as in sp::spDists(longlat=TRUE)),
#   predict for rma.mv: pi_type "riley", "t", "tN", "simple"; newvi; hetvar; two '~ inner | outer' terms with
#     tau2_levels and gamma2_levels,
#   ranef, cooks_distance and dfbetas for rma.mv fits with an R argument, two '~ inner | outer' terms, struct GEN and
#     GDIAG, and a spatial structure,
#   vif: reestimate=true and sim= for rma.mv and rma.uni, and sim= for a location-scale model (both parts);
#     table=true (printed coefficient table); btt, table and R's errors for rma.glmm (dat.bcg),
#   factor() and as.factor() around the variables of a 'random' formula of rma.mv.
# Tolerances: relative 1e-6 (absolute 1e-8) unless a testset says otherwise; the model with two terms has two tau^2
# estimates at the boundary (about 1e-10), so its results use relative 1e-5 (absolute 1e-6 for the random effects
# of those two levels, whose standard errors are about 1e-5), and the scale VIFs of the
# location-scale model use relative 1e-4 (reestimate=true, measured 5e-5) and 1e-3 (sim=, measured 4.5e-5): each
# is a fresh location-scale refit, whose optimum differs slightly from R's. Printed text is compared exactly.
# Run: julia --project=. test/port/runtests_gap3_core.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
using DataFrames: DataFrame
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
const G3 = Metafor

const G3O = JSON.parsefile(joinpath(@__DIR__, "oracle_gap3_core", "gap3_core.json"))
const G3OUT = G3O["out"]
g3col(k, T) = [T(r[k]) for r in G3O["data"]]
const G3D = DataFrame(study=g3col("study", Int), id=g3col("id", Int), arm=g3col("arm", String), out=g3col("out", String),
                      x1=g3col("x1", Float64), x2=g3col("x2", Float64), x3=g3col("x3", Float64), lon=g3col("lon", Float64),
                      lat=g3col("lat", Float64), vi=g3col("vi", Float64), yi=g3col("yi", Float64))
G3D[!, :const] = fill(1, length(G3D.yi))
const G3R = reduce(hcat, [Float64.(c) for c in G3O["Rm"]])

g3fl(v) = (v isa AbstractString || v === nothing) ? NaN : Float64(v)
g3vec(v) = v isa AbstractVector ? (isempty(v) ? Float64[] : (v[1] isa AbstractVector ? reduce(vcat, [g3fl.(r) for r in v]) : g3fl.(v))) : [g3fl(v)]
# `a` is compared with the R values `b` (a nested JSON matrix is read row by row)
function g3eq(a, b; rtol=1e-6, atol=1e-8)
    a = vec(Float64.(collect(a))); b = g3vec(b)
    length(a) == length(b) && all(i -> (isnan(a[i]) && isnan(b[i])) || isapprox(a[i], b[i]; rtol=rtol, atol=atol), eachindex(a))
end
g3rows(m) = permutedims(m)   # Julia matrices are stored by column, the JSON by row
g3q(f) = with_logger(f, NullLogger())
g3txt(x) = strip(join([rstrip(z) for z in split(sprint(show, MIME"text/plain"(), x), '\n')], "\n"), '\n')
g3norm(s) = strip(join([rstrip(z) for z in split(s, '\n')], "\n"), '\n')
g3pred(p, o; kw...) = all(g3eq(getproperty(p, s), o[k]; kw...) for (s, k) in
                          ((:pred, "pred"), (:se, "se"), (:ci_lb, "ci.lb"), (:ci_ub, "ci.ub"), (:pi_lb, "pi.lb"), (:pi_ub, "pi.ub")))
g3fit(f, o; kw...) = all(g3eq(getproperty(f, Symbol(k)), o[k]; kw...) for k in ("beta", "se", "sigma2", "tau2", "rho", "gamma2")
                         if haskey(o, k) && !(o[k] isa AbstractVector && isempty(o[k]))) && g3eq([G3.logLik(f)], o["ll"]; kw...)

const G3FD = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ 1 | study/id", data=G3D, test="t", dfs=[10.5, 8.25]))
const G3F2 = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random=["~ arm | study", "~ out | study"], struct_=["DIAG", "DIAG"], data=G3D))
const G3FR = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ 1 | study", R=Dict("study" => (string.(1:10), G3R)), data=G3D))
const G3FGEN = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ x1 | study", struct_="GEN", data=G3D))
const G3FGD = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ x1 | study", struct_="GDIAG", data=G3D))
const G3FSP = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ lon + lat | const", struct_="SPEXP", data=G3D))
const G3FGCD = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ lon + lat | const", struct_="SPEXP", dist="gcd", data=G3D))

@testset "anova(X=) with numeric dfs that are not whole numbers" begin
    for (id, X) in (("a1", [1.0 0; 1 1]), ("a2", [1.0 2]))
        o = G3OUT["anova"][id]
        a = g3q(() -> anova(G3FD; X=X))
        @test g3eq([a.QM, a.QMp], [o["QM"], o["QMp"]])
        @test g3eq(collect(Float64, a.QMdf), o["QMdf"])
        @test g3eq(a.pval, o["pval"])
        @test g3txt(a) == g3norm(o["text"])
    end
end

@testset "rma.mv with dist=\"gcd\"" begin
    d6 = [G3._gcdist(G3D.lon[i], G3D.lon[j], G3D.lat[i], G3D.lat[j]) for i in 1:6, j in 1:6]
    @test g3eq(g3rows(d6), G3OUT["gcd_dist"]; rtol=1e-12)
    @test g3fit(G3FGCD, G3OUT["fits"]["gcd"]; rtol=1e-5)
    @test !g3eq(G3FGCD.rho, G3OUT["fits"]["sp"]["rho"]; rtol=1e-2)      # not the euclidean fit
    @test_throws ArgumentError rma_mv(G3D.yi, G3D.vi; random="~ lon + lat + x1 | const", struct_="SPEXP", dist="gcd", data=G3D)
end

@testset "predict for rma.mv: interval types, newvi, hetvar" begin
    P = G3OUT["pred"]
    for pt in ("riley", "t", "t7", "simple")
        @test g3pred(g3q(() -> predict(G3FD; pi_type=pt)), P[pt])
    end
    @test g3pred(g3q(() -> predict(G3FD; newmods=[-1, 0, 1], pi_type="riley")), P["new_riley"])
    @test g3pred(g3q(() -> predict(G3FD; newmods=[-1, 0, 1], newvi=[0.02, 0.05, 0.1])), P["newvi"])
    @test g3pred(g3q(() -> predict(G3FD; newmods=[-1, 0, 1], hetvar=0.07)), P["hetvar"])
end

@testset "predict for rma.mv with two '~ inner | outer' terms" begin
    P = G3OUT["pred2"]; kw = (rtol=1e-5, atol=1e-7)
    @test g3eq(G3F2.beta, G3OUT["fit2"]["beta"]; kw...) && g3eq(G3F2.tau2, G3OUT["fit2"]["tau2"]; kw...) &&
          g3eq(G3F2.gamma2, G3OUT["fit2"]["gamma2"]; kw...) && g3eq([G3.logLik(G3F2)], G3OUT["fit2"]["ll"]; kw...)
    @test g3pred(g3q(() -> predict(G3F2)), P["fitted"]; kw...)
    @test g3pred(g3q(() -> predict(G3F2; newmods=[0, 1], tau2_levels=["a", "c"], gamma2_levels=["p", "q"])), P["new"]; kw...)
    @test g3pred(g3q(() -> predict(G3F2; newmods=0.5, tau2_levels="b", gamma2_levels="q", newvi=0.05)), P["new1"]; kw...)
    @test g3pred(g3q(() -> predict(G3F2; newmods=[0, 1])), P["newna"]; kw...)      # no levels: no prediction interval
    @test g3pred(g3q(() -> predict(G3F2; newmods=[0, 1], hetvar=[0.1, 0.2])), P["hetvar"]; kw...)
    @test g3pred(g3q(() -> predict(G3F2; newmods=[0, 1], tau2_levels=["a", "c"], gamma2_levels=["p", "q"], pi_type="riley")), P["riley"]; kw...)
end

@testset "ranef for rma.mv: R argument, two terms, GEN, GDIAG, spatial" begin
    @test g3fit(G3FR, G3OUT["fits"]["R"]) && g3fit(G3FGEN, G3OUT["fits"]["gen"]) && g3fit(G3FGD, G3OUT["fits"]["gdiag"])
    @test g3fit(G3FSP, G3OUT["fits"]["sp"]; rtol=1e-5)
    for (id, f, rt, at) in (("R", G3FR, 1e-6, 1e-8), ("two", G3F2, 1e-5, 1e-6), ("sp", G3FSP, 1e-5, 1e-8), ("gcd", G3FGCD, 1e-5, 1e-8))
        r = g3q(() -> ranef(f)); o = G3OUT["ranef"][id]
        @test sort(String.(collect(propertynames(r)))) == sort(collect(keys(o)))
        for (nm, oc) in o
            c = getproperty(r, Symbol(nm))
            @test c.rownames == String.(oc["names"])
            @test g3eq(c.intrcpt, oc["intrcpt"]; rtol=rt, atol=at) && g3eq(c.se, oc["se"]; rtol=rt, atol=at) &&
                  g3eq(c.pi_lb, oc["pi.lb"]; rtol=rt, atol=at) && g3eq(c.pi_ub, oc["pi.ub"]; rtol=rt, atol=at)
        end
    end
    for (id, f) in (("gen", G3FGEN), ("gdiag", G3FGD))      # R returns the matrix of random coefficients
        r = g3q(() -> ranef(f)); o = G3OUT["ranef"][id]["matrix"]
        @test r isa RArray && String.(r.dimnames[1]) == String.(o["names"]) && String.(r.dimnames[2]) == String.(o["cols"])
        @test g3eq(g3rows(r.data), o["value"]; atol=1e-7)
    end
end

@testset "cooks_distance and dfbetas for rma.mv: R argument, two terms, spatial" begin
    for (id, f, rt) in (("R", G3FR, 1e-5), ("two", G3F2, 1e-4), ("sp", G3FSP, 1e-5))
        o = G3OUT["infl"][id]
        @test g3eq(g3q(() -> cooks_distance(f)), o["cook"]; rtol=rt, atol=1e-7)
        @test g3eq(g3q(() -> cooks_distance(f; cluster=G3D.study)), o["cookcl"]; rtol=rt, atol=1e-7)
        d = g3q(() -> dfbetas(f; cluster=G3D.study))
        @test g3eq(g3rows(hcat(d["intrcpt"], d["x1"])), o["dfb"]; rtol=rt, atol=1e-6)
    end
end

@testset "vif: reestimate and sim" begin
    V = G3OUT["vif"]
    fv = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1 + x3 + arm", random="~ 1 | study/id", data=G3D))
    fu = g3q(() -> rma_uni(G3D.yi, G3D.vi; mods="~ x1 + x3 + arm", data=G3D))
    fls = g3q(() -> rma_uni(G3D.yi, G3D.vi; mods="~ x1 + x3", scale="~ x1 + x3 + x2", data=G3D))
    function ok(r, o; rtol=1e-6, simtol=rtol)
        g3eq(r["vifs"], o["vifs"]; rtol=rtol) || return false
        o["prop"] isa AbstractVector || return !haskey(r, "prop")
        g3eq(r["prop"], o["prop"]; rtol=1e-12) && g3eq(g3rows(r["sim"]), o["sim"]; rtol=simtol)
    end
    @test ok(g3q(() -> vif(fv)), V["mv"])
    @test ok(g3q(() -> vif(fv; reestimate=true)), V["mv_re"])
    @test ok(g3q(() -> vif(fv; btt=4:5, reestimate=true)), V["mv_btt_re"])
    @test ok(g3q(() -> vif(fv; sim=20, seed=1234)), V["mv_sim"])
    @test ok(g3q(() -> vif(fv; sim=20, seed=1234, reestimate=true)), V["mv_sim_re"])
    @test ok(g3q(() -> vif(fu; sim=20, seed=1234)), V["uni_sim"])
    @test ok(g3q(() -> vif(fu; sim=20, seed=1234, reestimate=true)), V["uni_sim_re"])
    @test ok(g3q(() -> vif(fu; sim=20, seed=1234, parallel="multicore", ncpus=2)), V["uni_sim"])   # same values as in R
    @test g3txt(g3q(() -> vif(fv; sim=20, seed=1234))) == g3norm(G3OUT["vif_text"]["mv_sim"])
    # location-scale model: both parts
    @test g3eq(fls.beta, G3OUT["fls"]["beta"]) && g3eq(fls.alpha, G3OUT["fls"]["alpha"]; rtol=1e-5)
    for (id, kw) in (("ls", (;)), ("ls_re", (reestimate=true,)), ("ls_sim", (sim=20, seed=1234)))
        r = g3q(() -> vif(fls; kw...))
        @test ok(r["beta"], V[id]["beta"]; rtol=1e-5)
        @test ok(r["alpha"], V[id]["alpha"]; rtol=1e-4, simtol=1e-3)
    end
    @test g3txt(g3q(() -> vif(fls; sim=20, seed=1234))) == g3norm(G3OUT["vif_text"]["ls_sim"])
    # table=true: the coefficient table next to the VIFs, as printed by R
    VT = G3OUT["vif_table"]
    fuk = g3q(() -> rma_uni(G3D.yi, G3D.vi; mods="~ x1 + x3 + arm", data=G3D, test="knha"))
    fvt = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1 + x3 + arm", random="~ 1 | study/id", data=G3D, test="t"))
    @test g3txt(g3q(() -> vif(fu; table=true))) == g3norm(VT["uni"])
    @test g3txt(g3q(() -> vif(fuk; table=true))) == g3norm(VT["uni_knha"])
    @test g3txt(g3q(() -> vif(fv; table=true))) == g3norm(VT["mv"])
    @test g3txt(g3q(() -> vif(fvt; table=true))) == g3norm(VT["mv_t"])
    @test g3txt(g3q(() -> vif(fu; table=true, sim=20, seed=1234))) == g3norm(VT["uni_sim"])
    # location-scale model: each part as R prints it on its own (R's print of the whole object shows the p-values
    # with one digit, "<.1"; that is not copied)
    vl = g3q(() -> vif(fls; table=true))
    @test g3norm(G3.rtext_vif(vl["beta"])) == g3norm(VT["ls_beta"])
    # printed scale part of a location-scale fit: differs from R with Julia 1.10 on x86-64 Linux only (xfail_off_arm64_mac.jl)
    xf_test(xf_list(String[], ["vif-ls-alpha"]), "vif-ls-alpha", g3norm(G3.rtext_vif(vl["alpha"])) == g3norm(VT["ls_alpha"]))
    lsall = g3txt(vl)
    @test occursin("Location Coefficients:", lsall) && occursin("Scale Coefficients:", lsall) && occursin("0.0044", lsall)
end

@testset "vif for rma.glmm: btt, table, and R's errors for sim and reestimate" begin
    B = G3O["bcg"]; o = G3OUT["vif_glmm"]
    bcg = (tpos=Int.(B["tpos"]), tneg=Int.(B["tneg"]), cpos=Int.(B["cpos"]), cneg=Int.(B["cneg"]),
           ablat=Float64.(B["ablat"]), year=Float64.(B["year"]), alloc=String.(B["alloc"]))
    fg = g3q(() -> rma_glmm(; measure="OR", ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, mods="~ ablat + year + alloc",
                            data=bcg, model="UM.FS"))
    @test g3eq(fg.beta, o["beta"])
    @test g3eq(g3q(() -> vif(fg))["vifs"], o["default"])
    @test g3eq(g3q(() -> vif(fg; btt=4:5))["vifs"], o["btt"])
    @test g3eq(g3q(() -> vif(fg; btt=[[2], [4, 5]]))["vifs"], o["btt_list"])
    @test g3eq(g3q(() -> vif(fg; btt="alloc"))["vifs"], o["btt_str"])
    @test g3txt(g3q(() -> vif(fg; btt=4:5))) == g3norm(o["btt_text"])
    @test g3txt(g3q(() -> vif(fg; table=true))) == g3norm(o["table_text"])
    msg(f) = try; f(); ""; catch e; sprint(showerror, e); end
    @test occursin(o["err_sim"], msg(() -> vif(fg; sim=10)))
    @test occursin(o["err_re"], msg(() -> vif(fg; reestimate=true)))
end

@testset "factor() in the 'random' formula" begin
    o = G3OUT["factor"]
    f1 = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ factor(arm) | factor(study)", struct_="CS", data=G3D))
    f2 = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ 1 | factor(study)/id", data=G3D))
    f3 = g3q(() -> rma_mv(G3D.yi, G3D.vi; mods="~ x1", random="~ 1 | as.factor(study)/id", data=G3D))
    @test g3fit(f1, o["f1"]; rtol=1e-5) && g3fit(f2, o["f2"]; rtol=1e-5) && g3fit(f3, o["f0"]; rtol=1e-5)
    @test f2.s_names == String.(o["s_names"])
    @test f1.g_names == String.(o["g_names"])
    for (f, oo) in ((f1, o["r1"]), (f2, o["r2"]))
        r = g3q(() -> ranef(f))
        @test sort(String.(collect(propertynames(r)))) == sort(collect(keys(oo)))
        for (nm, oc) in oo
            c = getproperty(r, Symbol(nm))
            @test c.rownames == String.(oc["names"])
            @test g3eq(c.intrcpt, oc["intrcpt"]; rtol=1e-5, atol=1e-7) && g3eq(c.se, oc["se"]; rtol=1e-5, atol=1e-7)
        end
    end
    @test_throws NotImplementedInPort rma_mv(G3D.yi, G3D.vi; random="~ 1 | interaction(study,arm)", data=G3D)
end
