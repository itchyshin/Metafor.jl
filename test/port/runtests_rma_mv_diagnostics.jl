# SPDX-License-Identifier: GPL-2.0-only
# Oracle test for the rma.mv diagnostics that need what the fit was made from: ranef (R argument, GEN/GDIAG,
# spatial, CAR, two '~ inner | outer' terms), cooks.distance / dfbetas (same models), predict (two '~ inner | outer'
# terms, newvi, pi_type "riley" / "t" / "tN") and vif (reestimate for rma.mv, sim with reestimate).
# Golden values: test/port/oracle_tr/rma_mv_diagnostics_oracle.jl, written by make_rma_mv_diagnostics.R beside it
# (metafor 5.3-4, simulated data). Fits whose variance components are fixed at R's estimates ("pinned") are compared
# at 1e-7 relative; fits that re-estimate the variance components are measured (GAP_CEIL).
# Run: julia --project=. test/port/runtests_rma_mv_diagnostics.jl

using Test, Logging, LinearAlgebra
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
using .Metafor: rcall
const SubMod = Metafor.InfluenceFamily
include(joinpath(@__DIR__, "oracle_tr", "rma_mv_diagnostics_oracle.jl"))
const O = ORACLE

const RTOL = 1e-7; const ATOL = 1e-9; const GAP_CEIL = 1e-6
const GAPS = Dict{String,Float64}()

const DT = O["data"]
const D = NamedTuple{Tuple(Symbol.(keys(DT)))}(Tuple(values(DT)))
const LET = String.(split("abcdef", ""))
const RM = O["Rm"]

quiet(f) = with_logger(f, NullLogger())
function close_(got, exp, what; tol=RTOL)
    g = Float64.(vec(collect(got))); e = Float64.(vec(collect(exp)))
    @test length(g) == length(e)
    length(g) == length(e) || (println("  shape ", what, " ", length(g), " vs ", length(e)); return)
    @test isnan.(g) == isnan.(e)
    ok = .!isnan.(e)
    bad = abs.(g[ok] .- e[ok]) .> ATOL .+ tol .* abs.(e[ok])
    any(bad) && println("  FAIL ", what, " max rel ", maximum(abs.(g[ok] .- e[ok]) ./ max.(abs.(e[ok]), 1e-300)))
    @test !any(bad)
end
function measured(got, exp, what)
    g = Float64.(vec(collect(got))); e = Float64.(vec(collect(exp)))
    ok = .!isnan.(e)
    gap = maximum(abs.(g[ok] .- e[ok]) ./ max.(abs.(e[ok]), 1e-10)); GAPS[what] = gap
    @test gap < GAP_CEIL
end

fitmv(; kw...) = quiet(() -> rma_mv(D.yi, D.vi; data=D, kw...))
chk_frame(g, e, what) = (@test g.rownames == String.(e["rownames"]);
                         for (c, rc) in ((:intrcpt, "intrcpt"), (:se, "se"), (:pi_lb, "pi_lb"), (:pi_ub, "pi_ub"))
                             close_(getproperty(g, c), e[rc], "$what $c")
                         end)
chk_cd(f, key, cluster, re; tol=nothing) = begin
    got = cooks_distance(f; cluster=cluster, reestimate=re)
    tol === nothing ? close_(got, O[key]["val"], "cooks $key") : measured(got, O[key]["val"], "cooks $key")
end

@testset "A: R argument" begin
    A = O["A"]
    fA = fitmv(mods="~ x1", random=["~ 1 | species", "~ 1 | study"], R=Dict("species" => (LET, RM)))
    @test fA.withR
    close_(fA.sigma2, A["vc"]["sigma2"], "A sigma2"; tol=1e-6)
    fAp = fitmv(mods="~ x1", random=["~ 1 | species", "~ 1 | study"], R=Dict("species" => (LET, RM)), sigma2=A["vc"]["sigma2"])
    r = ranef(fAp)
    @test collect(keys(r)) == [:species, :study]
    chk_frame(r[:species], A["ranef"]["species"], "A species")
    chk_frame(r[:study], A["ranef"]["study"], "A study")
    rv = ranef(fAp; vcov=true)
    close_(rv.vcov[:species], A["vcov_species"], "A vcov species")
    close_(cooks_distance(fAp; cluster=D.study, reestimate=false), A["cook_cl"]["val"], "A cook cluster")
    close_(cooks_distance(fAp; reestimate=false), A["cook_row"]["val"], "A cook row")
    db = dfbetas(fAp; cluster=D.study, reestimate=false)
    close_(db["intrcpt"], A["dfb_cl"]["val"][:, 1], "A dfbetas intrcpt")
    close_(db["x1"], A["dfb_cl"]["val"][:, 2], "A dfbetas x1")
    measured(cooks_distance(fA; cluster=D.study, reestimate=true), A["cook_re"]["val"], "A cook reestimate")
    # the InfluenceFamily wrapper reads R from the recorded call as well
    w = quiet(() -> SubMod.rma_mv_with_data(D.yi, D.vi; data=D, mods="~ x1", random=["~ 1 | species", "~ 1 | study"],
                                            R=Dict("species" => (LET, RM)), sigma2=A["vc"]["sigma2"]))
    close_(cooks_distance(w; cluster=D.study, reestimate=false), A["cook_cl"]["val"], "A cook wrapper")
end

@testset "B: GEN and GDIAG" begin
    B = O["B"]
    fB = fitmv(mods="~ x1", random="~ x1 | study", struct_="GEN")
    fBp = fitmv(mods="~ x1", random="~ x1 | study", struct_="GEN", tau2=B["vc"]["tau2"], rho=B["vc"]["rho"])
    r = ranef(fBp)
    @test r isa RArray && String.(r.dimnames[1]) == String.(B["rn"]) && String.(r.dimnames[2]) == String.(B["cn"])
    close_(r.data, B["ranef"], "B ranef")
    close_(cooks_distance(fBp; cluster=D.study, reestimate=false), B["cook"]["val"], "B cook")
    db = dfbetas(fBp; cluster=D.study, reestimate=false)
    close_(db["x1"], B["dfb"]["val"][:, 2], "B dfbetas x1")
    p = predict(fBp)
    close_(p.pred, B["pred"]["pred"], "B pred"); close_(p.se, B["pred"]["se"], "B se")
    measured(cooks_distance(fB; cluster=D.study, reestimate=true), B["cook_re"]["val"], "B cook reestimate")
    B2 = O["B2"]
    fB2p = fitmv(mods="~ x1", random="~ x1 || study", struct_="GEN", tau2=B2["vc"]["tau2"])
    r2 = ranef(fB2p)
    @test r2 isa RArray && String.(r2.dimnames[1]) == String.(B2["rn"]) && String.(r2.dimnames[2]) == String.(B2["cn"])
    close_(r2.data, B2["ranef"], "B2 ranef")
    close_(cooks_distance(fB2p; cluster=D.study, reestimate=false), B2["cook"]["val"], "B2 cook")
end

@testset "C: spatial SPEXP" begin
    C = O["C"]
    fC = fitmv(mods="~ x1", random="~ lon + lat | region", struct_="SPEXP")
    fCp = fitmv(mods="~ x1", random="~ lon + lat | region", struct_="SPEXP", tau2=C["vc"]["tau2"], rho=C["vc"]["rho"])
    r = ranef(fCp; vcov=true)
    nm = String(first(keys(r.pred)))
    @test nm == "~lon + lat | region"
    chk_frame(r.pred[Symbol(nm)], C["ranef"][nm], "C ranef")
    close_(r.vcov[Symbol(nm)], C["vcov"], "C vcov")
    close_(cooks_distance(fCp; cluster=D.study, reestimate=false), C["cook"]["val"], "C cook")
    db = dfbetas(fCp; cluster=D.study, reestimate=false)
    close_(db["x1"], C["dfb"]["val"][:, 2], "C dfbetas x1")
    measured(cooks_distance(fC; cluster=D.study, reestimate=true), C["cook_re"]["val"], "C cook reestimate")
end

@testset "D: CAR" begin
    Dd = O["D"]
    fDp = fitmv(mods="~ x1", random="~ tm | study", struct_="CAR", tau2=0.04, rho=0.6)
    r = ranef(fDp)
    nm = String(first(keys(r)))
    chk_frame(r[Symbol(nm)], Dd["ranef"][nm], "D ranef")
    close_(cooks_distance(fDp; cluster=D.study, reestimate=false), Dd["cook"]["val"], "D cook")
    db = dfbetas(fDp; cluster=D.study, reestimate=false)
    close_(db["x1"], Dd["dfb"]["val"][:, 2], "D dfbetas x1")
end

const GHKW = (mods="~ x1", random=["~ outcome | study", "~ outcome | region"], struct_=["CS", "ID"])
@testset "E: two '~ inner | outer' terms" begin
    E = O["E"]
    fE = fitmv(; GHKW...)
    fEp = fitmv(; GHKW..., tau2=E["vc"]["tau2"], rho=E["vc"]["rho"], gamma2=E["vc"]["gamma2"])
    r = ranef(fEp)
    for nm in keys(E["ranef"])
        chk_frame(r[Symbol(nm)], E["ranef"][nm], "E ranef $nm")
    end
    close_(cooks_distance(fEp; cluster=D.study, reestimate=false), E["cook"]["val"], "E cook")
    db = dfbetas(fEp; cluster=D.study, reestimate=false)
    close_(db["x1"], E["dfb"]["val"][:, 2], "E dfbetas x1")
    measured(cooks_distance(fE; cluster=D.study, reestimate=true), E["cook_re"]["val"], "E cook reestimate")
    p = predict(fEp)
    for (a, b) in ((:pred, "pred"), (:se, "se"), (:ci_lb, "ci_lb"), (:ci_ub, "ci_ub"), (:pi_lb, "pi_lb"), (:pi_ub, "pi_ub"))
        close_(getproperty(p, a), E["pred"][b], "E predict $b")
    end
    p2 = predict(fEp; newmods=[-1.0, 0.0, 0.5], newvi=[0, 0.02, 0.05])
    close_(p2.pred, E["pred_new"]["pred"], "E newmods pred"); close_(p2.pi_lb, E["pred_new"]["pi_lb"], "E newmods pi_lb")
    close_(p2.pi_ub, E["pred_new"]["pi_ub"], "E newmods pi_ub")
    close_(p2.pi_se, E["pred_new"]["pi_se"], "E newmods pi_se")
    @test_throws ArgumentError predict(fEp; newmods=[-1.0, 0.0], newvi=[0, 0.02, 0.05])
end

@testset "F: multiple tau2 and gamma2 values" begin
    F = O["F"]
    kw = (random=["~ outcome | study", "~ outcome | region"], struct_=["HCS", "HCS"])
    fFp = fitmv(; kw..., tau2=F["vc"]["tau2"], rho=F["vc"]["rho"], gamma2=F["vc"]["gamma2"], phi=F["vc"]["phi"])
    p = predict(fFp)
    close_(p.pred, F["pred"]["pred"], "F pred"); close_(p.se, F["pred"]["se"], "F se")
    close_(p.pi_lb, F["pred"]["pi_lb"], "F pi_lb"); close_(p.pi_ub, F["pred"]["pi_ub"], "F pi_ub")
    @test p.tau2_level == String.(F["pred"]["t2"]) && p.gamma2_level == String.(F["pred"]["g2"])
    p2 = predict(fFp; tau2_levels=["o1", "o3"], gamma2_levels=["o2", "o2"])
    close_(p2.pi_lb, F["pred2"]["pi_lb"], "F2 pi_lb"); close_(p2.pi_ub, F["pred2"]["pi_ub"], "F2 pi_ub")
    @test p2.tau2_level == String.(F["pred2"]["t2"]) && p2.gamma2_level == String.(F["pred2"]["g2"])
    @test_throws ArgumentError predict(fFp; tau2_levels=["o1"])
    @test_throws ArgumentError predict(fFp; tau2_levels=["o1", "o3"], gamma2_levels=["o2"])
end

@testset "G: pi_type variants" begin
    G = O["G"]
    fGp = fitmv(mods="~ x1", random=["~ 1 | species", "~ 1 | study"], test="t", dfs="contain", sigma2=G["vc"]["sigma2"])
    for pt in ("riley", "t", "t7", "simple", "default")
        p = predict(fGp; newmods=[-1.0, 0.0, 1.0], pi_type=pt, newvi=0.01)
        e = G[pt]
        close_(p.pred, e["pred"], "G $pt pred"); close_(p.pi_lb, e["pi_lb"], "G $pt pi_lb"); close_(p.pi_ub, e["pi_ub"], "G $pt pi_ub")
        close_(p.pi_se, e["pi_se"], "G $pt pi_se")
        isempty(e["pi_ddf"]) || close_(p.pi_ddf, e["pi_ddf"], "G $pt pi_ddf")
    end
    fG0p = fitmv(random=["~ 1 | species", "~ 1 | study"], sigma2=G["vc0"]["sigma2"])
    for pt in ("riley", "t3")
        p = predict(fG0p; pi_type=pt)
        close_(p.pi_lb, G["z_" * pt]["pi_lb"], "G z $pt pi_lb"); close_(p.pi_ub, G["z_" * pt]["pi_ub"], "G z $pt pi_ub")
        close_(p.pi_ddf, G["z_" * pt]["pi_ddf"], "G z $pt pi_ddf")
    end
    @test_throws ArgumentError predict(fG0p; pi_type="bogus")
end

@testset "H: vif" begin
    H = O["H"]
    fH = fitmv(mods="~ x1 + x2", random="~ 1 | study")
    fHp = fitmv(mods="~ x1 + x2", random="~ 1 | study", sigma2=H["vc"]["sigma2"])
    close_(vif(fHp).vifs, H["vif"], "H vif")
    close_(vif(fHp; reestimate=true).vifs, H["vif_re"], "H vif reestimate")
    measured(vif(fH; reestimate=true).vifs, H["vif_re_est"], "H vif reestimate (variance estimated)")
    s = vif(fHp; sim=15, seed=42)
    @test s.simtype == "data"
    close_(s.sim, H["sim"], "H sim"); close_(s.prop, H["prop"], "H prop")
    s2 = vif(fHp; sim=10, seed=7, reestimate=true)
    close_(s2.sim, H["sim_re"], "H sim reestimate"); close_(s2.prop, H["prop_re"], "H prop reestimate")
    fU = quiet(() -> rma_uni(D.yi, D.vi; data=D, mods="~ x1 + x2"))
    s3 = vif(fU; sim=10, seed=3, reestimate=true)
    close_(s3.vifs, H["uni_vif_re"], "uni vif"; tol=1e-6)
    measured(s3.sim, H["uni_sim_re"], "uni sim reestimate")
end

println("measured gaps (relative): ", Dict(k => round(v; sigdigits=2) for (k, v) in GAPS))
