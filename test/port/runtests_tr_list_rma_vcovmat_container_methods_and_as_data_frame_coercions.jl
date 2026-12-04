# SPDX-License-Identifier: GPL-2.0-only
# list.rma / vcovmat container methods and as.data.frame coercions (src/port/tr_list_rma_vcovmat_container_methods_and_as_data_frame_coercions.jl) against the
# R 5.3-4 oracle test/port/oracle_tr/list_rma_vcovmat_container_methods_and_as_data_frame_coercions.json
# (generator make_list_rma_vcovmat_container_methods_and_as_data_frame_coercions.R beside it; simulated data only).
# Tolerance 1e-8 relative (atol 1e-12), except values from R's iterative rma.ls fit (rtol 1e-5: R's own alpha moves
# ~5e-7 relative when rel.tol is tightened) and its profile-likelihood CI bounds (rtol 1e-4: uniroot tol eps^0.25).
# Index arguments are Julia's (1-based); the R call each case mirrors is in the oracle script.
# Run: julia --project=test/port test/port/runtests_tr_list_rma_vcovmat_container_methods_and_as_data_frame_coercions.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :subset_list_rma) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_list_rma_vcovmat_container_methods_and_as_data_frame_coercions.jl"))

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "list_rma_vcovmat_container_methods_and_as_data_frame_coercions.json"))
const OUT = O["outputs"]
quiet(f) = with_logger(f, NullLogger())
L(v) = v isa AbstractVector ? v : [v]
numv(v) = Float64[a === nothing ? NaN : Float64(a) for a in L(v)]
close(g, e; rt=1e-8) = (g = vec(Float64.(collect(g))); e = numv(e); length(g) == length(e) && all(isapprox.(g, e; rtol=rt, atol=1e-12, nans=true)))
rowsflat(e) = reduce(vcat, [numv(r) for r in L(e["rows"])])

const DI = O["inputs"]["dat"]
const D = (yi=numv(DI["yi"]), vi=numv(DI["vi"]), x1=numv(DI["x1"]), x2=numv(DI["x2"]), z1=numv(DI["z1"]), slab=String.(DI["slab"]))
fitm(; kw...) = quiet(() -> MP.rma_uni(D.yi, D.vi; data=D, slab=D.slab, kw...))
const res = fitm(mods="~ x1 + x2")
const resk = fitm(mods="~ x1 + x2", test="knha")
const res0 = fitm()
const resFE = fitm(mods="~ x1", method="FE")
const resFE2 = fitm(mods="~ x1 + x2", method="FE")
const resML = fitm(mods="~ x1 + x2", method="ML")
const resML1 = fitm(mods="~ x1", method="ML")
const resls = fitm(mods="~ x1", scale="~ z1 + x2")
const resls1 = fitm(mods="~ x1", scale="~ z1")
# PredictRma keeps its extra fields in _PRED_EXTRA, a WeakKeyDict keyed by the (isequal) pred vector, so predict(res)
# and predict(res; addx=true) share one entry: convert each result to its list.rma layout as soon as it is made.
const pr = MP._as_rmalist(MP.predict(res))
const prt = MP._as_rmalist(MP.predict(res; transf=exp))
const prx = MP._as_rmalist(MP.predict(res; addx=true))
const prfe = MP._as_rmalist(MP.predict(resFE))
const rs = MP._as_rmalist(MP.rstandard(res))
const bl = MP.blup(res0)

function chk_list(g, key; rt=1e-8)
    e = OUT[key]
    (g === nothing || e === nothing) && return g === nothing && e === nothing
    nt = getfield(g, :nt)
    for (nm, ev) in e["columns"]
        k = Symbol(replace(nm, "." => "_"))
        haskey(nt, k) || return false
        ok = ev isa AbstractDict ? close(permutedims(Matrix(parent(nt[k])))[:], rowsflat(ev); rt=rt) : close(nt[k], ev; rt=rt)
        ok || (println("  column ", nm); return false)
    end
    String.(nt.slab) == L(e["slab"]) || return false
    pos = findfirst(==("slab"), e["names"])
    return [MP._rcolname(k) for k in MP._cols_before_slab(nt)] == e["names"][1:pos-1]
end

function chk_mat(g, key; rt=1e-8)
    e = OUT[key]
    if get(e, "vector", false)
        g isa Number && return close([g], e["values"]; rt=rt)
        vals = g isa MP.NamedVec ? g.values : g
        ok = close(vals, e["values"]; rt=rt)
        e["names"] === nothing || (ok &= g.names == L(e["names"]))
        return ok
    end
    collect(size(g)) == L(e["dim"]) || (println("  dim ", size(g)); return false)
    close(permutedims(Matrix(parent(g)))[:], rowsflat(e); rt=rt) || (println("  values"); return false)
    e["rownames"] === nothing || String.(g.dimnames[1]) == L(e["rownames"]) || (println("  rownames"); return false)
    e["colnames"] === nothing || String.(g.dimnames[2]) == L(e["colnames"]) || (println("  colnames ", g.dimnames[2]); return false)
    return ("vcovmat" in L(e["class"])) == g.vcovmat
end

function chk_frame(g, key; rt=1e-8)
    e = OUT[key]
    haskey(e, "dim") && return chk_mat(g, key; rt=rt)
    g.names == L(e["names"]) || (println("  names ", g.names); return false)
    g.rownames == L(e["rownames"]) || (println("  rownames ", g.rownames); return false)
    for nm in L(e["names"])
        ev = e["columns"][nm]
        ok = L(ev)[1] isa AbstractString ? String.(g[nm]) == L(ev) : close(g[nm], ev; rt=rt)
        ok || (println("  column ", nm); return false)
    end
    return true
end

txt(s, key) = s == OUT[key] * "\n"
const Xh = [1 0.5 1; 1 -1 0.5; 1 0 0]
const vo = MP.vcov_mat(res; type="obs")
const vf = MP.vcov_mat(res; type="fitted")
const vr = MP.vcov_mat(res; type="resid")
const lci = quiet(() -> MP.confint(resls))
const ITER = 1e-5

@testset "list.rma / vcovmat / as.data.frame vs R 5.3-4" begin
    @testset "list.rma" begin
        @test chk_list(pr, "pred")
        @test chk_list(MP.subset_list_rma(pr, [2, 4, 5]), "pred_sub_int")
        @test chk_list(MP.subset_list_rma(pr, 2:9), "pred_sub_neg")
        @test chk_list(MP.subset_list_rma(pr, p -> p.pred .> 0.3), "pred_sub_lgl")
        @test chk_list(MP.subset_list_rma(pr, [7, 3]), "pred_sub_rev")
        @test (MP.subset_list_rma(pr, [1, 20]) === nothing) == OUT["pred_sub_oob"]
        @test (MP.subset_list_rma(pr, Int[]) === nothing) == OUT["pred_sub_empty"]
        @test chk_list(MP.subset_list_rma(pr), "pred_sub_missing")
        @test chk_list(MP.head_list_rma(pr), "pred_head")
        @test chk_list(MP.head_list_rma(pr, 3), "pred_head3")
        @test chk_list(MP.head_list_rma(pr, -7), "pred_headneg")
        @test (MP.head_list_rma(pr, 0) === nothing) == OUT["pred_head0"]
        @test chk_list(MP.head_list_rma(pr, 20), "pred_head20")
        @test chk_list(MP.tail_list_rma(pr), "pred_tail")
        @test chk_list(MP.tail_list_rma(pr, 3), "pred_tail3")
        @test chk_list(MP.tail_list_rma(pr, -8), "pred_tailneg")
        # GAP (print_rma.jl, not this file): _print_listrma prints cr.lb/cr.ub of an RmaList; R's print.list.rma drops them
        @test_broken txt(MP.rtext(MP.tail_list_rma(pr, 3)), "pred_tail_print")
        pr2 = MP.set_list_rma(pr, "foo", collect(1:10) .* 1.5)
        @test chk_list(pr2, "pred_set_new")
        @test chk_frame(MP.as_data_frame_list_rma(pr2), "pred_set_new_df")
        @test chk_list(MP.set_list_rma(pr, "se", pr.se .* 2), "pred_set_old")
        pr4 = MP.set_list_rma(pr, "method", "ML")
        @test [MP._rcolname(k) for k in keys(pr4)] == OUT["pred_set_meta"]["names"] && pr4.method == "ML"
        @test chk_frame(MP.as_data_frame_list_rma(pr), "pred_df")
        @test chk_mat(MP.as_matrix_list_rma(pr), "pred_mat")
        @test chk_frame(MP.as_data_frame_list_rma(prt), "predt_df")
        @test chk_mat(MP.as_matrix_list_rma(prt), "predt_mat")
        @test chk_list(MP.subset_list_rma(prt, 2:3), "predt_sub")
        @test chk_frame(MP.as_data_frame_list_rma(prx), "predx_df")
        @test chk_mat(MP.as_matrix_list_rma(prx), "predx_mat")
        @test chk_list(MP.subset_list_rma(prx, [1, 3]), "predx_sub")
        @test chk_frame(MP.as_data_frame_list_rma(prfe), "predfe_df")
        @test chk_mat(MP.as_matrix_list_rma(prfe), "predfe_mat")
        @test chk_list(rs, "rs")
        @test chk_list(MP.subset_list_rma(rs, [2, 9]), "rs_sub")
        @test chk_frame(MP.as_data_frame_list_rma(rs), "rs_df")
        @test chk_mat(MP.as_matrix_list_rma(rs), "rs_mat")
        @test chk_frame(MP.as_data_frame_list_rma(bl), "blup_df")
        @test chk_list(MP.tail_list_rma(bl, 2), "blup_tail")
    end
    @testset "vcovmat" begin
        @test chk_mat(vo, "vobs")
        @test chk_mat(MP.subset_vcovmat(vo, 1:3, 1:3), "vobs_sub")
        @test chk_mat(MP.subset_vcovmat(vo, [2, 5]), "vobs_sub_rows")
        @test chk_mat(MP.subset_vcovmat(vo, 1), "vobs_row")
        @test chk_mat(MP.subset_vcovmat(vo, 2, 2), "vobs_scalar")
        @test chk_mat(MP.subset_vcovmat(vo, 1, 1:3; drop=false), "vobs_drop")
        @test txt(MP.format_vcovmat(MP.subset_vcovmat(vo, 1:3, 1:3)), "vobs_print")
        @test chk_mat(MP.subset_vcovmat(vf, [1, 4], [1, 4]), "vfit_sub")
        @test chk_mat(MP.subset_vcovmat(vr, 2:4, 2:4), "vres_sub")
    end
    @testset "anova -> data frame" begin
        @test chk_frame(MP.as_data_frame_anova(MP.anova(res)), "an_btt")
        @test chk_frame(MP.as_data_frame_anova(MP.anova(res; btt=3)), "an_btt2")
        @test chk_frame(MP.as_data_frame_anova(MP.anova(resk)), "an_btt_knha")
        @test chk_frame(MP.as_data_frame_anova(MP.anova(res; X=Xh)), "an_Xb")
        @test chk_frame(MP.as_data_frame_anova(MP.anova(resk; X=Xh)), "an_Xb_knha")
        @test chk_frame(MP.as_data_frame_anova(MP.anova(resML, resML1)), "an_lrt")
        @test chk_frame(MP.as_data_frame_anova(MP.anova(resFE2, resFE)), "an_lrt_fe")
        @test chk_frame(MP.as_data_frame_anova(MP.anova(resls; att=[2, 3])), "an_att"; rt=ITER)
        @test chk_frame(MP.as_data_frame_anova(MP.anova(resls; Z=[0 1 0; 0 0 1])), "an_Za"; rt=ITER)
        # LRT of two location-scale models (R: anova.rma with two rma.ls fits)
        @test chk_frame(MP.as_data_frame_anova(quiet(() -> MP.anova(resls, resls1))), "an_lrt_ls"; rt=ITER)
    end
    @testset "list.anova.rma" begin
        la = MP.anova_list(res; btt=[[2], [3], [2, 3]])
        @test la.specs == OUT["la_names"]
        @test chk_frame(MP.as_data_frame_list_anova(la), "la_df")
        @test txt(MP.format_list_anova(la), "la_print")
        @test txt(MP.format_list_anova(la; digits=2), "la_print_d2")
        lah = MP.anova_list(res; btt=[[2], [3]], adjust="holm")
        @test chk_frame(MP.as_data_frame_list_anova(lah), "lah_df")
        @test txt(MP.format_list_anova(lah), "lah_print")
        lak = MP.anova_list(resk; btt=[[2], [3], [2, 3]])
        @test chk_frame(MP.as_data_frame_list_anova(lak), "lak_df")
        @test txt(MP.format_list_anova(lak), "lak_print")
        las = MP.anova_list(res; btt=["x1", "x2"])
        @test las.specs == OUT["las_names"]
        @test chk_frame(MP.as_data_frame_list_anova(las), "las_df")
        @test txt(MP.format_list_anova(las), "las_print")
        laa = MP.anova_list(resls; att=[[2], [3]])
        @test chk_frame(MP.as_data_frame_list_anova(laa), "laa_df"; rt=ITER)
        @test txt(MP.format_list_anova(laa), "laa_print")
    end
    @testset "confint -> data frame" begin
        ci = quiet(() -> MP.confint(res)); cif = quiet(() -> MP.confint(res; fixed=true))
        @test chk_frame(MP.as_data_frame_confint(ci), "ci_df")
        @test chk_frame(MP.as_data_frame_confint(cif), "cif_df")
        @test chk_frame(MP.as_data_frame_confint(cif; random=false), "cif_df_fixedonly")
        @test chk_frame(MP.as_data_frame_confint(cif; fixed=false), "cif_df_randomonly")
        @test chk_frame(MP.as_data_frame_confint(MP.confint(res; fixed=true, random=false)), "cifo_df")
        @test chk_frame(MP.as_data_frame_confint(MP.confint(resFE; fixed=true, random=false)), "cife_df")
        # confint for rma.ls: the profile-likelihood bounds agree with R since the refits use R's nlminb (PORT routine
        # DRMNF); before that, the bound alpha.2 ci.ub was 3.3769 against R's 4.1793 and the two R comparisons were broken.
        lt = MP.as_data_frame_list_confint(lci)
        comp = [getfield(lci, :nt)[k] for k in keys(getfield(lci, :nt)) if k !== :digits]
        @test parent(lt) == reduce(vcat, [c.random for c in comp]) && size(lt) == Tuple(OUT["lci_df"]["dim"])
        @test String.(lt.dimnames[1]) == OUT["lci_df"]["rownames"] && String.(lt.dimnames[2]) == OUT["lci_df"]["colnames"]
        @test chk_frame(lt, "lci_df"; rt=1e-4)
        @test txt(MP.rtext(lci), "lci_print")
    end
    @testset "vif -> data frame" begin
        @test chk_frame(MP.as_data_frame_vif(MP.vif(res)), "vif_df")
        @test chk_frame(MP.as_data_frame_vif(MP.vif(res; btt=[[2], [3]])), "vif_btt_df")
        @test chk_frame(MP.as_data_frame_vif(MP.vif(res; btt=["x1", "x2"])), "vif_bttc_df")
        v = MP.as_data_frame_vif(MP.vif(resls))
        @test chk_frame(v["beta"], "vif_ls_beta"; rt=ITER)
        @test chk_frame(v["alpha"], "vif_ls_alpha"; rt=ITER)
    end
end
