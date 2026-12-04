# SPDX-License-Identifier: GPL-2.0-only
# Oracle test for ranef / weights / residuals / anova / cooks.distance / dfbetas on rma.mv fits.
# Golden values: test/port/oracle_tr/Other_rma_mv_extractor_diagnostic_methods.json, written by
# make_Other_rma_mv_extractor_diagnostic_methods.R beside it (metafor 5.3-4, simulated data).
# Tolerance 1e-8 relative (atol 1e-10). Closed-form methods run on "pinned" fits whose variance components are
# fixed at R's estimates (removes the iterative part). Model comparisons use the port's own REML/ML fits
# (FIT_TOL); cooks.distance / dfbetas / rstudent rest on leave-one-out refits and are measured (GAP_CEIL).
# Run: julia --project=test/port test/port/runtests_tr_other_rma_mv_extractor_diagnostic_methods.jl

using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
isdefined(Metafor, :_TR_TTESTS) || Base.include(Metafor, joinpath(@__DIR__, "..", "..", "src", "port", "tr_other_rma_mv_extractor_diagnostic_methods.jl"))
const SubMod = Metafor.InfluenceFamily

const J = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "Other_rma_mv_extractor_diagnostic_methods.json"))
const RTOL = 1e-8; const ATOL = 1e-10; const FIT_TOL = 1e-6; const GAP_CEIL = 1e-3
const GAPS = Dict{String,Float64}()

fv(v) = Float64[z === nothing ? NaN : float(z) for z in (v isa AbstractVector ? v : [v])]
const D1 = Dict{Symbol,Any}(:study => String.(J["data"]["d1"]["study"]), (Symbol(k) => fv(J["data"]["d1"][k]) for k in ("esid", "xi", "vi", "yi", "wt"))...)
const D2 = Dict{Symbol,Any}((Symbol(k) => String.(J["data"]["d2"][k]) for k in ("study", "outcome", "region"))...,
                            (Symbol(k) => fv(J["data"]["d2"][k]) for k in ("vi", "yi"))...)
const V2 = reshape(fv(J["data"]["V2"]["data"]), J["data"]["V2"]["dim"]...)

const CALLS = Dict(
    "fit1" => (D1, Dict{Symbol,Any}(:mods => "~ xi", :random => "~ 1 | study/esid")),
    "fit0" => (D1, Dict{Symbol,Any}(:random => "~ 1 | study/esid")),
    "fit1ml" => (D1, Dict{Symbol,Any}(:mods => "~ xi", :random => "~ 1 | study/esid", :method => "ML")),
    "fit0ml" => (D1, Dict{Symbol,Any}(:random => "~ 1 | study/esid", :method => "ML")),
    "fit1t" => (D1, Dict{Symbol,Any}(:mods => "~ xi", :random => "~ 1 | study/esid", :test => "t", :dfs => "contain")),
    "fitW" => (D1, Dict{Symbol,Any}(:mods => "~ xi", :random => "~ 1 | study/esid", :W => D1[:wt])),
    "fitG" => (D2, Dict{Symbol,Any}(:mods => "~ outcome - 1", :random => "~ outcome | study", :struct_ => "UN")),
    "fitGcs" => (D2, Dict{Symbol,Any}(:mods => "~ outcome - 1", :random => "~ outcome | study", :struct_ => "CS", :test => "t")),
    "fitGH" => (D2, Dict{Symbol,Any}(:mods => "~ outcome - 1", :random => ["~ outcome | study", "~ outcome | region"], :struct_ => ["CS", "ID"])),
    "fitSG" => (D2, Dict{Symbol,Any}(:mods => "~ outcome - 1", :random => ["~ 1 | region", "~ outcome | study"], :struct_ => "CS")),
)

function fitw4(name; pin=false)
    d, kw = CALLS[name]
    kw = copy(kw)
    V = d === D1 ? D1[:vi] : V2
    if pin      # fix every variance component at R's estimate (closed-form checks)
        f0 = fitw4(name).fit
        r = J["fits"][name]
        for (c, s, w) in (("sigma2", :sigma2, f0.withS), ("tau2", :tau2, f0.withG), ("rho", :rho, f0.withG),
                          ("gamma2", :gamma2, f0.withH), ("phi", :phi, f0.withH))
            w && (kw[s] = fv(r[c]))
        end
    end
    with_logger(NullLogger()) do
        SubMod.rma_mv_with_data(d[:yi], V; data=d, kw...)
    end
end

const FITS = Dict(n => fitw4(n) for n in keys(CALLS))
const PIN = Dict(n => fitw4(n; pin=true) for n in keys(CALLS))

function close_(got, exp, tol, what)
    g = Float64[z for z in vec(collect(got))]; e = fv(exp)
    @test length(g) == length(e)
    length(g) == length(e) || (println("  shape ", what); return)
    @test isnan.(g) == isnan.(e)
    ok = .!isnan.(e)
    bad = abs.(g[ok] .- e[ok]) .> ATOL .+ tol .* abs.(e[ok])
    any(bad) && println("  FAIL ", what, " max rel ", maximum(abs.(g[ok] .- e[ok]) ./ max.(abs.(e[ok]), 1e-300)))
    @test !any(bad)
end
relgap(got, exp) = (g = Float64.(vec(collect(got))); e = fv(exp); ok = .!isnan.(e); maximum(abs.(g[ok] .- e[ok]) ./ max.(abs.(e[ok]), 1e-10)))
function measured(got, exp, what)
    gap = relgap(got, exp); GAPS[what] = gap
    @test gap < GAP_CEIL
end
asvec(x) = x isa AbstractVector ? x : [x]

function chk_ranef(got, exp, what; tol=RTOL)
    preds = haskey(got, :vcov) ? got.pred : got
    names = String.(asvec(exp["names"]))
    ep = exp["pred"] isa AbstractDict ? [exp["pred"][n] for n in names] : exp["pred"]
    @test [String(k) for k in keys(preds)] == names
    for (nm, e) in zip(names, ep)
        g = preds[Symbol(nm)]
        @test g.rownames == String.(asvec(e["rownames"]))
        for (c, rc) in ((:intrcpt, "intrcpt"), (:se, "se"), (:pi_lb, "pi.lb"), (:pi_ub, "pi.ub"))
            if haskey(e, rc)
                close_(getproperty(g, c), e[rc], tol, "$what $nm $c")
            else
                @test !haskey(g, c)
            end
        end
    end
    if haskey(exp, "vcov")
        ev = exp["vcov"] isa AbstractDict ? [exp["vcov"][n] for n in names] : exp["vcov"]
        for (nm, e) in zip(names, ev)
            close_(got.vcov[Symbol(nm)], e["data"], tol, "$what vcov $nm")
        end
    end
end

errmsg(f) = try f(); "" catch e; e isa NotImplementedInPort ? "NotImplementedInPort" : sprint(showerror, e) end

@testset "ranef.rma.mv" begin
    R = J["ranef"]
    p1 = PIN["fit1"].fit
    chk_ranef(ranef(p1), R["fit1"], "fit1")
    chk_ranef(ranef(p1; level=90), R["fit1_level90"], "level90")
    chk_ranef(ranef(p1; expand=true), R["fit1_expand"], "expand")
    chk_ranef(ranef(p1; vcov=true), R["fit1_vcov"], "vcov")
    chk_ranef(ranef(p1; transf=exp), R["fit1_transf_exp"], "transf")
    chk_ranef(ranef(PIN["fit1t"].fit), R["fit1t"], "fit1t")
    for nm in ("fitG", "fitGcs", "fitGH", "fitSG")
        chk_ranef(ranef(PIN[nm]), R[nm], nm)
    end
    chk_ranef(ranef(PIN["fitG"]; vcov=true), R["fitG_vcov"], "fitG vcov")
    @test occursin(R["fitW_error"], errmsg(() -> ranef(FITS["fitW"].fit)))
    # port limit: s.levels.f is not stored, so na.exclude after a dropped level is refused (R: fit1_naexclude)
    @test errmsg(() -> ranef(p1; na_action="na.exclude")) == "NotImplementedInPort"
    # a plain fit now reads the data of its '~ inner | outer' term from the recorded call (see rma_mv_diagnostics.jl)
    chk_ranef(ranef(PIN["fitG"].fit), R["fitG"], "fitG plain fit")
end

@testset "weights.rma.mv" begin
    R = J["weights"]
    f1 = PIN["fit1"].fit
    close_(weights(f1), R["fit1_diagonal"]["values"], RTOL, "diag")
    close_(weights(f1; type="matrix"), R["fit1_matrix"]["data"], RTOL, "matrix")
    close_(weights(f1; na_action="na.exclude"), R["fit1_naexclude"]["values"], RTOL, "naex")
    close_(weights(f1; type="matrix", na_action="na.exclude"), R["fit1_matrix_naexclude"]["data"], RTOL, "mat naex")
    @test occursin(R["fit1_nafail_error"], errmsg(() -> weights(f1; na_action="na.fail")))
    @test occursin(R["fit1_rowsum_error"], errmsg(() -> weights(f1; type="rowsum")))
    close_(weights(PIN["fit0"].fit; type="rowsum"), R["fit0_rowsum"]["values"], RTOL, "rowsum")
    close_(weights(PIN["fitW"].fit), R["fitW_diagonal"]["values"], RTOL, "W diag")
    close_(weights(PIN["fitW"].fit; type="matrix"), R["fitW_matrix"]["data"], RTOL, "W matrix")
    close_(weights(PIN["fitG"].fit), R["fitG_diagonal"]["values"], RTOL, "G diag")
    close_(weights(PIN["fitG"].fit; type="matrix"), R["fitG_matrix"]["data"], RTOL, "G matrix")
end

@testset "residuals.rma (rma.mv)" begin
    R = J["residuals"]
    for fit in ("fit1", "fitG"), tp in ("response", "pearson", "cholesky", "rstandard")
        close_(residuals(PIN[fit].fit; type=tp), R[fit][tp]["values"], RTOL, "$fit $tp")
    end
    for tp in ("response", "pearson", "cholesky")
        close_(residuals(PIN["fit1"].fit; type=tp, na_action="na.exclude"), R["fit1_naexclude"][tp]["values"], RTOL, "naex $tp")
    end
    @test occursin(R["fit1_nafail_error"], errmsg(() -> residuals(FITS["fit1"].fit; na_action="na.fail")))
    # rstudent: leave-one-out refits (InfluenceFamily.rstudent on the MvRefit)
    for fit in ("fit1", "fitG")
        measured(residuals(FITS[fit].fit; type="rstudent"), R[fit]["rstudent"]["values"], "rstudent $fit")
    end
end

gp(x, key) = getproperty(x, Symbol(replace(key, "." => "_")))
num(z) = z === missing || z === nothing ? NaN : float(z)

function chk_anova(got, exp, tol, what)
    for (key, val) in exp
        if key in ("test", "method", "type")
            @test gp(got, key) == val
        elseif key == "hyp"
            h = got.hyp
            h = h isa AbstractVector ? h : h[Symbol("1")]
            @test String.(asvec(h)) == String.(asvec(val))
        elseif key in ("fit.stats.f", "fit.stats.r")
            close_(gp(got, key), val["values"], tol, "$what $key")
        elseif val === nothing || (val isa AbstractVector && all(z -> z === nothing, val))
            g = gp(got, key)
            g = g isa Tuple ? collect(g) : g
            @test all(z -> isnan(num(z)), asvec(g))
        else
            g = gp(got, key)
            g = g isa Tuple ? collect(g) : g
            close_([num(z) for z in asvec(g)], val, tol, "$what $key")
        end
    end
end

@testset "anova.rma (rma.mv)" begin
    A = J["anova"]
    f1 = PIN["fit1"].fit; f1t = PIN["fit1t"].fit
    chk_anova(anova(f1), A["fit1_default"], RTOL, "default")
    chk_anova(anova(f1; btt=1), A["fit1_btt1"], RTOL, "btt1")
    chk_anova(anova(f1; btt=[1, 2], rhs=[0.1, 0.2]), A["fit1_btt12_rhs"], RTOL, "btt12")
    chk_anova(anova(f1; X=[1, 1]), A["fit1_X"], RTOL, "X")
    chk_anova(anova(f1; X=[1 0; 1 1; 1 2], rhs=0.1), A["fit1_Xmat_rhs"], RTOL, "Xmat")
    chk_anova(anova(f1; X=[1 1; 2 2]), A["fit1_Xmat_rankdef"], RTOL, "rankdef")
    chk_anova(anova(f1t), A["fit1t_default"], RTOL, "t default")
    chk_anova(anova(f1t; X=[1 0.5; 0 1]), A["fit1t_X"], RTOL, "t X")
    chk_anova(anova(PIN["fitG"].fit; X=[1, -1]), A["fitG_X"], RTOL, "G X")
    chk_anova(anova(PIN["fitGcs"].fit; X=[1 -1; 1 0]), A["fitGcs_X"], RTOL, "Gcs X")
    with_logger(NullLogger()) do
        chk_anova(anova(FITS["fit1ml"].fit, FITS["fit0ml"].fit), A["lrt_ml"], FIT_TOL, "lrt")
        chk_anova(anova(FITS["fit0ml"].fit, FITS["fit1ml"].fit), A["lrt_ml_swapped"], FIT_TOL, "swap")
        chk_anova(anova(FITS["fit1"].fit, FITS["fit0"].fit), A["lrt_reml_warn"], FIT_TOL, "reml")
        chk_anova(anova(FITS["fit1"].fit, FITS["fit0"].fit; refit=true), A["lrt_refit"], FIT_TOL, "refit")
        chk_anova(anova(FITS["fitG"].fit, FITS["fitGcs"].fit; df=1), A["lrt_df"], FIT_TOL, "df")
        chk_anova(anova(FITS["fitG"].fit, FITS["fitGcs"].fit), A["lrt_G"], FIT_TOL, "lrtG")
    end
    chk_anova(anova(PIN["fit1"].fit, PIN["fit0"].fit; test="Wald"), A["wald_models"], RTOL, "wald models")
    @test occursin(A["same_parms_error"], errmsg(() -> anova(FITS["fit1"].fit, FITS["fit1"].fit)))
    @test occursin(A["mismatch_error"], errmsg(() -> anova(FITS["fit1"].fit, FITS["fit0ml"].fit)))
    # SimpleLogger prefixes continuation lines with "│ ", so compare line by line
    wlog = sprint(io -> with_logger(SimpleLogger(io)) do
        anova(FITS["fit1"].fit, FITS["fit0"].fit) end)
    @test all(l -> occursin(l, wlog), split(A["lrt_reml_warning"], "\n"))
    @test occursin(A["diffdata_error"], errmsg(() -> anova(FITS["fit1"].fit, FITS["fitG"].fit)))
end

@testset "cooks.distance / dfbetas on RmaMv" begin
    C = J["cooks"]; B = J["dfbetas"]
    f1 = FITS["fit1"].fit; fG = FITS["fitG"].fit
    for (key, f, kw) in (("fit1", f1, (;)), ("fit1_cluster", f1, (cluster=D1[:study],)), ("fit1_btt2", f1, (btt=2,)),
                         ("fit1_noreest", f1, (reestimate=false,)), ("fit1_naexclude", f1, (na_action="na.exclude",)),
                         ("fitG", fG, (;)), ("fitG_cluster", fG, (cluster=D2[:study],)))
        measured(cooks_distance(f; kw...), C[key]["values"], "cooks $key")
    end
    for (key, f, kw) in (("fit1", f1, (;)), ("fit1_cluster", f1, (cluster=D1[:study],)),
                         ("fit1_noreest", f1, (reestimate=false,)), ("fitG", fG, (;)),
                         ("fitG_cluster", fG, (cluster=D2[:study],)))
        got = dfbetas(f; kw...)
        @test String.(got["rownames"]) == String.(B[key]["rownames"])
        for (col, val) in B[key]
            col == "rownames" && continue
            measured(got[col], val, "dfbetas $key $col")
        end
    end
end

println("measured gaps (relative; leave-one-out refits): ", Dict(k => round(v; sigdigits=2) for (k, v) in GAPS))
