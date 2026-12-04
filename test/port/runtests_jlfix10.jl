# SPDX-License-Identifier: GPL-2.0-only
# Findings of the independent check of JLFIX9 (planning/overnight/JLFIX9-VERIFY.md), each against fresh R 5.3-4 output:
#   1. labbe() of rma_glmm fits made with 'subset': pch, psize, col and bg take one value per row of the original data,
#      as R; labbe(psize=<vector>) with a study without an arm-level outcome stops with R's message (R defect,
#      POSSIBLE-R-ISSUES.md; the plain meaning would need R's fix first)
#   2. selmodel(subset=) with one value per row of the original data (logical with NA, positive and negative row numbers;
#      R's .chksubset messages); for a REML input, which R refits from its k studies, one value per study of the fit;
#      selmodel(pval=) with `missing`
#   3. leave1out(cluster=) of rma_mh and rma_peto fits
#   4. anova(btt=<names>): several names are one test per name (R: as.list()); also att= of a location-scale fit
#   5. confint() of a selection model: every argument it does not have gets R's warning, names in the order of the call
#   6. control with trace=nothing: nlminb() recycles the values left in its integer or real group (R fits and prints a
#      trace; with only NULLs in a group R stops); optim() and the method names mapped to it stop for trace or maxit
#      set to NULL (R's message of rma(), rma.mv() and selmodel())
# Oracle: oracle_jlfix10/oracle-jlfix10.json (make_jlfix10.R).
# Tolerance: rtol 1e-6 for closed forms and rma_mh / rma_peto, 2e-4 for rma_glmm, 1e-5 for selmodel and optimizer fits;
# text line by line; names and messages exact.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix10.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix10", "oracle-jlfix10.json"))
quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
strs(v) = String[string(s) for s in (v isa AbstractVector ? v : [v])]
errmsg(f) = try quiet(f); "NO ERROR" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
same(a, b; rtol) = length(a) == length(b) &&
    all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] == b[i] || (isfinite(a[i]) && isfinite(b[i]) && isapprox(a[i], b[i]; rtol=rtol, atol=1e-12)), eachindex(a))
lines_of(s::AbstractString) = (l = rstrip.(split(s, "\n")); a = findfirst(!isempty, l); b = findlast(!isempty, l); a === nothing ? String[] : String.(l[a:b]))
rlines(v) = lines_of(join(v isa AbstractVector ? v : [v], "\n"))
jtext(x) = lines_of(sprint(show, MIME"text/plain"(), x))
function sametext(x, r)
    a = jtext(x); b = rlines(r)
    a == b && return true
    i = findfirst(j -> j > length(a) || j > length(b) || a[j] != b[j], 1:max(length(a), length(b)))
    @info "text differs" line=i jl=get(a, i, "<none>") R=get(b, i, "<none>")
    false
end
function warns(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = with_logger(f, lg)
    return v, String[string(r.message) for r in lg.logs]
end
rk(r, k) = try r[k] catch; getproperty(r, Symbol(replace(k, "." => "_"))) end
nan2miss(v) = Union{Missing,Float64}[isnan(z) ? missing : z for z in v]
# a fixed reordering (no random numbers): odd positions reversed, then even positions
shuffle_det(v) = [reverse(v[1:2:end]); v[2:2:end]]
@test O["version"] == "5.3.4"

const D = O["data"]
col(d, n) = fl(d[n])
const BCG = (ai=col(D["bcg"], "tpos"), bi=col(D["bcg"], "tneg"), ci=col(D["bcg"], "cpos"), di=col(D["bcg"], "cneg"))
const NW = (x1i=col(D["nw"], "x1i"), t1i=col(D["nw"], "t1i"), x2i=col(D["nw"], "x2i"), t2i=col(D["nw"], "t2i"))
const MHD = (ai=col(D["mhd"], "ai"), bi=col(D["mhd"], "bi"), ci=col(D["mhd"], "ci"), di=col(D["mhd"], "di"))
const MHNA = (ai=nan2miss(col(D["mhna"], "ai")), bi=col(D["mhna"], "bi"), ci=col(D["mhna"], "ci"), di=col(D["mhna"], "di"))
const C13 = repeat(["red", "blue", "green", "orange"], 4)[1:13]
const C9 = repeat(["red", "blue", "green"], 3)
const LSUB = [false; fill(true, 11); false]

lbchk(r, o) = same(Float64.(r.x), fl(o["x"]); rtol=2e-4) && same(Float64.(r.y), fl(o["y"]); rtol=2e-4) &&
              same(Float64.(r.cex), fl(o["cex"]); rtol=2e-4) && Float64.(r.pch) == fl(o["pch"]) &&
              strs(r.col) == strs(o["col"]) && strs(r.bg) == strs(o["bg"]) && Float64.(r.ids) == fl(o["ids"]) &&
              strs(r.slab) == strs(o["slab"])

# ---------------------------------------------------------------------------------------------------------------
@testset "1. labbe() of rma_glmm subset fits; psize with a study without an outcome" begin
    L = O["labbe_glmm"]
    g_fs = quiet(() -> rma_glmm(; measure="OR", BCG..., model="UM.FS", subset=-[3, 7]))
    g_al = quiet(() -> rma_glmm(; measure="OR", BCG..., model="CM.AL", subset=LSUB))
    g_irr = quiet(() -> rma_glmm(; measure="IRR", NW..., subset=-[2, 5]))
    g_na = quiet(() -> rma_glmm(; measure="OR", MHNA...))
    cases = Dict(
        "fs_plain" => () -> labbe(g_fs; draw=false),
        "fs_vec" => () -> labbe(g_fs; pch=1:13, col=C13, bg=reverse(C13), draw=false),
        "fs_short" => () -> labbe(g_fs; pch=1:11, draw=false),
        "fs_psize" => () -> labbe(g_fs; psize=collect(1:0.1:2.2), draw=false),
        "al_vec" => () -> labbe(g_al; pch=1:13, col=C13, psize=collect(0.6:0.2:3.0), draw=false),
        "al_short" => () -> labbe(g_al; col=C13[LSUB], draw=false),
        "irr_vec" => () -> labbe(g_irr; pch=[15:19; 15:18], bg=C9, psize=[1, 2, 3, 1, 2, 3, 1, 2, 3], draw=false),
        "na_pch" => () -> labbe(g_na; pch=1:8, draw=false),
        "na_psize" => () -> labbe(g_na; psize=1:8, draw=false))
    for (n, f) in sort(collect(cases); by=first)
        o = L[n]
        if o["ok"]
            r = quiet(f)
            @test lbchk(r, o)
        else
            @test errmsg(f) == o["msg"]
        end
    end
    P = O["labbe_psize"]
    m00 = quiet(() -> rma_mh(; MHD...))
    mna = quiet(() -> rma_mh(; MHNA..., measure="RR"))
    una = quiet(() -> rma(; measure="OR", MHNA...))
    msub = quiet(() -> rma_mh(; MHNA..., subset=-1))
    for (n, fit) in ("mh00" => m00, "mhna" => mna, "unina" => una, "mhsub" => msub)
        @test !P[n]["ok"]
        @test errmsg(() -> labbe(fit; psize=1:8, draw=false)) == P[n]["msg"]
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "2. selmodel(subset=) per row of the original data; pval= with missing" begin
    S = O["selmodel_subset"]
    hy = col(D["hk"], "yi"); hv = col(D["hk"], "vi")
    hyna = copy(hy); hyna[10] = NaN
    s_sub = quiet(() -> rma(hy, hv; method="ML", subset=-[2, 5]))
    s_na = quiet(() -> rma(hyna, hv; method="ML"))
    s_reml = quiet(() -> rma(hyna, hv; subset=-[1, 37]))
    lg = Union{Missing,Bool}[fill(true, 20); missing; fill(false, 3); fill(true, 13)]
    sf = [0.05, 1]
    pv = fl(S["pv"])
    pv_na_out = Union{Missing,Float64}[pv...]; pv_na_out[5] = missing
    pv_na_in = Union{Missing,Float64}[pv...]; pv_na_in[6] = missing
    cases = Dict(
        "sub_pos" => () -> selmodel(s_sub; type="stepfun", steps=sf, subset=1:20),
        "sub_neg" => () -> selmodel(s_sub; type="stepfun", steps=sf, subset=-(1:5)),
        "sub_lg" => () -> selmodel(s_sub; type="stepfun", steps=sf, subset=lg),
        "sub_short" => () -> selmodel(s_sub; type="stepfun", steps=sf, subset=fill(true, 35)),
        "sub_big" => () -> selmodel(s_sub; type="stepfun", steps=sf, subset=[1, 40]),
        "sub_mix" => () -> selmodel(s_sub; type="stepfun", steps=sf, subset=[-1, 3]),
        "na_pos" => () -> selmodel(s_na; type="stepfun", steps=sf, subset=1:30),
        "na_lg" => () -> selmodel(s_na; type="stepfun", steps=sf, subset=lg),
        "na_short" => () -> selmodel(s_na; type="stepfun", steps=sf, subset=fill(true, 36)),
        "reml_neg" => () -> selmodel(s_reml; type="stepfun", steps=sf, subset=-(30:37)),
        "reml_k" => () -> selmodel(s_reml; type="stepfun", steps=sf, subset=-(30:34)),
        "halfnorm" => () -> selmodel(s_sub; type="halfnorm", subset=-(1:5)),
        "pv_na_out" => () -> selmodel(s_sub; type="stepfun", steps=sf, pval=pv_na_out),
        "pv_na_in" => () -> selmodel(s_sub; type="stepfun", steps=sf, pval=pv_na_in),
        "pv_sub" => () -> selmodel(s_sub; type="stepfun", steps=sf, pval=pv, subset=-(1:5)))
    for (n, f) in sort(collect(cases); by=first)
        o = S[n]
        if o["ok"]
            r = quiet(f)
            @test same([vec(r.beta); vec(r.se); r.tau2; vec(r.delta)], [fl(o["beta"]); fl(o["se"]); fl(o["tau2"]); fl(o["delta"])]; rtol=1e-5)
            @test same(vec(r.se_delta), fl(o["se.delta"]); rtol=1e-4)
            @test r.k1 == Int(fl(o["k1"])[1]) && isapprox(r.ll, fl(o["ll"])[1]; rtol=1e-7)
            @test sametext(r, o["text"])
        else
            @test errmsg(f) == o["msg"]
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "3. leave1out(cluster=) of rma_mh and rma_peto" begin
    L = O["leave1out_cl"]
    cl8 = [1, 1, 2, 2, 3, 3, 4, 4]
    cl9 = Int.(fl(D["cl9"]))
    cases = Dict(
        "mh" => () -> leave1out(rma_mh(; MHD...); cluster=cl8),
        "mh_rr" => () -> leave1out(rma_mh(; MHNA..., measure="RR"); cluster=cl8, transf=true),
        "mh_sub" => () -> leave1out(rma_mh(; MHD..., subset=-7); cluster=["b", "a", "a", "c", "c", "b", "d", "d"]),
        "mh_irr" => () -> leave1out(rma_mh(; measure="IRR", NW..., subset=-4); cluster=cl9, digits=3),
        "peto" => () -> leave1out(rma_peto(; MHD..., subset=-6); cluster=cl8),
        "peto_tr" => () -> leave1out(rma_peto(; MHNA...); cluster=cl8, transf=true),
        "mh_short" => () -> leave1out(rma_mh(; MHD...); cluster=cl8[2:end]),
        "peto_na" => () -> leave1out(rma_peto(; MHD...); cluster=[1, missing, 2, 2, 3, 3, 4, 4]))
    for (n, f) in sort(collect(cases); by=first)
        o = L[n]
        if o["ok"]
            r = quiet(f)
            @test same(Float64.(collect(rk(r, "estimate"))), fl(o["estimate"]); rtol=1e-6)
            @test same(Float64.(collect(rk(r, "se"))), fl(o["se"]); rtol=1e-6)
            @test same(Float64.(collect(rk(r, "ci.lb"))), fl(o["ci.lb"]); rtol=1e-6)
            @test same(Float64.(collect(rk(r, "Q"))), fl(o["Q"]); rtol=1e-6) && same(Float64.(collect(rk(r, "I2"))), fl(o["I2"]); rtol=1e-6)
            @test strs(rk(r, "slab")) == strs(o["slab"])
            @test sametext(r, o["text"])
        else
            @test errmsg(f) == o["msg"]
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "4. anova(btt=<names>), anova(att=<names>)" begin
    A = O["anova_names"]
    E = D["eb"]
    ey = fl(E["yi"]); ev = fl(E["vi"]); dat = (ablat=fl(E["ablat"]), year=fl(E["year"]), alloc=strs(E["alloc"]))
    rx = quiet(() -> rma(ey, ev; mods="~ ablat + year + alloc", data=dat))
    rls = quiet(() -> rma(ey, ev; mods="~ ablat", scale="~ ablat + year", data=dat))
    @test sametext(anova(rx; btt=["ablat", "year", "alloc"]), A["three"]["text"])
    @test sametext(anova(rx; btt=["year", "ablat"], adjust="bonferroni"), A["two_adj"]["text"])
    @test sametext(anova(rx; btt=[["ablat"], ["year"]]), A["list2"]["text"])
    @test sametext(anova(rx; btt=("ablat", "year")), A["list2"]["text"])        # a tuple is R's list()
    @test sametext(anova(rx; btt=["alloc"]), A["one"]["text"])
    @test sametext(anova(rls; att=["ablat", "year"]), A["att"]["text"])
    @test errmsg(() -> anova(rx; btt=["ablat", "zzz"])) == A["unknown"]["msg"]
end

# ---------------------------------------------------------------------------------------------------------------
@testset "5. confint() of a selection model: extra arguments" begin
    C = O["selconf"]
    ds_yi = [0.62, 0.35, 0.91, 0.18, 0.48, 0.77, 0.29, 1.05, 0.40, 0.55, 0.12, 0.83, 0.66, 0.24, 0.71, 0.38]
    ds_vi = [0.09, 0.04, 0.16, 0.02, 0.06, 0.12, 0.03, 0.20, 0.05, 0.07, 0.02, 0.14, 0.10, 0.03, 0.11, 0.05]
    sel = quiet(() -> selmodel(rma(ds_yi, ds_vi; method="ML"); type="halfnorm"))
    for (n, f) in ("type_random" => () -> confint(sel; type="wald", random=false),
                   "random_type" => () -> confint(sel; random=false, type="wald"),
                   "zzz" => () -> confint(sel; zzz=1),
                   "zzz_level" => () -> confint(sel; zzz=1, level=90, yyy="a"))
        c, w = warns(f)
        @test unique(w) == unique(strs(C[n]["warnings"]))
        @test sametext(c, C[n]["text"])
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "6. control with trace=nothing" begin
    N = O["control_null"]
    d = D["d16"]; y = col(d, "yi"); v = col(d, "vi"); x = col(d, "x"); tm = col(d, "tm")
    ls(c) = rma(y, v; mods="~ x", scale="~ tm", data=(x=x, tm=tm), control=c)
    mv(c) = rma_mv(y, v; random="~ 1 | tm", data=(tm=tm,), control=c)
    printed(f) = (p = Pipe(); r = nothing; redirect_stdout(p) do; r = quiet(f); end; close(p.in); (r, read(p, String)))
    for (n, c) in ("ls_maxiter" => (trace=nothing, maxiter=500), "ls_itermax" => (iter_max=500, trace=nothing))
        r, out = printed(() -> ls(c)); o = N[n]
        # alpha lies on a flat ridge here (R: se of alpha 26037); the plain fit without trace=nothing gives the same alpha
        # here as with it (7.70, -10.17; R 8.04, -10.51), so beta, its standard errors and the log-likelihood are compared
        @test same([vec(r.beta); vec(r.se); logLik(r)], [fl(o["beta"]); fl(o["se"]); fl(o["ll"])]; rtol=1e-5)
        @test lines_of(out) == rlines(o["printed"])
    end
    for (n, c) in ("mv_maxiter" => (trace=nothing, maxiter=500), "mv_evalmax" => (eval_max=500, trace=nothing))
        r, out = printed(() -> mv(c)); o = N[n]
        @test same([vec(r.beta); vec(r.sigma2); vec(r.se)], [fl(o["beta"]); fl(o["sigma2"]); fl(o["se"])]; rtol=1e-5)
        @test lines_of(out) == rlines(o["printed"])
    end
    @test errmsg(() -> ls((trace=nothing, rel_tol=1e-8))) == N["ls_reltol"]["msg"]
    @test errmsg(() -> ls((trace=nothing, optimizer="optim"))) == N["ls_optim"]["msg"]
    @test errmsg(() -> ls((trace=nothing, optimizer="BFGS"))) == N["ls_bfgs"]["msg"]
    @test errmsg(() -> ls((maxit=nothing, optimizer="Nelder-Mead"))) == N["ls_nm_maxit"]["msg"]
    @test isempty(last(warns(() -> try ls((trace=nothing, optimizer="optim")) catch; end)))
    @test errmsg(() -> mv((trace=nothing, optimizer="optim"))) == N["mv_optim"]["msg"]
    @test errmsg(() -> mv((trace=nothing, optimizer="BFGS"))) == N["mv_bfgs"]["msg"]
    ds_yi = [0.62, 0.35, 0.91, 0.18, 0.48, 0.77, 0.29, 1.05, 0.40, 0.55, 0.12, 0.83, 0.66, 0.24, 0.71, 0.38]
    ds_vi = [0.09, 0.04, 0.16, 0.02, 0.06, 0.12, 0.03, 0.20, 0.05, 0.07, 0.02, 0.14, 0.10, 0.03, 0.11, 0.05]
    m = quiet(() -> rma(ds_yi, ds_vi; method="ML"))
    @test errmsg(() -> selmodel(m; type="halfnorm", control=(trace=nothing,))) == N["sel_trace"]["msg"]
    @test errmsg(() -> selmodel(m; type="halfnorm", control=(maxit=nothing,))) == N["sel_maxit"]["msg"]
end

# ===============================================================================================================
# Part B: Julia items of the defect sweep (planning/overnight/SWEEP-FINAL.md). Oracle: oracle_jlfix10/oracle-jlfix10b.json
# (make_jlfix10b.R).
const OB = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix10", "oracle-jlfix10b.json"))
@test OB["version"] == "5.3.4"
const DB = OB["data"]
const DK = (yi=fl(DB["dk"]["yi"]), vi=fl(DB["dk"]["vi"]), year=fl(DB["dk"]["year"]), district=fl(DB["dk"]["district"]),
            school=fl(DB["dk"]["school"]))

@testset "JL-1. rma_mv with optim(method=\"BFGS\"): R's vmmin()" begin
    V = OB["vmmin"]
    # rtol 1e-6: the optimizer end point (arm64 macOS agrees to 2e-8, x86-64 Linux to 1.1e-7; the wrong update term
    # of the earlier code moved QM by 4e-5)
    mvchk(r, o; rtol=1e-6) = same([vec(r.beta); vec(r.se); vec(r.sigma2); r.QM; logLik(r)],
                                  [fl(o["beta"]); fl(o["se"]); fl(o["sigma2"]); fl(o["QM"]); fl(o["ll"])]; rtol=rtol)
    dat = (district=DK.district, school=DK.school, year=DK.year)
    r = quiet(() -> rma_mv(DK.yi, DK.vi; mods="~ year", random="~ 1 | district/school", data=dat,
                           control=(optimizer="optim", optmethod="BFGS")))
    @test mvchk(r, V["dk_year"])
    r = quiet(() -> rma_mv(DK.yi, DK.vi; random="~ 1 | district/school", data=dat, control=(optimizer="BFGS",)))
    @test mvchk(r, V["dk_int"])
    B = DB["bk"]; Vm = reduce(vcat, [permutedims(fl(row)) for row in B["V"]])
    r = quiet(() -> rma_mv(fl(B["yi"]), Vm; mods="~ 0 + outcome", random="~ outcome | trial", struct_="UN",
                           data=(outcome=strs(B["outcome"]), trial=fl(B["trial"])), control=(optimizer="optim", optmethod="BFGS")))
    o = V["bk_un"]
    @test same([vec(r.beta); vec(r.se); vec(r.tau2); vec(r.rho); r.QM; logLik(r)],
               [fl(o["beta"]); fl(o["se"]); fl(o["tau2"]); fl(o["rho"]); fl(o["QM"]); fl(o["ll"])]; rtol=1e-6)
end

@testset "JL-2. hatvalues() and rstandard() of rma_mv fits with W" begin
    H = OB["hatW"]
    dat = (district=DK.district, school=DK.school, year=DK.year)
    w = fl(H["w"])
    mw = quiet(() -> rma_mv(DK.yi, DK.vi; mods="~ year", random="~ 1 | district/school", data=dat, W=w))
    @test same(Float64.(collect(hatvalues(mw))), fl(H["hat_vec"]); rtol=1e-6)
    rs = rstandard(mw)
    @test same(Float64.(collect(rk(rs, "resid"))), fl(H["rstd_vec"]["resid"]); rtol=1e-6) &&
          same(Float64.(collect(rk(rs, "se"))), fl(H["rstd_vec"]["se"]); rtol=1e-6) &&
          same(Float64.(collect(rk(rs, "z"))), fl(H["rstd_vec"]["z"]); rtol=1e-6)
    Wm = [i == j ? w[i] : 0.0 for i in eachindex(w), j in eachindex(w)]; Wm[1, 2] = Wm[2, 1] = 0.5 * sqrt(w[1] * w[2])
    mwm = quiet(() -> rma_mv(DK.yi, DK.vi; random="~ 1 | district/school", data=dat, W=Wm))
    @test same(Float64.(collect(hatvalues(mwm))), fl(H["hat_mat"]); rtol=1e-6)
    rs = rstandard(mwm)
    @test same(Float64.(collect(rk(rs, "z"))), fl(H["rstd_mat"]["z"]); rtol=1e-6)
    m0 = quiet(() -> rma_mv(DK.yi, DK.vi; mods="~ year", random="~ 1 | district/school", data=dat))
    @test same(Float64.(collect(hatvalues(m0))), fl(H["hat_plain"]); rtol=1e-6)
end

@testset "JL-3. factor levels in R's locale order" begin
    @test OB["collate"] in ("en_AU", "en_AU.UTF-8", "en_US", "en_US.UTF-8") && OB["icu"] == true
    srt = strs(OB["collate_sorted"])
    @test sort(shuffle_det(srt); lt=MP.Reshape._collate_lt) == srt
    F = OB["factor"]
    E = DB["eb"]
    rg = quiet(() -> rma(fl(E["yi"]), fl(E["vi"]); mods="~ grp", data=(grp=strs(E["grp"]),)))
    @test rg.coefnames == strs(F["names"])
    @test same(vec(rg.beta), fl(F["coef"]); rtol=1e-6)
    @test sametext(rg, F["text"])
end

@testset "JL-19. selmodel() of a REML fit keeps the names of the coefficients" begin
    S = OB["selnames"]
    B = DB["bd"]
    f = quiet(() -> rma(fl(B["yi"]), fl(B["vi"]); mods="~ length + factor(grade)", data=(length=fl(B["length"]), grade=fl(B["grade"]))))
    s = quiet(() -> selmodel(f; type="stepfun", steps=[0.05, 1]))
    @test s.coefnames == strs(S["names"])
    @test same(vec(s.beta), fl(S["beta"]); rtol=1e-5)
    @test sametext(s, S["text"])
end

# ===============================================================================================================
# Part C: further Julia items of the defect sweep. Oracle: oracle_jlfix10/oracle-jlfix10c.json (make_jlfix10c.R).
const OC = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix10", "oracle-jlfix10c.json"))
@test OC["version"] == "5.3.4"
const DC = OC["data"]
const HK = (yi=fl(DC["hk"]["yi"]), vi=fl(DC["hk"]["vi"]))
const EB = (yi=fl(DC["eb"]["yi"]), vi=fl(DC["eb"]["vi"]), ablat=fl(DC["eb"]["ablat"]), year=fl(DC["eb"]["year"]))
vals(v) = Float64[ismissing(z) ? NaN : float(z) for z in (v isa Number ? [v] : vec(collect(v)))]
hcol(f, n) = f.cols[findfirst(==(n), f.names)]       # a column of a HelperFrame

@testset "JL-4. methods of rma_uni fits on a trimfill() result" begin
    T = OC["trimfill"]
    tf = quiet(() -> trimfill(rma(HK.yi, HK.vi)))
    @test tf["k0"] == T["k0"]
    @test same(vals(coef(tf)), fl(T["coef"]); rtol=1e-6) && same(vals(vcov(tf)), fl(T["vcov"]); rtol=1e-6)
    p = predict(tf)
    @test same(vals(p.pred), fl(T["pred"]); rtol=1e-6) && same(vals(p.pi_ub), fl(T["pi.ub"]); rtol=1e-6)
    @test same(vals(rk(rstandard(tf), "z")), fl(T["rstd_z"]); rtol=1e-6)
    @test same(vals(fitted(tf)), fl(T["fitted"]); rtol=1e-6) && same(vals(residuals(tf)), fl(T["resid"]); rtol=1e-6)
    @test sametext(confint(tf), T["confint"])
    rt = quiet(() -> regtest(tf)); rr = quiet(() -> ranktest(tf))
    @test same([vals(rt["zval"]); vals(rt["pval"])], [fl(T["regtest_z"]); fl(T["regtest_p"])]; rtol=1e-6)
    @test same([vals(rr["tau"]); vals(rr["pval"])], [fl(T["ranktest_tau"]); fl(T["ranktest_p"])]; rtol=1e-6)
    @test same(vals(logLik(tf)), fl(T["loglik"]); rtol=1e-8)
    @test same(vals(hatvalues(tf)), fl(T["hat"]); rtol=1e-6)
    @test same(vals(rk(leave1out(tf), "estimate")), fl(T["l1o"]); rtol=1e-6)
end

@testset "JL-5. regplot() of a location-scale fit" begin
    G = OC["regplot_ls"]
    @test G["ok"]
    ls = quiet(() -> rma(EB.yi, EB.vi; mods="~ ablat", scale="~ year", data=(ablat=EB.ablat, year=EB.year)))
    r = quiet(() -> regplot(ls; draw=false))
    @test same(vals(r.xi), fl(G["xi"]); rtol=1e-8) && same(vals(r.yi), fl(G["yi"]); rtol=1e-8)
    @test same(vals(r.psize), fl(G["psize"]); rtol=1e-5)
    jl = [c for c in r.trace if string(c.fn) == "lines"]
    @test length(jl) == length(G["lines"])
    @test all(same(vals(c.args["y"]), fl(o["y"]); rtol=1e-5) for (c, o) in zip(jl, G["lines"]))
    jp = [c for c in r.trace if string(c.fn) == "polygon"]
    @test length(jp) == length(G["polygon"])
    @test all(same(vals(c.args["y"]), fl(o["y"]); rtol=1e-5) for (c, o) in zip(jp, G["polygon"]))
end

@testset "JL-6. forest() and plot() of cumul(...; transf=)" begin
    C = OC["cumul_transf"]
    ct = quiet(() -> cumul(rma(EB.yi, EB.vi); transf=exp))
    f = quiet(() -> forest(ct; draw=false))
    seg = [vals([c.args["x0"], c.args["y0"], c.args["x1"], c.args["y1"]]) for c in f.trace if string(c.fn) == "segments"]
    @test length(seg) == length(C["forest_segments"])
    @test all(same(a, fl(b); rtol=1e-6) for (a, b) in zip(seg, C["forest_segments"]))
    mt = [string(c.args["text"]) for c in f.trace if string(c.fn) == "mtext"]
    @test mt == strs(reduce(vcat, C["forest_mtext"]))
    tx = [strs(c.args["labels"]) for c in f.trace if string(c.fn) == "text"]
    @test tx == [strs(o["labels"]) for o in C["forest_text"]]
    p = quiet(() -> plot_cumul(ct; draw=false))
    @test same(vals(p.estim), fl(C["plot_ret"]["estim"]); rtol=1e-8) && same(vals(p.yval), fl(C["plot_ret"]["yval"]); rtol=1e-8)
end

@testset "JL-7. print() of an rma_mv fit with R=" begin
    P = OC["print_R"]
    d = DC["d7"]
    Rm = [1.0 0.5 0.2; 0.5 1.0 0.3; 0.2 0.3 1.0]
    m = quiet(() -> rma_mv(fl(d["yi"]), fl(d["vi"]); random=["~ 1 | sp", "~ 1 | id"], R=Dict("sp" => (["a", "b", "c"], Rm)),
                           data=(sp=strs(d["sp"]), id=fl(d["id"]))))
    @test sametext(m, P["text"])
    @test sametext(summary(m), P["summary"])
end

@testset "JL-8. rma_mh() / rma_peto() with data in a table" begin
    M = OC["mh_df"]
    bcg = quiet(() -> MP.load_dataset("dat.bcg"))
    mh = quiet(() -> rma_mh(; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcg))
    pe = quiet(() -> rma_peto(; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcg))
    @test same([mh.beta; mh.se; mh.QE], fl(M["mh"]); rtol=1e-8)
    @test same([pe.beta; pe.se; pe.QE], fl(M["peto"]); rtol=1e-8)
end

@testset "JL-9. conv_wald() with data in a table" begin
    W = OC["conv_wald"]
    hk = quiet(() -> MP.load_dataset("dat.hackshaw1998"))
    cw = quiet(() -> conv_wald(; out=:or, ci_lb=Symbol("or.lb"), ci_ub=Symbol("or.ub"), data=hk, transf=log))
    @test same(vals(hcol(cw, "yi")), fl(W["yi"]); rtol=1e-10) && same(vals(hcol(cw, "vi")), fl(W["vi"]); rtol=1e-10)
    nt = (o=fl(DC["hk"]["or"]), l=fl(DC["hk"]["or.lb"]), u=fl(DC["hk"]["or.ub"]))
    cw2 = quiet(() -> conv_wald(; out=:o, ci_lb=:l, ci_ub=:u, data=nt, transf=log))
    @test same(vals(hcol(cw2, "yi")), fl(W["yi"]); rtol=1e-10)
end

@testset "JL-10. rcalc() of a matrix with missing" begin
    Rc = OC["rcalc_na"]
    r = quiet(() -> rcalc([1.0 0.4 missing; 0.4 1.0 0.3; missing 0.3 1.0]; ni=50))
    @test same(vals(r.dat["yi"]), fl(Rc["dat_yi"]); rtol=1e-12)
    @test same(vals(r.V), fl(Rc["V"]); rtol=1e-12)
end

@testset "JL-20. forest() of a location-scale fit: R's message" begin
    ls = quiet(() -> rma(EB.yi, EB.vi; mods="~ ablat", scale="~ year", data=(ablat=EB.ablat, year=EB.year)))
    @test errmsg(() -> forest(ls; draw=false)) == OC["forest_ls"]
end
