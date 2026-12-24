# SPDX-License-Identifier: GPL-2.0-only
# Points of the final audit (FINALAUDIT-julia.md), each against fresh R 5.3-4 output:
#   1. fits made with 'subset': robust() takes the cluster variable with one value per row of the original data, as R
#      (rma_uni and rma_mv; one value per row of the fit gives R's error); forest(), regplot() and labbe() cut their
#      vector arguments (order, slab, ilab, pch, colout, label) to the rows of the fit, as R's .getsubset(); regtest(ni=)
#      on a subset fit. forest(order=<vector>) of a subset fit: R maps the order with a defect (POSSIBLE-R-ISSUES.md),
#      so the plain meaning is checked against R's plot of the same fit made from the kept rows, and R itself where its
#      mapping is sound
#   2. vcov(type="resid") of rma_mv fits; fsn(), ranktest(), regtest(), tes(), hettest() with data= and subset=;
#      anova(btt=[2, 3:4]) (R's btt=list(2, 3:4)); summary(digits=)
#   3. confint() of a selection model with type= / random= (R's warning), control=(trace=nothing,) (R stops with its
#      optimization message), rma_glmm() naming the argument whose column is missing
#   4. Julia 1.10 and 1.11: a missing field of the result containers is an error there too
#   5. funnel(yaxis="wi") with a missing vi: the study is removed (R stops by accident; COMPATIBILITY.md)
#   6. selmodel() with delta at its bound: estimates agree, standard errors differ by up to 5 percent (COMPATIBILITY.md)
#   7. a sweep of vector arguments (slab, ilab, pch, psize, col, bg, label, symbol, cluster, order, pval) over fits made
#      with subset and a missing value: forest, regplot, funnel, baujat, labbe, leave1out, cumul, cooks_distance,
#      rstudent, dfbetas, selmodel (funnel() of rma_mv fits failed it; selmodel(pval=) was found by reading; both fixed)
# Oracle: oracle_jlfix9/oracle-jlfix9.json (make_jlfix9.R).
# Tolerance: rtol 1e-6 for fits (REML / ML), 1e-9 for closed forms; text line by line; names and messages exact.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix9.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix9", "oracle-jlfix9.json"))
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
# warnings a call gives, and its value
function warns(f)
    msgs = String[]
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = with_logger(f, lg)
    append!(msgs, [string(r.message) for r in lg.logs])
    return v, msgs
end
vflt(x) = x isa Number ? [Float64(x)] : vec(Float64.(collect(x)))
# an R name of a Dict-like result ("ci.lb"), or the field with underscores
function rk(r, k)
    try
        return r[k]
    catch
        return getproperty(r, Symbol(replace(k, "." => "_")))
    end
end
@test O["version"] == "5.3.4"

const D = O["data"]
col(d, n) = fl(d[n])
const D8 = (yi=col(D["d8"], "yi"), vi=col(D["d8"], "vi"), x=col(D["d8"], "x"), cl=col(D["d8"], "cl"), ni=col(D["d8"], "ni"))
const SUB8 = [true, true, true, true, true, true, false, true]
const X8NA = (x = copy(D8.x); x[3] = NaN; x)
const D12 = (yi=col(D["d12"], "yi"), vi=col(D["d12"], "vi"), x=col(D["d12"], "x"), cl=col(D["d12"], "cl"), id=col(D["d12"], "id"))
const Y12NA = (y = copy(D12.yi); y[5] = NaN; y)
const D6 = (yi=col(D["dat6"], "yi"), vi=col(D["dat6"], "vi"), year=col(D["dat6"], "year"), oy=col(D["dat6"], "oy"),
            grp=col(D["dat6"], "grp"), study=["Study $i" for i in 1:6])
const MHD = (ai=col(D["mhd"], "ai"), bi=col(D["mhd"], "bi"), ci=col(D["mhd"], "ci"), di=col(D["mhd"], "di"))
const DM = (yi=col(D["dm"], "yi"), vi=col(D["dm"], "vi"), x=col(D["dm"], "x"), g=String.(D["dm"]["g"]), tm=col(D["dm"], "tm"),
            ni=col(D["dm"], "ni"))
const D16 = (yi=col(D["d16"], "yi"), vi=col(D["d16"], "vi"), x=col(D["d16"], "x"), tm=col(D["d16"], "tm"))

# ---------------------------------------------------------------------------------------------------------------
# 1a. robust() of fits made with subset
@testset "1a. robust() of subset fits" begin
    R = O["robust"]
    fu = quiet(() -> rma(D8.yi, D8.vi; mods="~ x", data=(x=D8.x,), subset=SUB8))
    fu_na = quiet(() -> rma(D8.yi, D8.vi; mods="~ x", data=(x=X8NA,), subset=-7))
    fm = quiet(() -> rma_mv(D12.yi, D12.vi; random="~ 1 | cl", data=(cl=D12.cl,), subset=1:10))
    fm_na = quiet(() -> rma_mv(Y12NA, D12.vi; mods=D12.x, random="~ 1 | id", data=(id=D12.id,), subset=[fill(true, 10); false; true]))
    cases = Dict("uni_full" => () -> robust(fu, D8.cl),
                 "uni_sublen" => () -> robust(fu, D8.cl[SUB8]),
                 "uni_na_full" => () -> robust(fu_na; cluster=D8.cl, adjust=false),
                 "uni_na_stata" => () -> robust(fu_na, D8.cl; adjust="Stata"),
                 "mv_full" => () -> robust(fm, D12.cl),
                 "mv_sublen" => () -> robust(fm, D12.cl[1:10]),
                 "mv_na_full" => () -> robust(fm_na; cluster=D12.cl))
    @test length(R) == length(cases)
    for (n, f) in cases
        o = R[n]
        if !o["ok"]
            @test errmsg(f) == o["msg"]
            continue
        end
        r = quiet(f)
        for k in ("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "QM", "QMp")
            @test same(vflt(rk(r, k)), fl(o[k]); rtol=1e-6)
        end
        @test Float64(r isa MP.RmaMv ? r.robust.n : rk(r, "n")) == fl(o["n"])[1]
        n == "uni_full" && @test sametext(r, o["text"])
    end
end

# ---------------------------------------------------------------------------------------------------------------
# 1b. forest() of a subset fit: vector arguments over the rows of the original data
# the study rows as R's trace gives them: labels and annotations from the bottom row up, the pch and x of the points
function frows(s)
    pts = [c for c in s.trace if string(c.fn) == "points" && c.args["x"] isa Number]
    (slab=String.(s.slab), anno=String.(s.annotext[1:length(s.slab)]), rows=Float64.(s.rows),
     pch=Float64[float(c.args["pch"]) for c in pts][1:length(s.slab)], x=Float64[c.args["x"] for c in pts][1:length(s.slab)])
end
@testset "1b. forest() of subset fits" begin
    F = O["forest"]
    keep = D6.study .!= "Study 5"
    fs = quiet(() -> rma(D6.yi, D6.vi; slab=D6.study, subset=keep))
    fs1 = quiet(() -> rma(D6.yi, D6.vi; slab=D6.study, subset=-1))
    fmv = quiet(() -> rma_mv(D6.yi, D6.vi; random="~ 1 | grp", data=(grp=D6.grp,), slab=D6.study, subset=keep))
    chk(s, o) = (r = frows(s); r.slab == strs(o["slab"]) && r.rows == fl(o["rows"]) && r.anno == strs(o["anno"]) &&
                 r.pch == fl(o["pch"]) && same(r.x, fl(o["x"]); rtol=1e-12))
    fo(x; kw...) = quiet(() -> forest(x; draw=false, kw...))
    # the plain meaning: the studies of the fit in the order of order[subset], as R draws the fit made from the kept rows
    @test chk(fo(fs; order=D6.year), F["kept_order_year"])
    @test chk(fo(fs; order=D6.oy), F["kept_order_oy"])
    @test chk(fo(fs; order=D6.oy, decreasing=true), F["kept_order_dec"])
    @test chk(fo(fmv; order=D6.oy), F["mv_order_kept"])
    # the first row left out: R's own mapping is sound, and both agree
    @test chk(fo(fs1; order=D6.year), F["first_year"]) && F["first_year"]["slab"] == F["kept1_year"]["slab"]
    # R's defect (documented): the same call draws 4 rows and leaves "Study 4" out
    @test length(F["R_order_year"]["slab"]) == 4 && !("Study 4" in F["R_order_year"]["slab"])
    @test length(frows(fo(fs; order=D6.year)).slab) == 5
    # slab, ilab, pch, colout with one value per row of the original data
    @test chk(fo(fs; slab=["s$i" for i in 1:6]), F["slab"])
    s = fo(fs; ilab=D6.year, pch=[15, 16, 17, 18, 19, 20], colout=["red", "blue", "red", "blue", "red", "blue"])
    @test chk(s, F["ilab_pch"])
    il = [c for c in s.trace if string(c.fn) == "text" && c.args["labels"] isa AbstractVector && length(c.args["labels"]) == 5 &&
          get(c.args, "pos", nothing) === nothing]
    @test !isempty(il) && strs(il[1].args["labels"]) == strs(F["ilab_pch"]["ilab"])
    @test errmsg(() -> forest(fs; order=D6.year[keep], draw=false)) == F["order_len"]["msg"]
    @test chk(fo(fmv; slab=["m$i" for i in 1:6]), F["mv_slab"])
end

# ---------------------------------------------------------------------------------------------------------------
# 1c. regplot() with a subset and a missing moderator value; 1d. labbe() of rma_mh fits
@testset "1c. regplot() of a subset fit with a missing value" begin
    G = O["regplot"]
    f = quiet(() -> rma(D8.yi, D8.vi; mods=X8NA, subset=SUB8))
    cases = Dict("plain" => (;), "pch" => (pch=1:8, label=[1, 2, 8]), "slab" => (slab=["r$i" for i in 1:8], label=true),
                 "lablog" => (label=[true, false, true, false, true, false, true, true],))
    for (n, kw) in cases
        r = quiet(() -> regplot(f; draw=false, kw...)); o = G[n]
        @test strs(r.slab) == strs(o["slab"]) && Float64.(r.ids) == fl(o["ids"]) && same(Float64.(r.xi), fl(o["xi"]); rtol=1e-12)
        @test same(Float64.(r.yi), fl(o["yi"]); rtol=1e-12) && Float64.(r.pch) == fl(o["pch"])
        @test Bool.(r.label isa AbstractVector ? r.label : fill(false, length(r.yi))) == Bool.(o["label"])
    end
end

@testset "1d. labbe() of rma_mh fits with a dropped study" begin
    L = O["labbe"]
    m00 = quiet(() -> rma_mh(; MHD...))
    msub = quiet(() -> rma_mh(; MHD..., subset=-6))
    mrr = quiet(() -> rma_mh(; MHD..., measure="RR", subset=[1, 2, 4, 5, 7, 8]))
    for (n, f) in ("drop00" => () -> labbe(m00; draw=false), "drop00_pch" => () -> labbe(m00; pch=1:8, draw=false),
                   "sub_pch" => () -> labbe(msub; pch=1:8, draw=false), "rr_sub" => () -> labbe(mrr; draw=false))
        r = quiet(f); o = L[n]
        @test same(Float64.(r.x), fl(o["x"]); rtol=1e-10) && same(Float64.(r.y), fl(o["y"]); rtol=1e-10)
        @test same(Float64.(r.cex), fl(o["cex"]); rtol=1e-10) && Float64.(r.pch) == fl(o["pch"])
        @test Float64.(r.ids) == fl(o["ids"]) && strs(r.slab) == strs(o["slab"])
    end
end

# 1e. regtest(ni=) of a subset fit
@testset "1e. regtest(ni=) of subset fits" begin
    T = O["regtest_ni"]
    f8 = quiet(() -> rma(D8.yi, D8.vi; subset=SUB8))
    r = quiet(() -> regtest(f8; predictor="ni", ni=D8.ni))
    @test same([Float64(r["zval"]), Float64(r["pval"])], [fl(T["sub"]["zval"]); fl(T["sub"]["pval"])]; rtol=1e-6)
    f12 = quiet(() -> rma(Y12NA, D12.vi; subset=-3))
    r = quiet(() -> regtest(f12; predictor="sqrtninv", ni=40 .+ 3 .* (1:12)))
    for k in ("zval", "pval", "est", "ci.lb", "ci.ub")
        @test same([Float64(r[k])], fl(T["sub_na"][k]); rtol=1e-6)
    end
    @test errmsg(() -> regtest(f8; predictor="ni", ni=D8.ni[SUB8])) == T["sublen"]["msg"]
end

# ---------------------------------------------------------------------------------------------------------------
# 2a. vcov(type="resid") of rma_mv fits
@testset "2a. vcov(type=\"resid\") of rma_mv" begin
    V = O["vcov_resid"]
    mvr = quiet(() -> rma_mv(D12.yi, D12.vi; mods="~ x", random="~ 1 | cl/id", data=(x=D12.x, cl=D12.cl, id=D12.id)))
    fm_na = quiet(() -> rma_mv(Y12NA, D12.vi; mods=D12.x, random="~ 1 | id", data=(id=D12.id,), subset=[fill(true, 10); false; true]))
    fp = quiet(() -> rma_mv(Y12NA, D12.vi; random="~ 1 | cl", data=(cl=D12.cl,)))
    for (n, v) in ("mv" => vcov(mvr; type="resid"), "mv_na" => vcov(fm_na; type="resid"), "mv_pass" => vcov(fp; type="resid", na_action="na.pass"))
        ok = size(v, 1) == V[n]["n"] && same(vec(Float64.(collect(v))), fl(V[n]["v"]); rtol=1e-6)
        ok || @info "vcov resid" n size(v) V[n]["n"] maximum(abs.(filter(!isnan, vec(Float64.(collect(v))) .- fl(V[n]["v"]))))
        @test ok
    end
    @test errmsg(() -> vcov(robust(mvr, D12.cl); type="resid")) == V["robust"]["msg"]
end

# 2b. fsn(), ranktest(), regtest(), tes(), hettest() with data= and subset=
@testset "2b. publication-bias functions with data= and subset=" begin
    B = O["bias"]
    sb = DM.x .> 8                           # R: the NA of x gives NA, which subset counts as FALSE
    dmt = (yi=DM.yi, vi=DM.vi, sei=sqrt.(DM.vi), ni=DM.ni, x=DM.x, sb=sb)
    chk(r, o, ks; rtol=1e-6) = all(k -> same([Float64(something(rk(r, k), NaN))], fl(o[k]); rtol=rtol), ks)
    @test chk(quiet(() -> fsn(:yi; vi=:vi, data=dmt, subset=sb)), B["fsn_ros"], ("fsnum", "pval"))
    @test chk(quiet(() -> fsn(:yi; vi=:vi, data=dmt, subset=:sb, type="Orwin", target=0.1)), B["fsn_orwin"], ("fsnum", "meanes"))
    @test chk(quiet(() -> fsn(:yi; sei=:sei, data=dmt, subset=[1, 2, 3, 5, 6, 7, 8, 10, 11], type="General")), B["fsn_gen"], ("fsnum", "pval", "est"))
    @test sametext(quiet(() -> fsn(DM.yi; vi=DM.vi, subset=sb)), B["fsn_ros"]["text"])
    r, w = warns(() -> fsn(quiet(() -> rma(DM.yi, DM.vi)); subset=sb))
    @test chk(r, B["fsn_model"], ("fsnum", "pval", "est")) && B["fsn_model"]["warnings"][2] in w
    @test chk(quiet(() -> ranktest(:yi; vi=:vi, data=dmt, subset=sb)), B["ranktest"], ("tau", "pval"))
    @test sametext(quiet(() -> ranktest(:yi; vi=:vi, data=dmt, subset=sb)), B["ranktest"]["text"])
    @test chk(quiet(() -> ranktest(DM.yi; vi=DM.vi, subset=-(1:3))), B["ranktest_neg"], ("tau", "pval"))
    @test chk(quiet(() -> regtest(:yi; vi=:vi, data=dmt, subset=sb)), B["regtest"], ("zval", "pval", "est", "ci.lb", "ci.ub"))
    @test chk(quiet(() -> regtest(:yi; vi=:vi, ni=:ni, data=dmt, subset=sb, predictor="ninv", model="lm")), B["regtest_ni"],
              ("zval", "pval", "est", "ci.lb", "ci.ub", "dfs"))
    r, w = warns(() -> regtest(quiet(() -> rma(DM.yi, DM.vi)); subset=sb))
    @test chk(r, B["regtest_mod"], ("zval", "pval", "est")) && B["regtest_mod"]["warnings"][2] in w
    @test chk(quiet(() -> tes(:yi; vi=:vi, data=dmt, subset=sb)), B["tes"], ("O", "E", "OEratio", "pval", "theta"))
    @test sametext(quiet(() -> tes(DM.yi; vi=DM.vi, subset=sb)), B["tes"]["text"])
    @test chk(quiet(() -> tes(:yi; vi=:vi, data=dmt, subset=sb, theta=0.3)), B["tes_theta"], ("O", "E", "pval"))
    h = quiet(() -> hettest(:yi; vi=:vi, data=dmt, subset=sb, boot=false))
    @test same(Float64[only(rk(h, "statistic"))], fl(B["hettest"]["stat"]); rtol=1e-6) && same(Float64[only(rk(h, "pval"))], fl(B["hettest"]["pval"]); rtol=1e-6)
    h = quiet(() -> hettest(DM.yi; vi=DM.vi, subset=-(1:2), test="lrt", boot=false, method="ML"))
    @test same(Float64[only(rk(h, "statistic"))], fl(B["hettest_lrt"]["stat"]); rtol=1e-6) && same(Float64[only(rk(h, "pval"))], fl(B["hettest_lrt"]["pval"]); rtol=1e-6)
    @test errmsg(() -> ranktest(:yi; vi=:vi, data=dmt, subset=[true, false])) == B["sub_wrong"]["msg"]
    @test occursin("'nosuch'", errmsg(() -> ranktest(:nosuch; vi=:vi, data=dmt)))
end

# 2c. anova(btt=[2, 3:4]) and summary(digits=)
@testset "2c. anova(btt=list) and summary(digits=)" begin
    A = O["anova_list"]
    rx = quiet(() -> rma(DM.yi, DM.vi; mods="~ x + g", data=(x=DM.x, g=DM.g)))
    a = quiet(() -> anova(rx; btt=[2, 3:4]))
    @test sametext(a, A["two"]["text"])
    @test sametext(quiet(() -> anova(rx; btt=[2, 3:4, "gc"], adjust="holm")), A["adj"]["text"])
    @test errmsg(() -> anova(rx; btt=[2, 3:4], rhs=1)) == A["rhs"]["msg"]
    S = O["summary_digits"]
    r0 = quiet(() -> rma(DM.yi, DM.vi))
    @test sametext(summary(r0; digits=2), S["uni2"]["text"])
    @test sametext(summary(rx; digits=(est=2, se=3, test=2, pval=3, ci=2, var=3, sevar=2, fit=2, het=2)), S["uni_v"]["text"])
    mvr = quiet(() -> rma_mv(D12.yi, D12.vi; mods="~ x", random="~ 1 | cl/id", data=(x=D12.x, cl=D12.cl, id=D12.id)))
    @test sametext(summary(mvr; digits=3), S["mv3"]["text"])
    @test sametext(summary(quiet(() -> rma_mh(; MHD...)); digits=2), S["mh2"]["text"])
end

# ---------------------------------------------------------------------------------------------------------------
# 3. CODEREVIEW-julia.md items 6, 8, 9
@testset "3. selmodel confint(type=), control trace=nothing, rma_glmm column names" begin
    C = O["selconf"]
    ds_yi = [0.62, 0.35, 0.91, 0.18, 0.48, 0.77, 0.29, 1.05, 0.40, 0.55, 0.12, 0.83, 0.66, 0.24, 0.71, 0.38]
    ds_vi = [0.09, 0.04, 0.16, 0.02, 0.06, 0.12, 0.03, 0.20, 0.05, 0.07, 0.02, 0.14, 0.10, 0.03, 0.11, 0.05]
    sel = quiet(() -> selmodel(rma(ds_yi, ds_vi; method="ML"); type="halfnorm"))
    c0 = quiet(() -> confint(sel))
    for (n, kw) in ("type" => (type="wald",), "random" => (random=false, type="PL"))
        c, w = warns(() -> confint(sel; kw...))
        @test C[n]["warnings"][1] in w
        @test sprint(show, MIME"text/plain"(), c) == sprint(show, MIME"text/plain"(), c0)
    end
    @test isempty(last(warns(() -> confint(sel))))
    N = O["control_null"]
    @test errmsg(() -> rma(D16.yi, D16.vi; mods=D16.x, scale=D16.tm, control=(trace=nothing,))) == N["ls_trace"]["msg"]
    @test errmsg(() -> rma_mv(D16.yi, D16.vi; random="~ 1 | tm", data=(tm=D16.tm,), control=(trace=nothing,))) == N["mv_trace"]["msg"]
    u = quiet(() -> rma(D16.yi, D16.vi; method="ML", control=(trace=nothing,)))
    @test same([u.beta[1], u.tau2], [fl(N["uni_ml"]["beta"]); fl(N["uni_ml"]["tau2"])]; rtol=1e-6)
    G = O["glmm_col"]
    @test errmsg(() -> rma_glmm(; measure="OR", ai=:foo, bi=:bi, ci=:ci, di=:di, data=MHD)) == G["ai"]["msg"]
    @test errmsg(() -> rma_glmm(; measure="OR", ai=:ai, bi=:bi, ci=:ci, di=:bar, data=MHD)) == G["di"]["msg"]
    @test errmsg(() -> rma_glmm(; measure="IRR", x1i=:ai, x2i=:foo, t1i=:bi, t2i=:di, data=MHD)) == G["x1i"]["msg"]
end

# 4. a missing field on Julia 1.10 and later
@testset "4. missing field of a result (Julia 1.10 and later)" begin
    f = quiet(() -> rma(D8.yi, D8.vi))
    e = try quiet(() -> rstandard(f).nosuchfield); nothing catch err; err end
    @test e !== nothing && MP._is_nofield_error(e) && !MP._refit_stopped(e)
    @test MP._is_nofield_error(MP._nofield_error(Int, :ai)) && !MP._refit_stopped(MP._nofield_error(Int, :ai))
    @test MP._refit_stopped(ErrorException("Fisher scoring algorithm did not converge."))
end

# 5. funnel(yaxis="wi") with a missing vi
@testset "5. funnel(yaxis=\"wi\") with a missing vi: the study is removed" begin
    W = O["funnel_wi"]
    @test !W["na_vi"]["ok"]
    yi = fl(W["yi"]); vi = fl(W["vi"])
    r = quiet(() -> funnel(yi, vi; yaxis="wi", draw=false))
    @test same(Float64.(r.x), fl(W["dropped"]["x"]); rtol=1e-12) && same(Float64.(r.y), fl(W["dropped"]["y"]); rtol=1e-10)
    r = quiet(() -> funnel(yi, vi; yaxis="wi", subset=[1, 2, 3, 4], draw=false))
    @test same(Float64.(r.x), fl(W["sub"]["x"]); rtol=1e-12) && same(Float64.(r.y), fl(W["sub"]["y"]); rtol=1e-10)
end

# 6. selmodel() with delta at its bound (deliberate record in COMPATIBILITY.md)
@testset "6. selmodel() with delta at its bound" begin
    S = O["selmodel_bound"]
    s0 = quiet(() -> rma(DM.yi, DM.vi; method="ML"))
    sx = quiet(() -> rma(DM.yi, DM.vi; mods=DM.x, method="ML"))
    worst = 0.0
    for (n, fit, ty) in (("halfnorm", s0, "halfnorm"), ("logistic", s0, "logistic"), ("power", s0, "power"),
                         ("negexp", s0, "negexp"), ("halfnormx", sx, "halfnorm"))
        s = quiet(() -> selmodel(fit; type=ty)); o = S[n]
        # the estimates and the log-likelihood agree
        # (the moderator model: 3e-6 relative on its slope of 0.007, 5e-9 on the log-likelihood)
        @test same(Float64.(s.beta), fl(o["beta"]); rtol=1e-5) && same([Float64(MP.logLik(s))], fl(o["ll"]); rtol=1e-8)
        @test abs(s.tau2 - fl(o["tau2"])[1]) < 1e-6 && abs(s.delta[1] - fl(o["delta"])[1]) < 1e-5
        # the standard errors come from a Hessian at the bound: within 5 percent of R's, not to 1e-6
        rel = maximum(abs.(vcat(Float64.(s.se), Float64.(s.se_delta)) ./ vcat(fl(o["se"]), fl(o["se.delta"])) .- 1))
        worst = max(worst, rel)
        @test rel < 0.05
    end
    @info "selmodel at the bound: largest relative difference of a standard error" worst
end

# ---------------------------------------------------------------------------------------------------------------
# 7. sweep: vector arguments with one value per row of the original data, on fits made with subset (rows 3 and 8 left
#    out) that also have a missing value (row 5: yi; row 9: the moderator)
@testset "7. vector arguments on subset fits (sweep)" begin
    W = O["sweep"]
    d = D["d10"]
    T = (yi=col(d, "yi"), vi=col(d, "vi"), x=col(d, "x"), cl=col(d, "cl"), year=col(d, "year"), ni=col(d, "ni"),
         ai=col(d, "ai"), n1i=col(d, "n1i"), ci=col(d, "ci"), n2i=col(d, "n2i"))
    s10 = -[3, 8]
    lab = ["S$i" for i in 1:10]
    u10 = quiet(() -> rma(T.yi, T.vi; subset=s10, slab=lab))
    x10 = quiet(() -> rma(T.yi, T.vi; mods="~ x", data=(x=T.x,), subset=s10))
    m10 = quiet(() -> rma_mv(T.yi, T.vi; random="~ 1 | cl", data=(cl=T.cl,), subset=s10, slab=lab))
    h10 = quiet(() -> rma_mh(; measure="RR", ai=T.ai, n1i=T.n1i, ci=T.ci, n2i=T.n2i, subset=s10))
    ml10 = quiet(() -> rma(T.yi, T.vi; subset=s10, method="ML"))
    six = ["a", "b", "c", "d", "e", "f", "g", "h", "i", "j"]
    cols = ["red", "blue", "green", "orange", "purple", "black", "grey", "brown", "pink", "cyan"]
    chkf(s, o) = (r = frows(s); r.slab == strs(o["slab"]) && r.rows == fl(o["rows"]) && r.pch == fl(o["pch"]) &&
                  same(r.x, fl(o["x"]); rtol=1e-12) && (o["anno"] === nothing || r.anno == strs(o["anno"])))
    fo(x; kw...) = quiet(() -> forest(x; draw=false, kw...))
    ilabtext(s, n) = (il = [c for c in s.trace if string(c.fn) == "text" && c.args["labels"] isa AbstractVector &&
                            length(c.args["labels"]) == n && get(c.args, "pos", nothing) === nothing]; isempty(il) ? String[] : strs(il[1].args["labels"]))
    fpts(s) = (p = [c for c in s.trace if string(c.fn) == "points" && c.args["x"] isa AbstractVector && length(c.args["x"]) > 1][1];
               (pch=Float64.(collect(p.args["pch"] isa AbstractVector ? p.args["pch"] : fill(p.args["pch"], length(p.args["x"])))),
                col=strs(p.args["col"] isa AbstractVector ? p.args["col"] : fill(p.args["col"], length(p.args["x"])))))
    res = Dict{String,Bool}()
    tryok(f) = try quiet(f) catch e; @info "sweep case stops" exception=(e, catch_backtrace()); false end
    res["forest_uni_slab"] = tryok(() -> chkf(fo(u10; slab=six), W["forest_uni_slab"]))
    res["forest_uni_vec"] = tryok(() -> (s = fo(u10; ilab=T.year, pch=1:10, psize=collect(0.5:0.2:2.3), colout=cols);
                                       chkf(s, W["forest_uni_vec"]) && ilabtext(s, 7) == strs(W["forest_uni_vec"]["ilab"])))
    res["forest_mv_vec"] = tryok(() -> (s = fo(m10; slab=six, pch=1:10, ilab=T.ni);
                                      chkf(s, W["forest_mv_vec"]) && ilabtext(s, 7) == strs(W["forest_mv_vec"]["ilab"])))
    res["forest_mh_vec"] = tryok(() -> chkf(fo(h10; slab=six, pch=1:10), W["forest_mh_vec"]))
    res["forest_mods_vec"] = tryok(() -> chkf(fo(x10; slab=six, pch=1:10), W["forest_mods_vec"]))
    res["regplot_vec"] = tryok(() -> (r = regplot(x10; pch=1:10, psize=collect(1:0.1:1.9), col=cols, bg=cols, slab=six, label=[1, 4, 10], draw=false);
                                    o = W["regplot_vec"];
                                    strs(r.slab) == strs(o["slab"]) && Float64.(r.ids) == fl(o["ids"]) && Float64.(r.pch) == fl(o["pch"]) &&
                                    same(Float64.(r.psize), fl(o["psize"]); rtol=1e-12) && strs(r.col) == strs(o["col"]) &&
                                    strs(r.bg) == strs(o["bg"]) && Bool.(r.label) == Bool.(o["label"])))
    funchk(r, o; colchk=true) = same(Float64.(r.x), fl(o["rx"]); rtol=1e-9) && same(Float64.(r.y), fl(o["ry"]); rtol=1e-9) &&
                                strs(r.slab) == strs(o["slab"]) && fpts(r).pch == fl(o["pch"]) && (!colchk || fpts(r).col == strs(o["col"]))
    res["funnel_uni_vec"] = tryok(() -> funchk(funnel(u10; pch=1:10, col=cols, bg=cols, slab=six, draw=false), W["funnel_uni_vec"]))
    res["funnel_mv_vec"] = tryok(() -> funchk(funnel(m10; pch=1:10, draw=false), W["funnel_mv_vec"]; colchk=false))
    res["funnel_mods_vec"] = tryok(() -> funchk(funnel(x10; pch=1:10, col=cols, draw=false), W["funnel_mods_vec"]))
    res["baujat_symbol"] = tryok(() -> (r = baujat(u10; symbol=1:10, draw=false); o = W["baujat_symbol"];
                                      p = [c for c in r.trace if string(c.fn) == "points"][1];
                                      same(Float64.(r.x), fl(o["x"]); rtol=1e-6) && Float64.(r.ids) == fl(o["ids"]) &&
                                      Float64.(collect(p.args["pch"])) == fl(o["pch"])))
    res["labbe_vec"] = tryok(() -> (r = labbe(h10; pch=1:10, psize=collect(1:0.1:1.9), col=cols, bg=cols, draw=false); o = W["labbe_vec"];
                                  same(Float64.(r.x), fl(o["x"]); rtol=1e-10) && Float64.(r.pch) == fl(o["pch"]) &&
                                  same(Float64.(r.cex), fl(o["cex"]); rtol=1e-12) && strs(r.col) == strs(o["col"]) &&
                                  strs(r.bg) == strs(o["bg"]) && Float64.(r.ids) == fl(o["ids"])))
    l1chk(r, o) = same(Float64.(collect(rk(r, "estimate"))), fl(o["estimate"]); rtol=1e-6) &&
                  same(Float64.(collect(rk(r, "se"))), fl(o["se"]); rtol=1e-6) && strs(rk(r, "slab")) == strs(o["slab"])
    res["leave1out_cl"] = tryok(() -> l1chk(leave1out(u10; cluster=T.cl), W["leave1out_cl"]))
    res["cumul_order"] = tryok(() -> l1chk(cumul(u10; order=T.year), W["cumul_order"]))
    res["cumul_mh_order"] = tryok(() -> l1chk(cumul(h10; order=T.year), W["cumul_mh_order"]))
    res["cooks_mv_cl"] = tryok(() -> same(Float64.(collect(cooks_distance(m10; cluster=T.cl))), fl(W["cooks_mv_cl"]["v"]); rtol=1e-6))
    res["rstudent_mv_cl"] = tryok(() -> (r = rstudent(m10; cluster=T.cl); o = W["rstudent_mv_cl"];
                                       ob = rk(r, "obs"); cl = rk(r, "cluster");
                                       same(Float64.(collect(rk(ob, "z"))), fl(o["z"]); rtol=1e-6) &&
                                       same(Float64.(collect(rk(cl, "X2"))), fl(o["X2"]); rtol=1e-6)))
    res["dfbetas_mv_cl"] = tryok(() -> (r = dfbetas(m10; cluster=T.cl);
                                      v = r isa AbstractVector ? Float64.(r) : Float64.(collect(rk(r, "intrcpt")));
                                      same(v, fl(W["dfbetas_mv_cl"]["v"]); rtol=1e-6)))
    pv = [0.01, 0.2, 0.5, 0.03, 0.4, 0.04, 0.6, 0.02, 0.3, 0.07]
    res["selmodel_pval"] = tryok(() -> (s = selmodel(ml10; type="stepfun", steps=[0.05, 1], pval=pv); o = W["selmodel_pval"];
                                      same(Float64.(s.beta), fl(o["beta"]); rtol=1e-5) && same(Float64.(s.delta), fl(o["delta"]); rtol=1e-5)))
    res["selmodel_pval_len"] = errmsg(() -> selmodel(ml10; type="stepfun", steps=[0.05, 1], pval=pv[[1, 2, 4, 5, 6, 7, 9, 10]])) ==
                               W["selmodel_pval_len"]["msg"]
    @test length(res) == length(W)
    for (n, ok) in sort(collect(res))
        ok || @info "sweep case differs from R" n
        @test ok
    end
end
