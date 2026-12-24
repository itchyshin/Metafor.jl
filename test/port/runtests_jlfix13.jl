# SPDX-License-Identifier: GPL-2.0-only
# JLFIX13, each item against fresh R 5.3-4 output (oracle_jlfix13/, make_jlfix13.R and make_jlfix13_refblas.R):
#   1. rma_glmm(model="CM.EL"): the Hessian of the fixed-effect (and saturated) model is the exact observed information
#      (sum of the noncentral hypergeometric variances), compared with the exact value computed in R by enumeration
#      and with R's own numDeriv Hessian at r = 4; R's default (r = 16) is dominated by rounding noise (COMPATIBILITY.md)
#   2. rma_mv(beta=...): REML BIC / AICc count only the estimated coefficients (R: p <- sum(beta.est))
#   3. rma_glmm(measure="RD") with a moderator: the warnings, which turn on the rounding of fitted probabilities that are
#      0 in exact arithmetic; glm.fit's least-squares step follows R with its reference BLAS
#   4. collation: 'l' / 'L' followed by U+00B7 weighs as U+0140 / U+013F (ICU root contraction; R 4.6.0, ICU 78.1)
#   5. confint(<rma.ls fit with optbeta=TRUE>) stops as in R; llplot(measure="OR") with ai/n1i/ci/n2i
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix13.jl

using Test, Logging
using LinearAlgebra: I as Id
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
fnum(x) = Float64[x isa Missing ? NaN : Float64(x) for x in (x isa AbstractArray ? vec(x) : [x])]
same(a, b; rtol) = length(a) == length(b) &&
    all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] == b[i] || (isfinite(a[i]) && isfinite(b[i]) && isapprox(a[i], b[i]; rtol=rtol, atol=1e-12)), eachindex(a))
strs(v) = String[string(z) for z in (v isa AbstractVector ? v : [v])]
lines_of(s::AbstractString) = (l = rstrip.(split(s, "\n")); a = findfirst(!isempty, l); b = findlast(!isempty, l); a === nothing ? String[] : String.(l[a:b]))
jtext(x) = lines_of(sprint(show, MIME"text/plain"(), x))
rlines(v) = lines_of(join(v isa AbstractVector ? v : [v], "\n"))
function sametext(x, r)
    a = jtext(x); b = rlines(r)
    a == b && return true
    i = findfirst(j -> j > length(a) || j > length(b) || a[j] != b[j], 1:max(length(a), length(b)))
    @info "text differs" line=i jl=get(a, i, "<none>") R=get(b, i, "<none>")
    false
end
# text with numbers compared at a tolerance (rtol, plus half a unit of the 4th decimal); other tokens exact
function sametext_tol(x, r; rtol)
    a = jtext(x); b = rlines(r)
    length(a) == length(b) || (@info "text length differs" jl=length(a) R=length(b); return false)
    for (la, lb) in zip(a, b)
        ta = split(la); tb = split(lb)
        ok = length(ta) == length(tb) && all(zip(ta, tb)) do (u, v)
            u == v && return true
            nu = tryparse(Float64, rstrip(u, [',', ';'])); nv = tryparse(Float64, rstrip(v, [',', ';']))
            (nu === nothing || nv === nothing) && return false
            abs(nu - nv) <= rtol * max(abs(nu), abs(nv)) + 5e-4
        end
        ok || (@info "text differs" jl=la R=lb; return false)
    end
    true
end
function warns(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = with_logger(() -> (try f() catch e; e end), lg)
    return v, String[string(r.message) for r in lg.logs]
end
emsg(r) = r isa Union{ArgumentError,ErrorException} ? r.msg : sprint(showerror, r)
nm(v) = Union{Missing,Float64}[isnan(z) ? missing : z for z in fl(v)]

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix13", "oracle-jlfix13.json"))
const OREF = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix13", "oracle-jlfix13-refblas.json"))

# ---------------------------------------------------------------------------------------------------------------
@testset "1. rma_glmm CM.EL: exact Hessian" begin
    @test O["version"] == "5.3.4"
    D = O["data1"]
    four(n) = (ai=nm(D[n]["ai"]), n1i=nm(D[n]["n1i"]), ci=nm(D[n]["ci"]), n2i=nm(D[n]["n2i"]))
    CE(n; kw...) = () -> rma_glmm(; measure="OR", four(n)..., model="CM.EL", kw...)
    calls = Dict("li" => CE("li"; method="FE"), "bcg" => CE("bcg"; method="FE"),
                 "bcgm" => CE("bcg"; method="FE", mods="~ablat", data=(ablat=fl(D["bcg"]["ablat"]),)),
                 "nw" => CE("nw"; method="FE"), "yusuf" => CE("yusuf"; method="FE"), "hine" => CE("hine"; method="FE"),
                 "egger" => CE("egger"; method="FE"), "anand" => CE("anand"; method="FE"),
                 "liML" => CE("li"), "bcgML" => CE("bcg"))
    for name in sort(collect(keys(calls)))
        o = O["cmel"][name]
        @testset "$name" begin
            r, w = warns(calls[name])
            # egger: R's default Hessian is not positive definite (rounding noise), so R warns "Choleski factorization
            # of Hessian failed..." and "Cannot invert the Hessian for the QM-test." and reports se NA; with the exact
            # Hessian (or R's own with r = 4) there is nothing to warn about
            @test w == (name == "egger" ? String[] : strs(o["warnings"]))
            # beta: R's nlminb stops near the maximum (this version: exact Newton, gradient below 1e-10); measured up to
            # 1.9e-5 standard errors (dat.anand1999), so 1e-4 standard errors; the log-likelihood here is never below R's
            @test all(abs.(fnum(r.beta) .- fl(o["beta"])) .<= 1e-4 .* fl(o["se_r4"]))
            @test same(fnum(r.fit_stats.ML[1]), fl(o["llML"]); rtol=1e-8)
            @test r.fit_stats.ML[1] >= fl(o["llML"])[1] - 1e-9
            @test r.parms == Int(fl(o["parms"])[1])
            if haskey(o, "se_exact")
                # the exact observed information (R, enumeration): 1e-6 (measured 3e-8 at most: beta to 1e-7)
                @test same(fnum(r.se), fl(o["se_exact"]); rtol=1e-6)
                # R's own numDeriv Hessian with r = 4 equals the exact value to 1e-8 on these fits
                @test same(fnum(r.se), fl(o["se_r4"]); rtol=1e-6)
                # QE (Wald test of the saturated model, its Hessian exact as well) against R with r = 4: 5e-6 measured,
                # except bcgm (mods = ~ablat, 14 parameters), 4.9e-4, where R's r = 4 Hessian itself is not exact
                @test same(fnum(r.QE_Wld), fl(o["QE_r4"]); rtol=name == "bcgm" ? 1e-3 : 2e-5)
            else
                # ML fits: the Hessian is still numDeriv's (r = 16) of the integrate()-based objective; R's r = 16 and r = 4
                # values differ by 8e-4 (li) and 3e-5 (bcg); this version lies between them
                @test same(fnum(r.tau2), fl(o["tau2"]); rtol=2e-4)
                @test same(fnum(r.se), fl(o["se"]); rtol=2e-3)
                @test same(fnum(r.se), fl(o["se_r4"]); rtol=2e-3)
            end
        end
    end
    # R's default (r = 16) is wrong on dat.li2007 (0.01964 against the exact 0.0272764): recorded, not followed
    @test abs(fl(O["cmel"]["li"]["se"])[1] / fl(O["cmel"]["li"]["se_exact"])[1] - 1) > 0.25
    # RR / RD with CM.EL: R's error after the 'experimental' warning
    bcg = four("bcg")
    for (nmz, meas) in (("rr", "RR"), ("rd", "RD"))
        o = O["cmel_err"][nmz]
        r, w = warns(() -> rma_glmm(; measure=meas, bcg..., model="CM.EL"))
        @test r isa Exception && emsg(r) == o["msg"]
        @test w == strs(o["warnings"])
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "2. rma_mv(beta=...): fit statistics" begin
    D = O["data2"]
    as = (yi=fl(D["as"]["yi"]), vi=fl(D["as"]["vi"]), study=fl(D["as"]["study"]), esid=fl(D["as"]["esid"]),
          deltype=strs(D["as"]["deltype"]), year=fl(D["as"]["year"]))
    dk = (yi=fl(D["dk"]["yi"]), vi=fl(D["dk"]["vi"]), district=fl(D["dk"]["district"]), school=fl(D["dk"]["school"]), year=fl(D["dk"]["year"]))
    db = (yi=fl(D["db"]["yi"]), outcome=strs(D["db"]["outcome"]), trial=fl(D["db"]["trial"]))
    V = reshape(fl(D["db"]["V"]), 10, 10)
    eb = (yi=fl(D["eb"]["yi"]), vi=fl(D["eb"]["vi"]), trial=fl(D["eb"]["trial"]), ablat=fl(D["eb"]["ablat"]), year=fl(D["eb"]["year"]))
    calls = Dict(
        "b1" => () -> rma_mv("yi", "vi"; mods="~deltype", random="~1|study/esid", data=as, beta=[NaN, 0.0, NaN]),
        "b2" => () -> rma_mv("yi", "vi"; mods="~deltype", random="~1|study/esid", data=as, beta=[NaN, 0.0, NaN], method="ML"),
        "b3" => () -> rma_mv("yi", "vi"; mods="~year", random="~1|district/school", data=dk, beta=[NaN, 0.01], method="ML"),
        "b4" => () -> rma_mv("yi", V; mods="~outcome-1", random="~outcome|trial", struct_="UN", data=db, beta=[NaN, 0.3]),
        "b5" => () -> rma_mv("yi", "vi"; mods="~deltype + year", random="~1|study/esid", data=as, beta=[NaN, 0.0, NaN, 0.0], optbeta=true),
        "b6" => () -> rma_mv("yi", "vi"; mods="~ablat + year", random="~1|trial", data=eb, beta=[NaN, NaN, 0.0], method="ML"),
        "b7" => () -> rma_mv("yi", "vi"; mods="~ablat + year", random="~1|trial", data=eb, beta=[NaN, -0.03, 0.0]))
    for name in sort(collect(keys(calls)))
        o = O["mv"][name]
        @testset "$name" begin
            r, w = warns(calls[name])
            @test w == strs(o["warnings"])
            # b3 and b7 lie on flat ridges (se of the intercept 67 and 24): beta to 1e-6 standard errors; the
            # log-likelihoods agree to 3e-10 (b7: this version's is higher)
            sev = fl(o["se"]); bj = fnum(r.beta); br = fl(o["beta"])
            @test all(i -> isnan(sev[i]) ? bj[i] == br[i] : abs(bj[i] - br[i]) <= max(1e-6 * abs(br[i]), 1e-6 * sev[i]), eachindex(br))
            @test same(fnum(r.se), sev; rtol=2e-4)
            @test r.parms == Int(fl(o["parms"])[1])
            # all five ML and all five REML statistics (logLik, deviance, AIC, BIC, AICc)
            @test same(fnum(r.fit_stats.ML), fl(o["fitML"]); rtol=1e-6)
            @test same(fnum(r.fit_stats.REML), fl(o["fitREML"]); rtol=1e-6)
            @test name == "b3" ? sametext_tol(r, o["text"]; rtol=1e-5) : sametext(r, o["text"])
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "3. rma_glmm RD with a moderator: warnings" begin
    D = O["data3"]
    eg = (ai=fl(D["egger"]["ai"]), n1i=fl(D["egger"]["n1i"]), ci=fl(D["egger"]["ci"]), n2i=fl(D["egger"]["n2i"]), year=fl(D["egger"]["year"]))
    la = (ai=fl(D["lao"]["ai"]), n1i=fl(D["lao"]["n1i"]), ci=fl(D["lao"]["ci"]), n2i=fl(D["lao"]["n2i"]), age=strs(D["lao"]["age"]))
    li = (ai=fl(D["li"]["ai"]), n1i=fl(D["li"]["n1i"]), ci=fl(D["li"]["ci"]), n2i=fl(D["li"]["n2i"]))
    calls = Dict(
        "rd1" => () -> rma_glmm(; measure="RD", ai=eg.ai, n1i=eg.n1i, ci=eg.ci, n2i=eg.n2i, mods="~year", data=(year=eg.year,)),
        "rd2" => () -> rma_glmm(; measure="RD", ai=la.ai, n1i=la.n1i, ci=la.ci, n2i=la.n2i, mods="~age", data=(age=la.age,)),
        "rd3" => () -> rma_glmm(; measure="RD", li..., method="FE"))
    @test occursin("libRblas.0", OREF["blas"])
    for name in sort(collect(keys(calls)))
        @testset "$name" begin
            r, w = warns(calls[name])
            oref = OREF["rd"][name]; odef = O["rd"][name]
            # R with its reference BLAS: messages and warnings exact
            @test w == strs(oref["warnings"])
            oref["ok"] ? (@test !(r isa Exception)) : (@test r isa Exception && emsg(r) == oref["msg"])
            # R with Apple's vecLib BLAS: the same, except rd2 (dat.laopaiboon2015), where vecLib's rounding leaves the
            # one fitted probability that is 0 in exact arithmetic at +5.6e-17 (reference BLAS: -5.6e-17), so glm.fit
            # accepts the saturated model and warns "fitted probabilities numerically 0 or 1" instead
            if name == "rd2"
                @test w[2] != strs(odef["warnings"])[2]
            else
                @test w == strs(odef["warnings"])
            end
            odef["ok"] || @test emsg(r) == odef["msg"]
        end
    end
    # R's least-squares step (dqrdc2/dqrsl with the reference BLAS), bit for bit: the fitted value of the zero cell
    # after the first IRLS step of the saturated model (R 4.6.0 with libRblas.0.dylib, JLFIX13.md)
    for (d, X, want) in ((eg, hcat(ones(16), eg.year), [7.8973286243844143e-15]),
                         (li, ones(length(li.ai), 1), [-1.3036237526881570e-17, -2.0816681711721685e-17]))
        k = length(d.ai)
        x = vec(permutedims(hcat(d.ai, d.ci))); n = vec(permutedims(hcat(d.n1i, d.n2i)))
        g1 = repeat([1.0, 0.0], k)
        sd = kron(Matrix{Float64}(Id, k, k), ones(2, 1))
        Dm = hcat(repeat(X; inner=(2, 1)) .* g1, sd, sd .* g1)
        y = x ./ n; ms = (n .* y .+ 0.5) ./ (n .+ 1); w = sqrt.(n ./ (ms .* (1 .- ms)))
        keep = findall(.!MP._redundant(Dm))
        coef, _ = MP._gl_dqrls(Dm[:, keep] .* w, (ms .+ (y .- ms)) .* w)
        eta = MP._ref_dgemv(Dm[:, keep], coef)
        @test eta[x .== 0] == want
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "4. collation: l and L followed by U+00B7" begin
    C = O["coll"]
    @test O["icu"] == "78.1"
    for (s, srt) in (("S1", "sort1"), ("S2", "sort2"), ("S3", "sort3"))
        @test sort(strs(C[s]); lt=MP.Reshape._collate_lt) == strs(C[srt])
    end
    for e in C["eq"]
        @test sign(MP.Reshape._collate_cmp(e["a"], e["b"])) == e["cmp"] || (e["cmp"] == 0 && MP.Reshape._coll_levels(e["a"]) == MP.Reshape._coll_levels(e["b"]))
    end
    # factor levels (R: levels(factor(x))) follow the same order
    @test MP.Reshape._sort_unique(strs(C["S3"])) == strs(C["sort3"])
end

# ---------------------------------------------------------------------------------------------------------------
@testset "5. confint(<optbeta fit>), llplot with n1i / n2i" begin
    D = O["data5"]
    dat = (yi=fl(D["yi"]), vi=fl(D["vi"]), ablat=fl(D["ablat"]))
    rls = quiet(() -> rma("yi", "vi"; mods="~ablat", scale="~ablat", data=dat, optbeta=true))
    rls2 = quiet(() -> rma("yi", "vi"; scale="~ablat", data=dat, optbeta=true))
    calls = Dict("c1" => () -> confint(rls), "c2" => () -> confint(rls2; fixed=true), "c3" => () -> confint(rls; alpha=2),
                 "c4" => () -> confint(rls; parm=1), "c5" => () -> confint(rls; xlim=[1, 2, 3]))
    for name in sort(collect(keys(calls)))
        o = O["confint"][name]
        @testset "$name" begin
            r, w = warns(calls[name])
            @test !o["ok"]
            @test r isa Exception && emsg(r) == o["msg"]
            @test w == strs(o["warnings"])
        end
    end
    D1 = O["data1"]
    four(n) = (ai=fl(D1[n]["ai"]), n1i=fl(D1[n]["n1i"]), ci=fl(D1[n]["ci"]), n2i=fl(D1[n]["n2i"]))
    lcalls = Dict(
        "l1" => () -> MP.llplot("OR"; four("bcg")..., draw=false),
        "l2" => () -> MP.llplot("OR"; four("li")..., xlim=[-3, 3], level=90, draw=false),
        "l3" => () -> MP.llplot("OR"; four("egger")..., subset=[2, 4, 6, 8, 10], scale=false, xvals=300, draw=false),
        "l4" => () -> MP.llplot("OR"; ai=[2.0, 5, NaN, 9], n1i=[20.0, 50, 30, 40], ci=[3.0, 1, 4, 8], di=[22.0, 49, 26, 32], draw=false),
        "l5" => () -> MP.llplot("OR"; ai=[2.0, 5, 7], bi=[18.0, 45, 23], n1i=[20.0, 50, 31], ci=[3.0, 1, 4], n2i=[25.0, 50, 30], draw=false),
        "l6" => () -> MP.llplot("OR"; ai=[2.0, 5, 7], n1i=[20.0, 50, 31], ci=[3.0, 1, 4], draw=false),
        "l7" => () -> MP.llplot("OR"; ai=[2.0, 5, 7], bi=[18.0, NaN, 23], n1i=[20.0, 50, 30], ci=[3.0, 1, 4], n2i=[25.0, 50, 30], draw=false))
    for name in sort(collect(keys(lcalls)))
        o = O["llplot"][name]
        @testset "$name" begin
            r, w = warns(lcalls[name])
            @test w == strs(o["warnings"])
            if o["ok"]
                @test !(r isa Exception)
                got = vec(r.lls); want = fl(o["lls"])
                @test length(got) == length(want)
                @test same(got, want; rtol=1e-10)
            else
                @test r isa Exception && emsg(r) == o["msg"]
            end
        end
    end
end
