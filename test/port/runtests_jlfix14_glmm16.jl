# SPDX-License-Identifier: GPL-2.0-only
# runtests_jlfix14.jl, items 4 and 5 only, for the merged tree (merge C, 16 Dec 2026). runtests_jlfix14.jl itself is untouched. It stops after its item 3
# (line 172, rma_mv(...random = ~ablat + year | grp, struct = "SPEXP") expecting an nlminb error text; the same failure on the merge-B base, unrelated to rma_glmm),
# so its items 4 and 5 are never reached. They are run here, with the changes forced by the owner ruling of 16 Dec 2026 (CM.EL ML: accurate Hessian, R's default
# numDeriv r = 16 Hessian is not copied):
#   hahn: the port does not warn "Standard errors of fixed effects appear to be unusually small" (R's r = 16 se is 5.6e-7; the port's accurate se is 0.140; across nine
#         settings of R the se runs from 5.6e-7 to 1.97e-3, owner ruling R1, docs-port/setaside_wire_hahn_cmel_16dec.json); beta and tau2 are still tested. This replaces
#         runtests_jlfix14.jl:184 and :191 for hahn.
#   lao:  se 0.32345 is R's r = 4 and pracma value (they agree to 4e-8); R's default is 0.32235 (relative gap 3.4e-3, over the 2e-3 of line 191). The se is tested against
#         R's r = 4 and pracma in runtests_cmel_accurate_hessian.jl, so it is not repeated; beta, tau2 and the warnings are still tested. This replaces :191 for lao.
# Everything else in items 4 and 5 is the original code.
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
fnum(x) = Float64[x isa Missing ? NaN : Float64(x) for x in (x isa AbstractArray ? vec(x) : x isa Tuple ? collect(x) : [x])]
strs(v) = String[string(z) for z in (v isa AbstractVector ? v : [v])]
hx(v) = Float64[parse(Float64, h) for h in (v isa AbstractVector ? v : [v])]
# NaN-aware bit equality
bitsame(a, b) = length(a) == length(b) && all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] === b[i], eachindex(a))
same(a, b; rtol, atol=1e-12) = length(a) == length(b) &&
    all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] == b[i] || (isfinite(a[i]) && isfinite(b[i]) && isapprox(a[i], b[i]; rtol=rtol, atol=atol)), eachindex(a))
lines_of(s::AbstractString) = (l = rstrip.(split(s, "\n")); a = findfirst(!isempty, l); b = findlast(!isempty, l); a === nothing ? String[] : String.(l[a:b]))
jtext(x) = lines_of(sprint(show, MIME"text/plain"(), x))
rlines(v) = lines_of(join(v isa AbstractVector ? v : [v], "\n"))
function sametext(a::Vector{String}, b::Vector{String})
    a == b && return true
    i = findfirst(j -> j > length(a) || j > length(b) || a[j] != b[j], 1:max(length(a), length(b)))
    @info "text differs" line=i jl=get(a, i, "<none>") R=get(b, i, "<none>")
    false
end
sametext(x, r) = sametext(jtext(x), rlines(r))
function warns(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = with_logger(() -> (try f() catch e; e end), lg)
    return v, String[string(r.message) for r in lg.logs]
end
emsg(r) = r isa Union{ArgumentError,ErrorException} ? r.msg : sprint(showerror, r)
mk(d) = (; (Symbol(k) => (any(z -> z isa AbstractString && !(z in ("NaN", "Inf", "-Inf")), v) ? String.(v) : fl(v)) for (k, v) in d)...)
# an R call that errors (o["ok"] false) must error with R's message here; otherwise `check` runs on the result
function same_outcome(f, o, check)
    r = try quiet(f) catch e; e end
    if !o["ok"]
        return r isa Exception && emsg(r) == o["msg"]
    end
    r isa Exception && (@info "Julia error where R has a result" msg=emsg(r); return false)
    return check(r)
end

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix14", "oracle-jlfix14.json"))
const OREF = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix14", "oracle-jlfix14-refblas.json"))

# ---------------------------------------------------------------------------------------------------------------

# ---------------------------------------------------------------------------------------------------------------
@testset "4. rma_glmm CM.EL ML: unusually small / large standard errors (merge C)" begin
    for n in ["hahn", "egger", "egger_yr", "lao", "nw", "gib", "col"]
        dn = n == "egger_yr" ? "egger" : n
        Dd = O["data4"][dn]; four = (ai=fl(Dd["ai"]), n1i=fl(Dd["n1i"]), ci=fl(Dd["ci"]), n2i=fl(Dd["n2i"]))
        kw = n == "egger_yr" ? (mods="~year", data=(year=fl(Dd["year"]),)) : NamedTuple()
        o = O["cmel"][n]
        @testset "$n" begin
            r, w = warns(() -> rma_glmm(; measure="OR", four..., model="CM.EL", kw...))
            n == "hahn" || @test w == strs(o["warnings"])
            @test same(fnum(r.beta), fl(o["beta"]); rtol=1e-5) && same(fnum(r.tau2), fl(o["tau2"]); rtol=1e-4)
            n in ("hahn", "lao") ? (@test all(isfinite, fnum(r.se)) && all(>(0), fnum(r.se))) : (@test same(fnum(r.se), fl(o["se"]); rtol=2e-3))
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "5. rma_glmm: R's scale() arithmetic; RD with a continuous moderator" begin
    mv5 = Dict("lau" => "year", "lauyr" => "yr", "nw" => "year", "li" => "year", "anand" => "year", "lee" => "year", "bcg" => "ablat")
    for n in sort(collect(keys(mv5)))
        Dd = O["data5"][n]; v = fl(Dd[mv5[n]])
        @testset "$n" begin
            @test bitsame(MP._r_scale(v), hx(O["scale"][n]["scaled"]))
            @test bitsame(hx(OREF["scale"][n]["scaled"]), hx(O["scale"][n]["scaled"]))   # scale() does not use BLAS
            @test MP._r_colmean(v) === hx(O["scale"][n]["mean"])[1]
            # sd() (only used to scale the coefficients back): bit for bit (since JLGAP4; nielweise2007$year was 1 ulp off before)
            sR = hx(O["scale"][n]["sd"])[1]
            @test MP._r_sd(v) === sR
            four = (ai=fl(Dd["ai"]), n1i=fl(Dd["n1i"]), ci=fl(Dd["ci"]), n2i=fl(Dd["n2i"]))
            r, w = warns(() -> rma_glmm(; measure="RD", four..., mods="~" * mv5[n], data=(; Symbol(mv5[n]) => v)))
            b = OREF["rd"][n]
            # the warnings follow R with its reference BLAS (the LINPACK least-squares step, JLFIX13); R with vecLib
            # differs on lau, lauyr and li
            @test w == strs(b["warnings"])
            if b["ok"]
                @test same(fnum(r.beta), fl(b["beta"]); rtol=1e-6) && same(fnum(r.se), fl(b["se"]); rtol=1e-6) && same(fnum(r.tau2), fl(b["tau2"]); rtol=1e-6)
            else
                @test r isa Exception && emsg(r) == b["msg"]
            end
        end
    end
    # 40 random columns: scale(), colMeans() and sd() bit for bit (sd() since JLGAP4: R's loop multiplies and adds
    # plainly for the first 8 * floor(n / 8) squared deviations and fuses them for the last n mod 8)
    nsd = 0; nall = 0
    for o in O["scalerand"]
        v = hx(o["v"])
        @test bitsame(MP._r_scale(v), hx(o["scaled"]))
        @test MP._r_colmean(v) === hx(o["mean"])[1]
        s = MP._r_sd(v); sR = hx(o["sd"])[1]
        @test s === sR
        nall += 1; nsd += (s === sR)
    end
    @test nsd == nall == 40
end

