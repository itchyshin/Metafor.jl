# SPDX-License-Identifier: GPL-2.0-only
# JLGAP4 (core): each item against fresh R 5.3-4 output (oracle_jlgap4/, made by make_jlgap4.R on R 4.6.0, arm64):
#   1. sd(), var() and mean() of R, bit for bit (the first 8 * floor(n / 8) squared deviations plain, the rest fused)
#   2. rma(scale=, optimizer = "optim" with Nelder-Mead / BFGS / CG / L-BFGS-B, also as a method name), also with optbeta
#   3. rma(scale=, link="identity", optimizer="solnp") (Rsolnp)
#   4. R's "Please install the 'x' package" errors for the optimizers whose package is missing on the oracle machine
#   5. rma.mv(optimizer = "optim" / "L-BFGS-B" ...) and R's convergence messages
#   6. predict() and ranef() of rma.mv fits with struct GEN / GDIAG (no prediction interval; ranef is a matrix)
#   7. predict(newmods=) on rma.mv(beta=) fits (R's errors)
#   8. llplot("GEN", subset=) stops as R does
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlgap4.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap4", "oracle-jlgap4.json"))
hx(v) = Float64[(z isa AbstractString && z in ("NaN", "NA")) ? NaN : parse(Float64, z) for z in (v isa AbstractVector ? v : [v])]
sv(v) = v === nothing ? String[] : String[string(z) for z in (v isa AbstractVector ? v : [v])]
colv(c) = (c isa AbstractVector && !isempty(c) && c[1] isa AbstractString && !occursin(r"^-?0x", c[1]) && !(c[1] in ("NaN", "NA"))) ? String.(c) : hx(c)
mkdata(d) = (; (Symbol(k) => colv(v) for (k, v) in d)...)
emsg(r) = r isa Union{ArgumentError,ErrorException} ? r.msg : sprint(showerror, r)
function warns(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = with_logger(() -> (try f() catch e; e end), lg)
    return v, String[string(r.message) for r in lg.logs]
end
reld(a, b) = maximum(abs.((Float64.(a) .- Float64.(b)) ./ max.(abs.(Float64.(b)), 1e-8)))

# ---------------------------------------------------------------------------------------------------------------
@testset "1. sd(), var(), mean() of R, bit for bit" begin
    nsd = 0; nvar = 0; nmean = 0
    for o in O["sdmean"]
        v = hx(o["v"])
        nsd += MP._r_sd(v) === hx(o["sd"])[1]
        nvar += MP._r_var(v) === hx(o["var"])[1]
        nmean += MP._r_mean(v) === hx(o["mean"])[1]
    end
    n = length(O["sdmean"])
    @test nsd == n
    @test nvar == n
    @test nmean == n
end

# ---------------------------------------------------------------------------------------------------------------
LSD = Dict(k => mkdata(v) for (k, v) in O["ls_data"])
fm(s) = s == "~1" ? nothing : s
# id => (dataset, mods, scale, control, method, extra kwargs)
LS = Dict(
 "a1" => ("bcg", "~ablat", "~ablat", Dict("optimizer" => "optim", "optmethod" => "L-BFGS-B"), "REML", (;)),
 "a2" => ("rb", "~I(year-1976)", "~I(weeks)", Dict("optimizer" => "L-BFGS-B"), "ML", (;)),
 "a3" => ("bd", "~1", "~I(length/100)", Dict("optimizer" => "optim", "optmethod" => "Nelder-Mead"), "REML", (;)),
 "a4" => ("nm", "~I(n1i/10)", "~I(n1i/10)", Dict("optimizer" => "BFGS"), "REML", (;)),
 "a5" => ("mo", "~I(year-2000)", "~I(ni/100)", Dict("optimizer" => "optim", "optmethod" => "CG"), "ML", (;)),
 "a6" => ("cl", "~1", "~I(ai/10)", Dict("optimizer" => "optim", "optmethod" => "BFGS", "reltol" => 1e-12), "REML", (;)),
 "a7" => ("bcg", "~1", "~I(year-1966)", Dict("optimizer" => "optim", "optmethod" => "L-BFGS-B", "factr" => 1e5), "REML", (;)),
 "a8" => ("rb", "~1", "~I(year-1976)", Dict("optimizer" => "Nelder-Mead", "maxit" => 800), "ML", (;)),
 "a9" => ("bcg", "~ablat", "~ablat", Dict("optimizer" => "optim", "optmethod" => "BFGS", "maxit" => 3), "REML", (;)),
 "a10" => ("bcg", "~ablat", "~ablat", Dict("optimizer" => "optim", "optmethod" => "L-BFGS-B", "maxit" => 2), "REML", (;)),
 "a11" => ("bcg", "~ablat", "~ablat", Dict("optimizer" => "optim", "optmethod" => "Nelder-Mead", "maxit" => 10), "REML", (;)),
 "b1" => ("bcg", "~ablat", "~ablat", Dict("optimizer" => "optim", "optmethod" => "BFGS"), "REML", (optbeta=true,)),
 "b2" => ("rb", "~I(year-1976)", "~I(year-1976)", Dict("optimizer" => "Nelder-Mead", "maxit" => 2000), "ML", (optbeta=true,)),
 "b3" => ("bd", "~I(length/100)", "~I(length/100)", Dict("optimizer" => "L-BFGS-B"), "REML", (optbeta=true,)),
 "b4" => ("nm", "~1", "~I(n1i/10)", Dict("optimizer" => "optim", "optmethod" => "CG", "maxit" => 500), "REML", (optbeta=true,)),
 "b5" => ("mo", "~I(year-2000)", "~I(ni/100)", Dict("optimizer" => "BFGS"), "ML", (optbeta=true,)),
 "c1" => ("bcg", "~1", "~ablat", Dict("optimizer" => "solnp"), "REML", (link="identity",)),
 "c2" => ("rb", "~1", "~I(year-1976)", Dict("optimizer" => "solnp"), "ML", (link="identity",)),
 "c3" => ("bd", "~I(length/100)", "~I(length/100)", Dict("optimizer" => "solnp"), "REML", (link="identity",)),
 "c4" => ("nm", "~1", "~I(n1i/10)", Dict("optimizer" => "solnp", "tol" => 1e-9), "REML", (link="identity",)),
 "c5" => ("mo", "~1", "~I(ni/100)", Dict("optimizer" => "solnp"), "ML", (link="identity",)),
 "c6" => ("bcg", "~ablat", "~ablat", Dict("optimizer" => "solnp"), "REML", (link="identity", optbeta=true)),
 "d1" => ("bcg", "~1", "~ablat", Dict("optimizer" => "hjk"), "REML", (;)),
 "d2" => ("bcg", "~1", "~ablat", Dict("optimizer" => "nmk"), "REML", (;)),
 "d3" => ("bcg", "~1", "~ablat", Dict("optimizer" => "lbfgsb3c"), "REML", (;)),
 "d4" => ("bcg", "~1", "~ablat", Dict("optimizer" => "BBoptim"), "REML", (;)),
 "d5" => ("bcg", "~1", "~ablat", Dict("optimizer" => "Rvmmin"), "REML", (;)),
 "d6" => ("bcg", "~1", "~ablat", Dict("optimizer" => "Rcgmin"), "REML", (;)))

const OBS = Dict{String,Float64}()
# the tolerance of a case is the stopping-point noise of R itself for that case (measured in make_jlgap4.R's note:
# a relative change of 1e-13 in vi moves R's alpha by up to 4e-6 (c1) and, for CG, by 7e-5 (b4))
const TOLS = Dict("b4" => 1e-3, "c1" => 1e-5, "c3" => 1e-5, "c6" => 1e-3, "b1" => 1e-5)
function check_fit(r, o; id)
    tol = get(TOLS, id, 1e-6)
    if !o["ok"]
        @test r isa Exception && emsg(r) == o["msg"]
        return
    end
    if r isa Exception
        @info "Julia error where R has a fit" id msg=emsg(r)
        @test false
        return
    end
    d = [reld(r.beta, hx(o["beta"])), reld(r.alpha, hx(o["alpha"])), reld(r.tau2, hx(o["tau2"]))]
    # se: NaN where R has NA (the Hessian could not be inverted)
    sR = hx(o["se"]); sJ = Float64.(r.se)
    @test all(isnan.(sR) .== isnan.(sJ))
    ok = .!isnan.(sR) .& .!isnan.(sJ)
    any(ok) && push!(d, reld(sJ[ok], sR[ok]))
    OBS[id] = maximum(d)
    @test maximum(d) <= tol
end

@testset "2-4. rma(scale=) with R's optim methods, solnp and the missing-package errors" begin
    for id in sort(collect(keys(LS)); by=s -> (s[1], parse(Int, s[2:end])))
        ds, mods, sc, ctl, meth, kw = LS[id]
        o = O["ls"][id]
        @testset "$id" begin
            r, w = warns(() -> rma("yi", "vi"; data=LSD[ds], mods=fm(mods), scale=sc, method=meth, control=ctl, kw...))
            # R's own warnings (the Hessian one) are compared as a set; Julia may add none
            @test sort(w) == sort(sv(o["warnings"]))
            check_fit(r, o; id=id)
        end
    end
    @info "largest relative difference per case (beta, alpha, tau2, se)" OBS
end

# ---------------------------------------------------------------------------------------------------------------
KO = mkdata(O["mv_data"]["ko"]); AS = mkdata(O["mv_data"]["as2"]); KA = mkdata(O["mv_data"]["ka"])
MV = Dict(
 "m1" => () -> rma_mv("yi", "vi"; random="~1|district/school", data=KO, control=Dict("optimizer" => "optim", "optmethod" => "L-BFGS-B")),
 "m2" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~1|study/esid", data=AS, control=Dict("optimizer" => "L-BFGS-B")),
 "m3" => () -> rma_mv("yi", "vi"; random="~1|study/esid", data=AS, method="ML", control=Dict("optimizer" => "optim", "optmethod" => "Nelder-Mead", "maxit" => 1000)),
 "m4" => () -> rma_mv("yi", "vi"; random="~1|district/school", data=KO, control=Dict("optimizer" => "BFGS")),
 "m5" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~1|district/school", data=KO, method="ML", control=Dict("optimizer" => "optim", "optmethod" => "CG", "maxit" => 500)),
 "m6" => () -> rma_mv("yi", "vi"; random="~1|study/esid", data=AS, control=Dict("optimizer" => "optim", "optmethod" => "L-BFGS-B", "factr" => 1e5, "pgtol" => 1e-8)),
 "m7" => () -> rma_mv("yi", "vi"; random="~1|district/school", data=KO, control=Dict("optimizer" => "optim", "optmethod" => "L-BFGS-B", "maxit" => 2)),
 "m8" => () -> rma_mv("yi", "vi"; random="~1|district/school", data=KO, control=Dict("optimizer" => "hjk")),
 "m9" => () -> rma_mv("yi", "vi"; random="~1|district/school", data=KO, control=Dict("optimizer" => "lbfgsb3c")),
 "m10" => () -> rma_mv("yi", "vi"; random="~1|district/school", data=KO, control=Dict("optimizer" => "BBoptim")),
 "m11" => () -> rma_mv("yi", "vi"; random="~1|district/school", data=KO, control=Dict("optimizer" => "Rcgmin")))
@testset "5. rma.mv with optim / L-BFGS-B and R's optimizer errors" begin
    for id in sort(collect(keys(MV)); by=s -> parse(Int, s[2:end]))
        o = O["mv"][id]
        @testset "$id" begin
            r, w = warns(MV[id])
            if !o["ok"]
                @test r isa Exception && emsg(r) == o["msg"]
            else
                @test !(r isa Exception)
                if !(r isa Exception)
                    @test reld(r.beta, hx(o["beta"])) <= 1e-6
                    @test reld(r.se, hx(o["se"])) <= 1e-5
                    @test maximum(abs.(r.sigma2 .- hx(o["sigma2"]))) <= 1e-6 * max(1.0, maximum(abs.(hx(o["sigma2"]))))
                end
            end
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------
GEN = Dict(
 "p1" => () -> rma_mv("yi", "vi"; random="~yrc|district", struct_="GEN", data=KO),
 "p2" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~yrc|district", struct_="GEN", data=KO),
 "p3" => () -> rma_mv("yi", "vi"; mods="~outcome-1", random="~outcome|study", struct_="GEN", data=KA, method="ML"),
 "p4" => () -> rma_mv("yi", "vi"; random="~yrc||district", struct_="GDIAG", data=KO),
 "p5" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~yrc|district", struct_="GEN", data=KO, method="ML", test="t"),
 "p6" => () -> rma_mv("yi", "vi"; random="~outcome||study", struct_="GDIAG", data=KA, method="ML", test="t"))
@testset "6. predict() and ranef() of GEN / GDIAG fits" begin
    for id in sort(collect(keys(GEN)))
        o = O["gen"][id]
        @testset "$id" begin
            r = with_logger(GEN[id], NullLogger())
            p = predict(r)
            # p5 sits on the rho = -1 boundary: R's own nlminb and BFGS fits differ by 1.5e-5 in tau2 there, so an absolute 1e-6 floor is used
            @test (reld(p.pred, hx(o["pred"])) <= 1e-5 || maximum(abs.(p.pred .- hx(o["pred"]))) <= 1e-6) &&
                  (reld(p.se, hx(o["se"])) <= 1e-4 || maximum(abs.(p.se .- hx(o["se"]))) <= 1e-6)
            @test reld(p.ci_lb, hx(o["ci.lb"])) <= 1e-4 || maximum(abs.(p.ci_lb .- hx(o["ci.lb"]))) <= 1e-6
            # R: no pi.lb, pi.ub, cr.lb, cr.ub, pi.se (the names of the list are R's, minus the ones Julia does not keep)
            @test p.pi_lb === nothing && p.pi_ub === nothing
            @test !haskey(p, :pi_lb) && !(:pi_lb in propertynames(p)) && !(:pi_se in propertynames(p)) && !(:cr_lb in propertynames(p))
            @test !(:tau2_level in propertynames(p)) && !(:gamma2_level in propertynames(p))
            @test (:ddf in propertynames(p)) == ("ddf" in o["pnames"]) && (:pi_ddf in propertynames(p)) == ("pi.ddf" in o["pnames"])
            @test p.pi_dist == o["pi.dist"]
            as = MP.as_data_frame(p)
            @test !("pi.lb" in String.(MP.names(as))) && !("pi_lb" in String.(MP.names(as)))
            # ranef: a numeric matrix with dimnames
            rf = ranef(r)
            @test rf isa MP.RArray && ndims(rf) == 2 && o["rclass"] == ["matrix", "array"]
            @test collect(size(rf)) == Int.(o["rdim"])
            @test String.(rf.dimnames[1]) == String.(o["rrn"]) && String.(rf.dimnames[2]) == String.(o["rcn"])
            @test maximum(abs.(vec(rf.data) .- hx(o["rval"]))) <= 1e-5 * max(1.0, maximum(abs.(hx(o["rval"]))))
        end
    end
end

BETA = Dict(
 "q1" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~1|district/school", data=KO, beta=[0.1, NaN]),
 "q2" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~1|district/school", data=KO, beta=[NaN, 0.2], test="t"),
 "q3" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~1|study/esid", data=AS, beta=[0.2, NaN]),
 "q4" => () -> rma_mv("yi", "vi"; mods="~yrc", random="~yrc|district", struct_="GEN", data=KO, beta=[0.1, NaN]),
 "q5" => () -> rma_mv("yi", "vi"; mods="~yrc+deltype", random="~1|study/esid", data=AS, beta=[0.2, NaN, NaN, NaN], test="t"))
NMODS = Any[1, [0.0, 1.0], reshape([1.0, 2.0], :, 1), [1.0, 2.0], [1.0 0.0; 1.0 1.0], [0.5, 1.0, 2.0]]
@testset "7. predict(newmods=) on rma.mv(beta=) fits stops as R does" begin
    for id in sort(collect(keys(BETA)))
        r = with_logger(BETA[id], NullLogger())
        for j in eachindex(NMODS)
            o = O["beta"][id][j]
            e = try predict(r; newmods=NMODS[j]); nothing catch ex; ex end
            @testset "$id newmods $j" begin
                if o["ok"]
                    @test e === nothing
                else
                    @test e isa Exception && emsg(e) == o["msg"]
                end
            end
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------
RB = mkdata(O["ls_data"]["rb"])
LL = Dict(
 "l1" => () -> llplot("GEN"; yi="yi", vi="vi", data=RB, subset=1:10, xvals=50, xlim=[-1, 1], draw=false),
 "l2" => () -> llplot("GEN"; yi=RB.yi, vi=RB.vi, subset=[2, 4, 6], xvals=40, draw=false),
 "l3" => () -> llplot("GEN"; yi="yi", vi="vi", data=RB, subset=RB.yi .> 0, xvals=30, draw=false),
 "l4" => () -> llplot("GEN"; yi="yi", vi="vi", data=RB, subset=1:5, lty=[1, 2], xvals=30, draw=false),
 "l5" => () -> llplot("GEN"; yi="yi", vi="vi", data=RB, subset=1:5, col=["red", "blue", "green"], xvals=30, draw=false),
 "l6" => () -> llplot("GEN"; yi="yi", vi="vi", data=RB, subset=[1, 99], xvals=30, draw=false),
 "l7" => () -> llplot("GEN"; yi="yi", vi="vi", data=RB, xvals=30, lty=2, draw=false))
@testset "8. llplot(GEN, subset=) as R" begin
    for id in sort(collect(keys(LL)))
        o = O["ll"][id]
        e = try with_logger(LL[id], NullLogger()); nothing catch ex; ex end
        @testset "$id" begin
            if o["ok"]
                @test e === nothing
            else
                @test e isa Exception && emsg(e) == o["msg"]
            end
        end
    end
end
