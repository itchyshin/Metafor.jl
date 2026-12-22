# SPDX-License-Identifier: GPL-2.0-only
# JLFIX15, each item against fresh R 5.3-4 output (oracle_jlfix15/, make_jlfix15_conv.R and make_jlfix15_stepcon.R):
#   1. conv_fivenum(method = "qe" / "bc" / "mln" / "blue"): translations of estmeansd 1.0.1 and metaBLUE 1.0.0
#      (conv_fivenum_ext.jl, optim_lbfgsb.jl); "bc" and "mln" draw random numbers, compared with seed= (R's generator)
#   2. selmodel(type = "stepcon") and selmodel(control = (optimizer = "solnp",)): translation of Rsolnp::solnp (solnp.jl)
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix15.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "load_estmeansd_addon.jl"))   # the optional add-on MetaforEstmeansd (qe, bc, mln)

quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = v === nothing ? [NaN] : Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
strs(v) = v === nothing ? String[] : String[string(z) for z in (v isa AbstractVector ? v : [v])]
fnum(x) = Float64[ismissing(z) ? NaN : Float64(z) for z in x]
same(a, b; rtol, atol=1e-12) = length(a) == length(b) &&
    all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] == b[i] || (isfinite(a[i]) && isfinite(b[i]) && isapprox(a[i], b[i]; rtol=rtol, atol=atol)), eachindex(a))
maxrel(a, b) = maximum((isnan(a[i]) && isnan(b[i])) ? 0.0 : abs(a[i] - b[i]) / max(abs(b[i]), 1e-12) for i in eachindex(b); init=0.0)
function warns(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = with_logger(() -> (try f() catch e; e end), lg)
    return v, String[string(r.message) for r in lg.logs]
end
emsg(r) = r isa Union{ArgumentError,ErrorException} ? r.msg : sprint(showerror, r)

const OC = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix15", "oracle-jlfix15-conv.json"))
const OS = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix15", "oracle-jlfix15-stepcon.json"))
const ROWS = Dict(k => fl(v) for (k, v) in OC["rows"])

# tolerances: blue is closed-form (1e-12); bc / mln follow R's random numbers (1e-10); qe ends in L-BFGS-B, whose
# finite-difference gradient amplifies the last-bit differences of the q-functions (1e-6, measured 3e-9 or better)
const TOL = Dict("blue" => 1e-12, "bc" => 1e-10, "mln" => 1e-10, "qe" => 1e-6, "luo/wan/shi" => 1e-12)

@testset "1. conv_fivenum qe / bc / mln / blue" begin
    nmeth = Dict{String,Int}()
    for (id, c) in sort!(collect(OC["cases"]); by=first)
        rows = strs(c["rows"])
        M = reduce(vcat, [ROWS[r]' for r in rows])
        meth = strs(c["method"])
        m1 = meth[1]
        kw = Dict{Symbol,Any}(:min => M[:, 1], :q1 => M[:, 2], :median => M[:, 3], :q3 => M[:, 4], :max => M[:, 5],
                              :n => M[:, 6], :method => (length(meth) == 1 ? meth[1] : meth), :test => c["test"],
                              :dist => c["distarg"])
        c["seed"] === nothing || (kw[:seed] = c["seed"])
        r, w = warns(() -> MP.conv_fivenum(; kw...))
        if !c["ok"]
            @test r isa Exception && emsg(r) == c["msg"]
            r isa Exception && emsg(r) == c["msg"] || @info "error differs" id jl=(r isa Exception ? emsg(r) : "result") R=c["msg"]
            continue
        end
        if r isa Exception
            @info "Julia error where R has a result" id msg=emsg(r)
            @test false
            continue
        end
        key = startswith(m1, "q") ? "qe" : startswith(m1, "b") && m1 != "blue" ? "bc" : m1
        nmeth[key] = get(nmeth, key, 0) + 1
        tol = get(TOL, key, 1e-12)
        mj, sj = fnum(r.cols[1]), fnum(r.cols[2])
        at = r.colattrs[1]
        okm = same(mj, fl(c["mean"]); rtol=tol) && same(sj, fl(c["sd"]); rtol=tol)
        okm || @info "values differ" id rel_mean=maxrel(mj, fl(c["mean"])) rel_sd=maxrel(sj, fl(c["sd"]))
        @test okm
        @test same(fnum(at["tval"]), fl(c["tval"]); rtol=1e-12) && same(fnum(at["crit"]), fl(c["crit"]); rtol=1e-12)
        @test [ismissing(z) ? nothing : z for z in at["sig"]] == (c["sig"] isa AbstractVector ? c["sig"] : [c["sig"]])
        rd = c["dist"] isa AbstractVector ? c["dist"] : [c["dist"]]
        @test [ismissing(z) ? nothing : z for z in at["dist"]] == rd
        @test w == strs(c["warnings"])
    end
    # at least 8 cases per method
    @test all(get(nmeth, m, 0) >= 8 for m in ("qe", "bc", "mln", "blue"))
end

@testset "1b. estmeansd / metaBLUE inner results" begin
    for (r, v) in sort!(collect(OC["inner"]); by=first)
        x = ROWS[r]; a = (x[1], x[2], x[3], x[4], x[5]); n = x[6]
        sc = MetaforEstmeansd._em_scenario(a...)
        # metaBLUE::BLUE_s
        b = MP._mb_blue_s(filter(!isnan, collect(a)), n, sc)
        @test isapprox(b[1], fl(v["blue"]["muhat"])[1]; rtol=1e-12, atol=1e-13) && isapprox(b[2], fl(v["blue"]["sigmahat"])[1]; rtol=1e-12)
        # qe: SS of the five fits, selected distribution, parameters, means and SDs
        q = MetaforEstmeansd._em_qe_mean_sd(a..., n)
        @test q.selected_dist == v["qe"]["sel"]
        okv = same(q.values, fl(v["qe"]["values"]); rtol=1e-6, atol=1e-12)
        okv || @info "qe SS differ" r jl=q.values R=fl(v["qe"]["values"])
        @test okv
        # the fits that are not selected are compared at 1e-4: on x86_64 Linux the gamma fit of row E (not selected; SS
        # 0.22995083 vs R 0.22995086) ends 7e-6 (relative) away from R's in mean and SD, a flat L-BFGS-B stop
        okms = same(q.means, fl(v["qe"]["means"]); rtol=1e-4) && same(q.sds, fl(v["qe"]["sds"]); rtol=1e-4)
        okms || @info "qe means/sds of the five fits differ" r jl=[q.means q.sds] R=[fl(v["qe"]["means"]) fl(v["qe"]["sds"])]
        @test okms
        # set.qe.fit.control: Weibull starting shape (stand-in for the bounded nlminb) and the other starting values
        @test isapprox(q.con["weibull.shape.start"], fl(v["con"]["weibull.shape.start"])[1]; rtol=1e-8)
        @test isapprox(q.con["lnorm.mu.start"], fl(v["con"]["lnorm.mu.start"])[1]; rtol=1e-12)
        if haskey(v, "bc")
            MP.RRngCore.set_seed(1); bc = MetaforEstmeansd._em_bc_mean_sd(a..., n)
            @test isapprox(bc.shape, fl(v["bc"]["shape"])[1]; rtol=1e-8, atol=1e-12)
            @test isapprox(bc.est_mean, fl(v["bc"]["mean"])[1]; rtol=1e-10) && isapprox(bc.est_sd, fl(v["bc"]["sd"])[1]; rtol=1e-10)
        end
        if haskey(v, "mln") && v["mln"]["ok"]
            MP.RRngCore.set_seed(1); ml = MetaforEstmeansd._em_mln_mean_sd(a..., n)
            @test isapprox(ml.shape, fl(v["mln"]["shape"])[1]; rtol=1e-8)
            @test isapprox(ml.location, fl(v["mln"]["location"])[1]; rtol=1e-10, atol=1e-12)
            @test isapprox(ml.est_mean, fl(v["mln"]["mean"])[1]; rtol=1e-10) && isapprox(ml.est_sd, fl(v["mln"]["sd"])[1]; rtol=1e-10)
        end
    end
end

# ---- 2. selmodel(type = "stepcon") / optimizer = "solnp"
function selfit(c)
    D = OS["data"][c["d"]]
    kw = Dict{Symbol,Any}(:method => c["method"])
    c["mods"] && (kw[:mods] = (ablat=fl(D["ablat"]),))
    c["tau2arg"] === nothing || (kw[:tau2] = c["tau2arg"])
    x = quiet(() -> rma(fl(D["yi"]), fl(D["vi"]); kw...))
    a = Dict{Symbol,Any}()
    for (k, v) in c["args"]
        if k == "control"
            a[:control] = (; (Symbol(kk) => vv for (kk, vv) in v)...)
        elseif k in ("type", "alternative", "prec", "decreasing")
            a[Symbol(k)] = v isa AbstractVector ? v[1] : v
        else
            a[Symbol(k)] = fl(v)
        end
    end
    warns(() -> selmodel(x; a...))
end

# Fits whose optimum lies on a flat ridge (deltas at their upper bound 1): the solnp path there is decided by rounding
# (measured, Julia 1.13 / 1.10 on arm64: bcgmod 2.5e-4 / 1.6e-2, hack2s 1.6e-4 / below 1e-5, bcgless 4e-6 / 3e-5;
# mcd4, delta2 = 0.99999999, 1.4e-6 on arm64 and 1.1e-4 on x86_64 Linux), so
# their parameters are compared loosely, and the log-likelihood at 1e-3 absolute (Julia 1.10: bcgmod -7.68548, a higher
# value than R's -7.68564, R having stopped earlier on the ridge); otherwise at 1e-5. raud3 (tau^2 -> 0 with delta2 = delta3,
# Hessian not invertible in R and here; ll -1.936 in R, -2.342 with Julia 1.13 and -0.052 with Julia 1.10) is checked
# by the properties of the solution only.
const LOOSE = Dict("bcgmod" => 5e-2, "hack2s" => 5e-2, "bcgless" => 1e-3, "mcd4" => 1e-3)
# The LRT of tau^2 = 0 refits with solnp WITHOUT the inequality constraints and with R's variable scaling taken from
# the starting values (qlogis(0.5) = 0 is scaled by 1e-8, so that coordinate's finite-difference gradient is rounding
# noise): for type = "stepcon" LRT.tau2 is decided by rounding, in R as here (POSSIBLE-R-ISSUES.md, JLFIX15), and is
# only checked to be >= 0. For the other types fitted with solnp it is compared.

@testset "2. selmodel stepcon / solnp" begin
    nstep = 0
    for (id, c) in sort!(collect(OS["cases"]); by=first)
        r, w = selfit(c)
        if !c["ok"]
            @test r isa Exception && emsg(r) == c["msg"]
            continue
        end
        if r isa Exception
            @info "Julia error where R has a result" id msg=emsg(r)
            @test false
            continue
        end
        c["args"]["type"] == "stepcon" && (nstep += 1)
        @test w == strs(c["warnings"])
        w == strs(c["warnings"]) || @info "warnings differ" id jl=w R=strs(c["warnings"])
        if id == "raud3"
            @test r.delta[1] == 1 && r.delta[2] >= r.delta[3] - 1e-8 && abs(r.delta[2] - r.delta[3]) < 1e-6   # equal, as R's
            @test isfinite(r.ll)
            continue
        end
        # mol3 is stored with 15 significant digits. In R's arithmetic the fit follows the data to the last bit, so it is compared
        # with R bit for bit on R's own doubles instead (runtests_sel_stepcon_upper_tail.jl).
        id == "mol3" && MP._selr_on() && continue
        tol = get(LOOSE, id, 1e-5)
        ok = same(r.delta, fl(c["delta"]); rtol=tol, atol=1e-7) && same(r.beta, fl(c["beta"]); rtol=tol, atol=1e-7) &&
             same(r.se, fl(c["se"]); rtol=tol) && same([r.tau2], fl(c["tau2"]); rtol=tol, atol=1e-7) &&
             same(r.se_delta, fl(c["se.delta"]); rtol=10 * tol, atol=1e-7) && isapprox(r.ll, fl(c["ll"])[1]; rtol=1e-5, atol=(haskey(LOOSE, id) ? 1e-3 : 1e-5))
        ok || @info "fit differs" id delta=maxrel(r.delta, fl(c["delta"])) beta=maxrel(r.beta, fl(c["beta"])) se_delta=maxrel(r.se_delta, fl(c["se.delta"])) se=maxrel(r.se, fl(c["se"])) tau2=maxrel([r.tau2], fl(c["tau2"])) ll=(r.ll, fl(c["ll"])[1])
        @test ok
        @test isapprox(r.LRT, fl(c["LRT"])[1]; rtol=1e-4, atol=(haskey(LOOSE, id) ? 1e-3 : 1e-6))   # bcgmod: 3.5e-5 vs 4.5e-5
        if c["args"]["type"] == "stepcon"
            @test isnan(r.LRT_tau2) == isnan(fl(c["LRT.tau2"])[1]) && (isnan(r.LRT_tau2) || r.LRT_tau2 >= 0)
        else
            okt = same([r.LRT_tau2], fl(c["LRT.tau2"]); rtol=10 * tol, atol=1e-5)
            okt || @info "LRT.tau2 differs" id jl=r.LRT_tau2 R=fl(c["LRT.tau2"])
            @test okt
        end
        # the inequality constraints of stepcon hold
        c["args"]["type"] == "stepcon" && @test all(diff(r.delta) .<= 1e-8)
    end
    @test nstep >= 8
end
