# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm: the experimental measures RR, RD, PR, PLN (log / identity links) and the agreement of the lme4::glmer()
# emulation with R for the established measures. Expected values: R metafor 5.3-4 with lme4 2.0-1
# (test/port/oracle_glmm_measures/make_oracle.R writes oracle_glmm_measures.json).
# Run: JULIA_NUM_THREADS=2 julia --project=. test/port/runtests_glmm_measures.jl
#
# Tolerances. Quantities of plain GLMs (glm.fit is replicated iteration by iteration): rtol 1e-8.
# Mixed-model quantities: lme4's Nelder-Mead search stops when the simplex lies within 1e-4 standard errors (beta)
# and 1e-5 (theta) of its centroid, and the point where it stops depends on function values to their last digits
# (a change of 1e-11 in one deviance value can change the path). The measured gaps to R over the cases below are
# about 1e-3 relative or less for estimates and up to 2e-3 for variances, test statistics and p-values (p-values
# below 1e-7 are compared absolutely), so the tolerances are 1e-3 (estimates, fit statistics) and 5e-3 (the rest). R's convergence diagnostics (max|grad| close to its
# threshold, indefinite finite-difference Hessian) depend on the same last digits and are reported, not asserted.

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
include(joinpath(@__DIR__, "runtests_datasets_load.jl"))

const GM_O = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_measures", "oracle_glmm_measures.json"))
const GM_BCG = Metafor.load_dataset("dat.bcg")
const GM_PRITZ = Metafor.load_dataset("dat.pritz1997")
const GM_NW07 = Metafor.load_dataset("dat.nielweise2007")
const GM_HART = Metafor.load_dataset("dat.hart1999")

gm_num(v) = v isa AbstractString ? (v == "Inf" ? Inf : v == "-Inf" ? -Inf : NaN) : Float64(v)
gm_vec(v) = v isa AbstractVector ? Float64[gm_num(z) for z in v] : [gm_num(v)]
gm_miss(x) = x isa Missing ? NaN : Float64(x)

# oracle id -> keyword arguments
function gm_kwargs(id)
    parts = split(id, ".")
    meas = String(parts[1])
    kw = Dict{Symbol,Any}(:measure => meas)
    if meas in ("PR", "PLN")
        if parts[2] == "pritz"
            kw[:data] = GM_PRITZ; kw[:xi] = :xi; kw[:ni] = :ni
        elseif parts[2] == "hart"
            kw[:data] = GM_HART; kw[:xi] = :x1i; kw[:ti] = :t1i
        else
            kw[:data] = GM_BCG; kw[:xi] = :cpos; kw[:mi] = :cneg
        end
        "FE" in parts && (kw[:method] = "FE")
        "model" in parts && (kw[:model] = "UM.RS"; kw[:method] = "FE")
    elseif meas == "PLO"
        kw[:data] = GM_PRITZ; kw[:xi] = :xi; kw[:ni] = :ni
    elseif meas == "IRR"
        kw[:data] = GM_HART; kw[:x1i] = :x1i; kw[:x2i] = :x2i; kw[:t1i] = :t1i; kw[:t2i] = :t2i
        kw[:model] = "UM.FS"
    else
        if parts[2] == "nw07"
            kw[:data] = GM_NW07; kw[:ai] = :ai; kw[:n1i] = :n1i; kw[:ci] = :ci; kw[:n2i] = :n2i
        else
            kw[:data] = GM_BCG; kw[:ai] = :tpos; kw[:bi] = :tneg; kw[:ci] = :cpos; kw[:di] = :cneg
        end
        kw[:model] = String(parts[3]) * "." * String(parts[4])
        "FE" in parts && (kw[:method] = "FE")
    end
    "nAGQ1" in parts && (kw[:nAGQ] = 1)
    "mods" in parts && (kw[:mods] = "~ablat")
    "cor" in parts && (kw[:cor] = true)
    "coding1" in parts && (kw[:coding] = 1)
    "NM" in parts && (kw[:control] = Dict("glmerCtrl" => Dict("optimizer" => "Nelder_Mead")))
    return kw
end

function gm_fields(r)
    fs = r.fit_stats.ML
    return Dict{String,Vector{Float64}}(
        "beta" => r.beta, "se" => r.se, "zval" => r.zval, "pval" => r.pval, "ci.lb" => r.ci_lb, "ci.ub" => r.ci_ub,
        "vb" => vec(r.vb), "tau2" => [r.tau2], "sigma2" => [gm_miss(r.sigma2)], "rho" => [gm_miss(r.rho)],
        "I2" => [r.I2], "H2" => [r.H2], "QE.Wld" => [gm_miss(r.QE_Wld)], "QEp.Wld" => [gm_miss(r.QEp_Wld)],
        "QE.LRT" => [gm_miss(r.QE_LRT)], "QEp.LRT" => [gm_miss(r.QEp_LRT)], "QE.df" => [gm_miss(r.QE_df)],
        "QM" => [gm_miss(r.QM)], "QMp" => [gm_miss(r.QMp)], "k" => [Float64(r.k)], "p" => [Float64(r.p)],
        "parms" => [Float64(r.parms)], "k.eff" => [Float64(r.k_eff)], "p.eff" => [Float64(r.p_eff)], "yi" => r.yi, "vi" => r.vi,
        "fit.stats" => fs)
end

const GM_EST = ("beta", "tau2", "sigma2", "rho", "I2", "H2", "ci.lb", "ci.ub")
const GM_DET = ("k", "p", "parms", "k.eff", "p.eff", "yi", "vi", "QE.df")

const GM_SKIP = Dict{String,Vector{String}}()      # no field is skipped
const GM_DIAG = ("Model failed to converge", "unable to evaluate scaled gradient", "variance-covariance matrix computed",
                 "Model is nearly unidentifiable", " Hessian is numerically singular", "Problem with Hessian check",
                 "failure to converge in", "convergence code")
gm_isdiag(w) = any(d -> occursin(d, w), GM_DIAG)

function gm_close(g, w, rtol, atol)
    length(g) == length(w) || return false, Inf
    mx = 0.0; ok = true
    for (a, b) in zip(g, w)
        if isnan(a) || isnan(b)
            (isnan(a) && isnan(b)) || (ok = false; mx = Inf)
            continue
        end
        if isinf(a) || isinf(b)
            a == b || (ok = false; mx = Inf)
            continue
        end
        d = abs(a - b)
        d <= atol + rtol * abs(b) || (ok = false)
        mx = max(mx, d / max(abs(b), 1e-300))
    end
    return ok, mx
end

function gm_run(c)
    id = c["id"]
    msgs = String[]
    lg = Metafor_test_logger(msgs)
    val = try
        with_logger(lg) do
            Metafor.rma_glmm(; gm_kwargs(id)...)
        end
    catch e
        e
    end
    return val, msgs
end

struct GmLogger <: Logging.AbstractLogger
    msgs::Vector{String}
end
Metafor_test_logger(msgs) = GmLogger(msgs)
Logging.min_enabled_level(::GmLogger) = Logging.Warn
Logging.shouldlog(::GmLogger, args...) = true
Logging.catch_exceptions(::GmLogger) = true
Logging.handle_message(l::GmLogger, level, message, args...; kwargs...) = push!(l.msgs, string(message))

const GM_FILTER = filter(a -> !startswith(a, "-"), ARGS)
const GM_VERBOSE = "-v" in ARGS

@testset "rma_glmm: RR, RD, PR, PLN and agreement with lme4" begin
    for c in GM_O["cases"]
        id = c["id"]
        isempty(GM_FILTER) || any(f -> occursin(f, id), GM_FILTER) || continue
        @testset "$id" begin
            val, msgs = gm_run(c)
            if haskey(c, "error")
                @test val isa Exception && !(val isa Metafor.NotImplementedInPort)
                val isa Exception && @test occursin(replace(first(split(c["error"], "\n")), r"\s+" => " "),
                                                    replace(sprint(showerror, val), r"\s+" => " "))
                continue
            end
            if val isa Exception
                @test false
                GM_VERBOSE && println(id, " raised ", first(sprint(showerror, val), 300))
                continue
            end
            glmonly = c["method"] == "FE" && (c["model"] == "UM.FS" || startswith(id, "P"))
            g = gm_fields(val)
            worst = 0.0
            for (nm, wv) in c["fields"]
                nm in get(GM_SKIP, id, String[]) && continue
                w = gm_vec(wv)
                rtol, atol = nm in GM_DET ? (1e-10, 1e-12) : glmonly ? (1e-8, 1e-10) : nm in GM_EST ? (1e-3, 1e-7) : (5e-3, 1e-7)
                ok, mx = gm_close(g[nm], w, rtol, atol)
                ok || GM_VERBOSE && println(id, " ", nm, ": got ", first(g[nm], 3), " want ", first(w, 3), " gap ", mx)
                @test ok
                nm in GM_DET || (isfinite(mx) && (worst = max(worst, mx)))
            end
            if !("fit.stats" in get(GM_SKIP, id, String[]))
                rtol, atol = glmonly ? (1e-8, 1e-10) : (1e-3, 1e-7)
                ok, mx = gm_close(g["fit.stats"], gm_vec(c["fit.stats"]), rtol, atol)
                ok || GM_VERBOSE && println(id, " fit.stats: got ", g["fit.stats"], " want ", gm_vec(c["fit.stats"]))
                @test ok
            end
            @test val.method == c["method"]
            @test val.model == c["model"]
            # warnings: the same set of R warnings (first 40 characters of each), lme4's convergence diagnostics aside
            wr = sort(unique(first.(filter(!gm_isdiag, String.(c["warnings"])), 40)))
            wj = sort(unique(first.(filter(!gm_isdiag, msgs), 40)))
            wr == wj || GM_VERBOSE && println(id, " warnings: R ", wr, " | got ", wj)
            @test wr == wj
            dr = sort(unique(first.(filter(gm_isdiag, String.(c["warnings"])), 40))); dj = sort(unique(first.(filter(gm_isdiag, msgs), 40)))
            GM_VERBOSE && dr != dj && println(id, " lme4 diagnostics differ: R ", dr, " | got ", dj)
            GM_VERBOSE && println(rpad(id, 28), " largest relative gap ", round(worst; sigdigits=3))
        end
    end
end

# ---------------------------------------------------------------- building blocks against lme4 itself
# Expected values: lme4 2.0-1, `Nelder_Mead()`, `lme4:::deriv12()` and the deviance functions of
# `glmer(cbind(xi, mi) ~ 0 + X.fit + study + (0 + group | study), family = binomial(link))` for the BCG tables
# (`mkGlmerDevfun()` with nAGQ = 0 evaluated at theta = 1 and 0.51, and the minimum found by minqa::bobyqa).
@testset "lme4 building blocks" begin
    M = Metafor
    fr(x) = 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2
    @testset "Nelder_Mead" begin
        par, fval, feval, code = M._l4_nelder_mead(fr, [-1.2, 1.0], [-2.0, -2.0], [2.0, 2.0], [0.1, 0.1], [1e-6, 1e-6])
        @test feval == 230 && code == 3
        @test isapprox(par, [0.99999969558803414, 0.99999938471881189]; rtol=1e-12)
        @test isapprox(fval, 9.6836380696594133e-14; rtol=1e-6)
        par, fval, feval, code = M._l4_nelder_mead(fr, [0.5, 0.5], [0.0, 0.0], [0.8, 2.0], [0.02, 0.02], [1e-5, 1e-5])
        @test feval == 98 && code == 3
        @test isapprox(par, [0.79999999999999960, 0.63999478832103396]; rtol=1e-12)
        @test isapprox(fval, 0.040000002716159923; rtol=1e-12)
        par, fval, feval, code = M._l4_nelder_mead(fr, [-1.2, 1.0], [-Inf, -Inf], [Inf, Inf], [0.02, 0.02], [1e-5, 1e-5]; maxfun=20)
        @test feval == 21 && code == 4
        @test isapprox(par, [-1.0176660156249979, 1.0273144531250014]; rtol=1e-12)
    end
    @testset "deriv12" begin
        g, H = M._l4_deriv12(fr, [0.3, 0.7])
        @test isapprox(g, [-74.599998799982359, 121.999999999999886]; rtol=1e-10)
        @test isapprox(H, [-169.99999809265137 -119.99999988079071; -119.99999988079071 200.0]; rtol=1e-7)
    end
    @testset "deviance function, links logit / log / identity" begin
        k = 13
        tpos = Float64.(GM_BCG.tpos); tneg = Float64.(GM_BCG.tneg); cpos = Float64.(GM_BCG.cpos); cneg = Float64.(GM_BCG.cneg)
        x = vec(permutedims(hcat(tpos, cpos))); n = vec(permutedims(hcat(tpos .+ tneg, cpos .+ cneg)))
        S = kron(Matrix{Float64}(M.I, k, k), ones(2, 1))
        g1 = repeat([1.0, 0.0], k); g12 = repeat([0.5, -0.5], k)
        want = Dict(:logit => (182.143802927371, 177.339585995966, 0.542946283138927, 177.278879232775),
                    :log => (182.843887734732, 177.417275090633, 0.520609870324621, 177.410882103375),
                    :identity => (295.04672321816, 277.599812741625, 0.0354847396818842, 222.965979204057))
        for (link, w) in want
            m = M._L4Model(:binom, link, x, n, hcat(g1, S), S .* g12, M._l4_lam_scalar(k), [1.0], [0.0], repeat(1:k; inner=2),
                           zeros(2k))
            M._l4_init!(m)
            @test isapprox(M._l4_dev0(m, [1.0]), w[1]; atol=1e-8)
            @test isapprox(M._l4_dev0(m, [0.51]), w[2]; atol=1e-8)
            th, f = M._l4_stage1(m, [1.0])
            @test isapprox(th[1], w[3]; atol=1e-6)        # bobyqa stops within about 1e-7 of the minimum
            @test isapprox(f, w[4]; atol=1e-8)
        end
    end
end
