# SPDX-License-Identifier: GPL-2.0-only
# selmodel() in R's arithmetic (default on macOS arm64 when vecLib and R's libRlapack are found; METAFOR_SEL_VECLIB=0/1,
# Metafor.sel_rorder!), bit for bit against R 4.6.0 + metafor 5.3-4 on macOS arm64. Tolerances are never loosened: on that
# platform the comparison is bitwise (==), for the building blocks (pnorm, dnorm, exp, `^`, integrate), for every objective
# evaluation of every fit in R's call order, and for the fitted object. Off that platform only the switch logic and the
# unchanged portable path are tested.
# Oracle: oracle_sel_rorder/ (make_sel_rorder.R, R 4.6.0 arm64, session.txt).
using Test, Logging, Printf
using Metafor
const MS = Metafor
const SDIR = joinpath(@__DIR__, "oracle_sel_rorder")

# R 4.6.0, metafor b4168dd (5.3-6): steps=NA_real_ and steps=NaN both give
# the omitted cutoff (0) and logLik -4.4012960893803506. Vectors containing
# additional cutoffs and a missing value raise the error below.
@testset "selmodel singleton missing cutoff" begin
    x = MS.rma([0.1, 0.3, -0.2, 0.6, 0.8, -0.7], fill(0.2, 6); method="FE")
    kwargs = (type="negexp", delta=1.0, skiphes=true)
    fit = MS.selmodel(x; kwargs...)
    @test fit.steps == [0.0]
    for steps in (missing, NaN, [missing], [NaN])
        selected = MS.selmodel(x; kwargs..., steps)
        @test selected.steps == fit.steps
        @test selected.ll == fit.ll
    end
    error = ArgumentError("No missing values allowed in 'steps' argument.")
    for steps in ([0.05, missing], [0.05, NaN], [missing, missing])
        @test_throws error MS.selmodel(x; kwargs..., steps)
    end
end

shx(z) = (z = strip(z); z == "NA" ? NaN : parse(Float64, z))
squiet(f) = with_logger(f, NullLogger())
sbits(a, b) = a === b || (isnan(a) && isnan(b))            # bitwise, NaN equal to NaN
sbits(a::AbstractArray, b::AbstractArray) = size(a) == size(b) && all(sbits(x, y) for (x, y) in zip(a, b))
function sdata(set)
    r = [split(l, '\t') for l in readlines(joinpath(SDIR, "data-$set.tsv"))]
    (shx.(getindex.(r, 1)), shx.(getindex.(r, 2)), shx.(getindex.(r, 3)))
end
# the cases of make_sel_rorder.R: data set, method of the input model, moderator, selmodel arguments
const SCASES = [
    "bcg_logistic" => ("bcg", "REML", false, (type="logistic",)),
    "bcg_logistic_ml" => ("bcg", "ML", false, (type="logistic",)),
    "ex14_halfnorm" => ("ex14", "REML", false, (type="halfnorm",)),
    "hack_halfnorm" => ("hack", "REML", false, (type="halfnorm",)),
    "hack_hn_less" => ("hack", "REML", false, (type="halfnorm", alternative="less")),
    "hack_hn_two" => ("hack", "REML", false, (type="halfnorm", alternative="two.sided")),
    "hack_hn_prec" => ("hack", "REML", false, (type="halfnorm", prec="sei")),
    "hack_negexp" => ("hack", "REML", false, (type="negexp",)),
    "hack_power" => ("hack", "REML", false, (type="power",)),
    "hack_beta" => ("hack", "REML", false, (type="beta",)),
    "hack_logistic" => ("hack", "DL", false, (type="logistic",)),
    "k3_halfnorm" => ("k3", "REML", false, (type="halfnorm",)),
    "bcg_fe_negexp" => ("bcg", "FE", false, (type="negexp", alternative="less")),
    "bcg_mods_halfnorm" => ("bcg", "REML", true, (type="halfnorm",)),
]
function sfit(name)
    set, meth, mods, a = Dict(SCASES)[name]
    yi, vi, xx = sdata(set)
    squiet() do
        m = mods ? MS.rma(yi, vi; mods=reshape(xx, :, 1), method=meth) : MS.rma(yi, vi; method=meth)
        MS.selmodel(m; a...)
    end
end
function sfits_oracle()
    d = Dict{Tuple{String,String},Vector{Float64}}()
    for l in readlines(joinpath(SDIR, "fits.tsv"))
        c = split(l, '\t'); d[(c[1], c[2])] = shx.(split(c[3], ','))
    end
    d
end
# integrands of make_sel_rorder.R (exactly rounded operations only, so both sides evaluate the same numbers)
const SFI = Dict{String,Function}(
    "cauchy" => x -> 1 / (1 + x * x),
    "quartic" => x -> 1 / (1 + x * x * x * x),
    "twopeak" => x -> 1 / ((1 + (x - 3) * (x - 3)) * (1 + (x + 2) * (x + 2) / 4)),
    "kink" => x -> 1 / (1 + abs(x)) / (1 + abs(x)),
    "narrow" => x -> 1 / (1 + 1e4 * (x - 0.3) * (x - 0.3)),
    "narrow2" => x -> 1 / (1 + 1e6 * (x - 7.25) * (x - 7.25)) + 1 / (1 + 1e2 * (x + 0.5) * (x + 0.5)),
    "sing" => x -> 1 / sqrt(abs(x)) / (1 + x * x),
    "sing2" => x -> 1 / sqrt(abs(x - 1)) / (1 + x * x),
    "slow" => x -> 1 / (1 + abs(x) * sqrt(abs(x))),
    "osc" => x -> (x * x - 1) / ((1 + x * x) * (1 + x * x)) + 1 / (4 + x * x),
)

@testset "selmodel R-order: default resolution (METAFOR_SEL_VECLIB)" begin
    rd = MS.SelROrder.resolve_default
    @test rd("0", true, () -> true) == (false, "")
    @test rd("", true, () -> true) == (true, "")
    @test rd("", true, () -> false) == (false, "")
    @test rd("", false, () -> error("the loader must not be called off macOS arm64")) == (false, "")
    @test rd("1", false, () -> true) == (true, "")
    on, msg = rd("1", false, () -> false)
    @test !on && occursin("METAFOR_SEL_VECLIB=1 cannot be honored", msg)
end

if Sys.isapple() && Sys.ARCH === :aarch64 && MS.MvROrder.available()
    @testset "selmodel R-order: nmath and libm pieces, bit for bit" begin
        n = Dict{String,Int}(); bad = Dict{String,Int}()
        for l in readlines(joinpath(SDIR, "nmath.tsv"))
            c = split(l, '\t'); a = shx.(split(c[2], ',')); want = shx(c[3])
            got = c[1] == "pnorm_lower" ? MS._selr_pnorm(a[1], true) : c[1] == "pnorm_upper" ? MS._selr_pnorm(a[1], false) :
                  c[1] == "dnorm" ? MS._selr_dnorm(a[1], a[2], a[3]) : c[1] == "dnorm_log" ? MS._selr_dnorm_log(a[1], a[2], a[3]) :
                  c[1] == "pow" ? MS._selr_pow(a[1], a[2]) : c[1] == "exp" ? MS._selr_rexp(a[1]) : c[1] == "log" ? MS._selr_log(a[1]) :
                  c[1] == "plogis" ? 1 / (1 + MS._selr_exp(-a[1])) : error("unknown row $(c[1])")
            n[c[1]] = get(n, c[1], 0) + 1
            sbits(got, want) || (bad[c[1]] = get(bad, c[1], 0) + 1)
        end
        for k in ("pnorm_lower", "pnorm_upper", "dnorm", "dnorm_log", "pow", "exp", "log", "plogis")
            @test n[k] >= 200
            @test get(bad, k, 0) == 0
        end
        # R's exp() of a vector element is 1 + x for |x| <= 2^-26 (arithmetic.c: Rexp); a compiled scalar exp() is libm's
        @test MS._selr_rexp(-0x1.77c85f22e00d8p-27) === 0x1.ffffffa20de83p-1
        @test MS._selr_exp(-0x1.77c85f22e00d8p-27) === 0x1.ffffffa20de84p-1
    end

    @testset "selmodel R-order: integrate(f, -Inf, Inf) with the compiled routine's fused sums, bit for bit" begin
        rows = [split(l, '\t') for l in readlines(joinpath(SDIR, "integrate.tsv"))]
        @test length(rows) == 60
        nerr = 0
        for c in rows
            tol = shx(c[2]); lim = parse(Int, c[3])
            val, ae, ier = MS._qagi(SFI[c[1]]; epsabs=tol, epsrel=tol, limit=lim, fused=true)
            if c[4] == "ERR"
                nerr += 1
                @test ier != 0
            else
                @test ier == 0
                @test val === shx(c[4])
                @test ae === shx(c[5])
            end
        end
        @test 0 < nerr < length(rows)
    end

    @testset "selmodel R-order: every objective evaluation and the fitted object, bit for bit" begin
        was = MS.SelROrder.ON[]
        O = sfits_oracle()
        try
            @test MS.sel_rorder!(true)
            for (name, (set, meth, mods, a)) in SCASES
                R = [split(l, '\t') for l in readlines(joinpath(SDIR, "trace-$name.tsv"))]
                tr = Tuple{Vector{Float64},Any}[]
                MS._SEL_TRACE[] = (p, v) -> push!(tr, (p, v))
                f = try
                    sfit(name)
                finally
                    MS._SEL_TRACE[] = nothing
                end
                if mods
                    # a model with a moderator: the rescaling of the moderators (scaleX) is not in R's arithmetic, so the start differs
                    # in the last bits and the comparison is at the lane tolerance (1e-8 absolute + 1e-6 relative), not bitwise
                    for (fld, got) in (("beta", f.beta), ("tau2", [f.tau2]), ("delta", f.delta), ("se", f.se), ("se_delta", f.se_delta), ("ll", [f.ll]))
                        @test all(abs.(got .- O[(name, fld)]) .<= 1e-8 .+ 1e-6 .* abs.(O[(name, fld)]))
                    end
                    continue
                end
                # the same number of evaluations, at the same parameter vectors, with the same values, in R's order
                @test length(tr) == length(R)
                nbad = 0
                for i in 1:min(length(tr), length(R))
                    rp = shx.(R[i][1:end-1])
                    ok = sbits(tr[i][1], rp) && (R[i][end] == "ERR" ? tr[i][2] === nothing : (tr[i][2] !== nothing && sbits(tr[i][2], shx(R[i][end]))))
                    ok || (nbad += 1)
                end
                @test nbad == 0
                @test sbits(f.beta, O[(name, "beta")])
                @test sbits(f.tau2, O[(name, "tau2")][1])
                @test sbits(f.delta, O[(name, "delta")])
                @test sbits(f.se, O[(name, "se")])
                @test sbits(f.se_tau2, O[(name, "se_tau2")][1])
                @test sbits(f.se_delta, O[(name, "se_delta")])
                @test sbits(f.ll, O[(name, "ll")][1])
                @test sbits(vec(f.hessian), O[(name, "hessian")])
            end
            # the start fit alone: beta and tau^2 of R's rma.uni(method = "ML")
            for set in ("bcg", "hack", "ex14", "k3")
                yi, vi, _ = sdata(set)
                name = set == "bcg" ? "bcg_logistic" : set == "hack" ? "hack_halfnorm" : set == "ex14" ? "ex14_halfnorm" : "k3_halfnorm"
                st = MS._selr_start_fit(yi, vi, ones(length(yi), 1), "ML")
                @test st !== nothing && sbits(st[1], O[(name, "start_beta")]) && sbits(st[2], O[(name, "start_tau2")][1])
            end
        finally
            MS.sel_rorder!(was)
        end
    end

    @testset "selmodel R-order: grid of 14 selection functions x 3 alternatives x 2 data sets x ML/FE, bit for bit" begin
        # oracle_sel_rorder/make_sel_rorder_grid.R: estimates, standard errors, log-likelihood and the number of objective evaluations
        was = MS.SelROrder.ON[]
        try
            @test MS.sel_rorder!(true)
            rows = [split(l, '\t') for l in readlines(joinpath(SDIR, "grid.tsv"))]
            @test length(rows) == 168
            models = Dict{Any,Any}()
            nsame = 0; nerr = 0; bad = String[]
            for c in rows
                set, meth, ty, alt = String.(split(c[1], '/'))
                m = get!(models, (set, meth)) do
                    yi, vi, _ = sdata(set); squiet(() -> MS.rma(yi, vi; method=meth))
                end
                n = Ref(0); MS._SEL_TRACE[] = (p, v) -> (n[] += 1)
                f = try
                    squiet(() -> MS.selmodel(m; type=ty, alternative=alt))
                catch e
                    e
                finally
                    MS._SEL_TRACE[] = nothing
                end
                if c[2] == "ERR"
                    nerr += 1
                    f isa Exception ? (nsame += 1) : push!(bad, c[1])
                elseif !(f isa Exception) && n[] == parse(Int, c[3]) &&
                       sbits(vcat(f.beta, f.tau2, f.delta, f.se, f.se_tau2, f.se_delta, f.ll), shx.(split(c[2], ',')))
                    nsame += 1
                else
                    push!(bad, c[1])
                end
            end
            isempty(bad) || @info "selmodel grid: not identical to R" bad
            @test nerr == 3            # R stops in three cells, and so does the port
            @test nsame == 168
        finally
            MS.sel_rorder!(was)
        end
    end

    @testset "selmodel R-order: confint() and profile(), bit for bit" begin
        # oracle_sel_rorder/make_sel_rorder_ci.R. A refit of profile() or confint() starts at the selection model's own estimates
        # (as in R); the bound of the likelihood ratio is R's qchisq() and the grid limits use R's qnorm().
        CI = Dict("bcg_beta_less" => ("bcg", "ML", (type="beta", alternative="less")), "bcg_logistic" => ("bcg", "REML", (type="logistic",)),
                  "ex14_halfnorm" => ("ex14", "REML", (type="halfnorm",)), "hack_halfnorm" => ("hack", "REML", (type="halfnorm",)),
                  "hack_negexp" => ("hack", "REML", (type="negexp",)), "bcg_beta" => ("bcg", "ML", (type="beta",)),
                  "bcg15_beta" => ("bcg15", "ML", (type="beta",)))
        was = MS.SelROrder.ON[]
        try
            @test MS.sel_rorder!(true)
            @test MS._selr_qchisq(0.95, 1.0, 3.841458820694124) === shx(readline(joinpath(SDIR, "qchisq.tsv")))
            fits = Dict{String,Any}()
            cfit(n) = get!(fits, n) do
                set, m, a = CI[n]; yi, vi, _ = sdata(set)
                squiet(() -> MS.selmodel(MS.rma(yi, vi; method=m); a...))
            end
            rows = [split(l, '\t') for l in readlines(joinpath(SDIR, "ci.tsv"))]
            @test length(rows) == 17
            nna = 0
            for c in rows
                f = cfit(c[1]); want = shx.(split(c[3], ','))
                r = squiet(() -> c[2] == "tau2" ? MS.confint_selmodel(f; tau2=true) : MS.confint_selmodel(f; delta=parse(Int, c[2][6:end])))
                @test sbits(vec(permutedims(r.random)), want)
                @test r.lb_sign == (c[4] == "-" ? "" : c[4]) && r.ub_sign == (c[5] == "-" ? "" : c[5])
                nna += count(isnan, want)
            end
            @test nna == 1          # the upper bound of delta.2 of the beta model (alternative = "less") on the BCG data is NA in R, and here
            # the mirrored model (alternative = "greater"): the upper bound of delta.1 is R's 3.7182
            @test squiet(() -> MS.confint_selmodel(cfit("bcg_beta"); delta=1)).random[3] === 0x1.dbef0cd6da642p+1
            # the same data rounded to 15 significant digits: R's own bound moves to 3.7695 (a last-digit change of the data moves R
            # by 0.051), and the port follows it to the last bit
            @test squiet(() -> MS.confint_selmodel(cfit("bcg15_beta"); delta=1)).random[3] === 0x1.e27de9d754192p+1
            prow = [split(l, '\t') for l in readlines(joinpath(SDIR, "profile.tsv"))]
            @test length(prow) == 17
            for c in prow
                f = cfit(c[1])
                p = squiet(() -> c[2] == "tau2" ? MS.profile_selmodel(f; tau2=true, steps=5) : MS.profile_selmodel(f; delta=parse(Int, c[2][6:end]), steps=5))
                @test sbits(collect(Float64, p[c[2] == "tau2" ? "tau2" : "delta"]), shx.(split(c[3], ',')))
                @test sbits(collect(Float64, p["ll"]), shx.(split(c[4], ',')))
            end
        finally
            MS.sel_rorder!(was)
        end
    end

    @testset "stepcon uses the same SOLNP path when named explicitly" begin
        yh, vh, _ = sdata("hack")
        # W4's stored inputs are serialized at 15 significant digits.
        stored(values) = [parse(Float64, @sprintf("%.15g", v)) for v in values]
        base = MS.rma(stored(yh), stored(vh); method="ML", control=(threshold=1e-12, maxiter=1000))
        args = (type="stepcon", steps=[0.025, 0.5, 1.0])
        values(f) = [f.beta; f.tau2; f.delta; f.ll; f.LRT_tau2; f.LRTp_tau2]
        was = MS.SelROrder.ON[]
        try
            for on in (true, false)
                MS.sel_rorder!(on)
                implicit = squiet(() -> MS.selmodel(base; args...))
                explicit = squiet(() -> MS.selmodel(base; args..., control=(optimizer="solnp",)))
                @test sbits(values(implicit), values(explicit))
                if on
                    # Pinned R 4.6.0, metafor 5.3-4 and Rsolnp 2.0.1 on these stored inputs.
                    @test explicit.LRT_tau2 === 1.8003097551148386
                    @test explicit.LRTp_tau2 > 0.05
                end
            end
        finally
            MS.sel_rorder!(was)
        end
    end

    @testset "selmodel R-order: switch scope" begin
        was = MS.SelROrder.ON[]
        O = sfits_oracle()
        try
            MS.sel_rorder!(false)
            f0 = sfit("bcg_logistic"); h0 = sfit("hack_halfnorm")
            MS.sel_rorder!(true)
            f1 = sfit("bcg_logistic")
            # the logistic model on the BCG data (se of beta and delta): off, the portable path is 1.3e-5 and 1.5e-5 away from R
            # (R's own se moves that much when a start value changes in the last bit); on, it is R's number
            r0 = abs(f0.se[1] - O[("bcg_logistic", "se")][1]) / O[("bcg_logistic", "se")][1]
            # which path ran is checked directly, not through the size of the gap: Julia 1.10 puts the portable path
            # 2.4e-7 away from R, 1.13 puts it 1.3e-5 away, and both are the portable path
            MS.sel_rorder!(false); @test !MS._selr_on()
            MS.sel_rorder!(true); @test MS._selr_on()
            @test r0 < 1e-4
            @test f0.se[1] !== f1.se[1]
            @test f1.se[1] === O[("bcg_logistic", "se")][1]
            # the portable path still agrees with R at the lane tolerance where the likelihood is not flat
            @test abs(h0.se[1] - O[("hack_halfnorm", "se")][1]) <= 1e-6 * O[("hack_halfnorm", "se")][1]
            # Decreasing step functions, nondefault optimizers and custom scoring
            # step adjustments use the same portable fit with the switch on or off.
            yh, vh, _ = sdata("hack")
            for (kwm, kws) in (((method="ML",), (type="stepfun", steps=[0.025, 1.0], decreasing=true)), ((method="ML",), (type="halfnorm", control=Dict("optimizer" => "nlminb"))),
                               ((method="ML", control=Dict("stepadj" => 0.5)), (type="halfnorm",)))
                MS.sel_rorder!(false); a0 = squiet(() -> MS.selmodel(MS.rma(yh, vh; kwm...); kws...))
                MS.sel_rorder!(true); a1 = squiet(() -> MS.selmodel(MS.rma(yh, vh; kwm...); kws...))
                @test sbits(vcat(a0.beta, a0.tau2, a0.delta, a0.se, a0.se_delta, a0.ll), vcat(a1.beta, a1.tau2, a1.delta, a1.se, a1.se_delta, a1.ll))
            end
            # the switch changes nothing outside selmodel
            yi, vi, _ = sdata("bcg")
            MS.sel_rorder!(false); u0 = MS.rma(yi, vi)
            MS.sel_rorder!(true); u1 = MS.rma(yi, vi)
            @test u0.beta == u1.beta && u0.tau2 == u1.tau2 && u0.se == u1.se
        finally
            MS.sel_rorder!(was)
        end
    end
else
    @info "selmodel R-order bitwise cases skipped (they need macOS arm64, vecLib and R's libRlapack)"
end
