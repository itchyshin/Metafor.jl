# SPDX-License-Identifier: GPL-2.0-only
# Oracle tests: confint.rma.uni.selmodel / plot.rma.uni.selmodel (metafor 5.3-4) vs src/port/tr_Selection_model_confint_and_plot.jl (flat, included into Metafor)
# Golden: test/port/oracle_tr/Selection_model_confint_and_plot.json (make_Selection_model_confint_and_plot.R; simulated data).
# Plot values are closed-form given the deltas, so R's deltas / vd / Wald bounds / pvals are put into the Julia fit and
# compared at rtol 1e-8. Profile CI bounds come from uniroot (tol = eps^0.25) over refitted (BFGS) selection models,
# so they are compared at 1e-4 absolute (R's own root tolerance). Fixed (Wald) CIs use R's beta and se (rtol 1e-8).
# METAFOR_SLOW=1 also runs the three slowest profile cases.
# Run: julia --project=test/port test/port/runtests_tr_Selection_model_confint_and_plot.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :confint_selmodel) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_Selection_model_confint_and_plot.jl"))   # not yet included by Metafor.jl
const TR = MP

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "Selection_model_confint_and_plot.json"))
num(v) = v isa AbstractVector ? [num(e) for e in v] : (v === nothing || v == "NA" || v == "NaN") ? NaN : v == "Inf" ? Inf : Float64(v)
nums(v) = Float64[num(e) for e in (v isa AbstractVector ? v : [v])]
const RTOL = 1e-8
const CI_ATOL = 1e-4
const SLOW = Set(["halfnorm_all", "halfnorm_tau2_fixed", "beta_delta2"])
quiet(f) = with_logger(f, NullLogger())

const YI = nums(O["data"]["yi"]); const VI = nums(O["data"]["vi"])
const FITS = Dict{String,Any}()
function fit(name)
    get!(FITS, name) do
        ml = MP.rma_uni(YI, VI; method="ML"); ee = MP.rma_uni(YI, VI; method="EE")
        quiet() do
            name == "beta"      ? MP.selmodel(ml; type="beta") :
            name == "stepfun"   ? MP.selmodel(ml; type="stepfun", steps=[0.025, 1]) :
            name == "halfnorm"  ? MP.selmodel(ml; type="halfnorm") :
            name == "negexp_ee" ? MP.selmodel(ee; type="negexp") :
            name == "power_sei" ? MP.selmodel(ml; type="power", prec="sei") : MP.selmodel(ml; type="trunc")
        end
    end
end
"Copy of a fit with some fields replaced (the struct is immutable)."
function with(f; kw...)
    d = Dict(kw)
    MP.RmaUniSelmodel(; (fn => get(d, fn, getfield(f, fn)) for fn in fieldnames(MP.RmaUniSelmodel))...)
end
function r_fit(name)
    f = fit(name); r = O["fits"][name]; nd = length(f.delta)
    with(f; delta=nums(r["delta"]), vd=reshape(nums(r["vd"]), nd, nd), ci_lb_delta=nums(r["ci_lb_delta"]),
         ci_ub_delta=nums(r["ci_ub_delta"]), pvals=nums(r["pvals"]))
end
symkw(a) = Dict{Symbol,Any}(Symbol(k) => (v isa AbstractVector ? collect(v) : v) for (k, v) in a)

@testset "selmodel fits agree with R" begin
    for (name, r) in O["fits"]
        f = fit(name)
        @test abs(f.ll - r["ll"]) < 1e-6
        @test isapprox(f.delta, nums(r["delta"]); atol=1e-6)
    end
end

@testset "confint_selmodel" begin
    for (case, c) in sort(collect(O["confint"]); by=first)
        (case in SLOW && !haskey(ENV, "METAFOR_SLOW")) && continue
        @testset "$case" begin
            a = symkw(c["args"])
            haskey(a, :transf) && (a[:transf] = exp)
            haskey(a, :xlim) && (a[:xlim] = nums(a[:xlim]))
            haskey(a, :control) && (a[:control] = Dict{String,Any}(string(k) => v for (k, v) in a[:control]))
            x = fit(c["fit"])
            get(a, :fixed, false) && (x = with(x; beta=nums(O["fits"][c["fit"]]["beta"]), se=nums(O["fits"][c["fit"]]["se"])))
            if haskey(c, "error")
                err = try
                    quiet(() -> TR.confint_selmodel(x; a...)); nothing
                catch e
                    e
                end
                @test err isa TR.SelmodelCIError && err.msg == c["error"]
                continue
            end
            res = quiet(() -> TR.confint_selmodel(x; a...))
            parts = c["kind"] == "list" ? collect(values(c["parts"])) : [c]
            pparts = res isa TR.ListSelmodelConfint ? res.parts : [res]
            @test length(parts) == length(pparts)
            for (rp, pp) in zip(parts, pparts)
                if rp["random"] !== nothing
                    rr = rp["random"]
                    @test pp.random_names == (rr["rows"] isa AbstractVector ? String.(rr["rows"]) : [rr["rows"]])
                    @test isapprox(vec(permutedims(pp.random)), nums(rr["values"]); atol=CI_ATOL, rtol=0, nans=true)
                    @test pp.lb_sign == rp["lb_sign"] && pp.ub_sign == rp["ub_sign"]
                end
                if rp["fixed"] !== nothing
                    @test isapprox(vec(permutedims(pp.fixed)), nums(rp["fixed"]["values"]); rtol=RTOL)
                end
            end
        end
    end
end

@testset "plot_selmodel" begin
    for (case, c) in sort(collect(O["plot"]); by=first)
        @testset "$case" begin
            x = r_fit(c["fit"])
            a = symkw(c["args"])
            for k in (:xlim, :ylim, :lwd)
                haskey(a, k) && (a[k] = nums(a[k]))
            end
            haskey(a, :lty) && (a[:lty] = String.(a[:lty]))
            if haskey(c, "dsim")
                ds = c["dsim"]; a[:dsim] = reshape(nums(ds["values"]), ds["nrow"], ds["ncol"])
            end
            if haskey(c, "error")
                err = try
                    TR.plot_selmodel(x; draw=false, a...); nothing
                catch e
                    e
                end
                @test err isa TR.SelmodelCIError && err.msg == c["error"]
                continue
            end
            out = TR.plot_selmodel(x; draw=false, a...)
            sav = c["sav"]
            for (k, v) in (("xs", out.xs), ("ys", out.ys), ("ys.lb", out.ys_lb), ("ys.ub", out.ys_ub))
                rv = nums(sav[k]); length(rv) == 1 && (rv = fill(rv[1], length(v)))
                @test isapprox(v, rv; rtol=RTOL, nans=true)
            end
            rt = c["trace"]; pt = out.trace
            @test [r["fn"] for r in rt] == [p.fn for p in pt]
            for (r, p) in zip(rt, pt)
                @test isapprox(Float64.(p.args["x"]), nums(r["x"]); rtol=RTOL)
                (haskey(r, "y") && r["fn"] != "rug") && @test isapprox(Float64.(p.args["y"]), nums(r["y"]); rtol=RTOL, nans=true)
                r["fn"] == "plot" && @test isapprox(p.args["ylim"], nums(r["ylim"]); rtol=RTOL)
                r["fn"] == "polygon" && @test p.args["col"] == r["col"]
                if r["fn"] == "lines"
                    @test p.args["type"] == r["type"] && p.args["lty"] == r["lty"] && p.args["lwd"] == Float64(r["lwd"])
                end
            end
        end
    end
end
