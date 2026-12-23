# SPDX-License-Identifier: GPL-2.0-only
# anova() and predict() of robust(..., clubSandwich = TRUE) fits against R (metafor 5.3-4, clubSandwich 0.6.1): the cases chosen from a random
# comparison of about 1100 calls in metafor-py (tests/port/test_robust_cr2_review_23dec.py there; spec.json, oracle.json and make_oracle.R are
# the same files). 8 simulated fits with fixed variance components. They cover what runtests_cs_anova_predict.jl does not:
#  - Wald_test(test = "Naive-F" or "Naive-Fp") with degrees of freedom <= 0: R warns "NaNs produced" and gives a p-value of NaN;
#  - robust(vcov = "CR1p") with as many clusters as coefficients (R's sqrt(J / (J - p)) is Inf);
#  - pt() and qt() with degrees of freedom <= 0 (coef_test = "naive-tp"), and Satterthwaite degrees of freedom of 0 / 0 (a row of X of zeros);
#  - contrasts of a one-coefficient fit with 'weights', where clubSandwich's array_multiply() recycles.
# Numbers: rtol 1e-8; warnings, error texts and printed results exact (printed results in which R shows NaN are not compared: the port has no
# NaN / NA distinction there).
# One case is a tie of rounding (TIE below): three clusters and btt = 1:3, so the covariance matrix of the three coefficients has rank 2 in exact
# arithmetic, and rounding decides whether chol() succeeds. In R it does (QM = 4.1e15); here it stops on macOS arm64, with the text R gives when
# chol() fails, and succeeds on x86-64 Linux (QM = 2.4e15). The comparison of the value is counted as skipped.
using Test, Logging, LinearAlgebra, JSON
isdefined(Main, :Metafor) || @eval using Metafor
const MP = Main.Metafor
const ODIR = joinpath(@__DIR__, "oracle_cs_review_23dec")
const SPEC = JSON.parsefile(joinpath(ODIR, "spec.json"))
const ORC = JSON.parsefile(joinpath(ODIR, "oracle.json"))

const TIE = "s2_f2_c0_anova"

struct WarnLog <: Logging.AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::WarnLog) = Logging.Warn
Logging.shouldlog(::WarnLog, args...) = true
Logging.catch_exceptions(::WarnLog) = false
Logging.handle_message(l::WarnLog, level, message, args...; kwargs...) = (level >= Logging.Warn && push!(l.msgs, string(message)); nothing)
function capture(f)
    lg = WarnLog(String[]); res = nothing; err = nothing
    with_logger(lg) do
        try
            res = f()
        catch e
            e isa InterruptException && rethrow()
            err = hasproperty(e, :msg) ? string(e.msg) : sprint(showerror, e)
        end
    end
    res, err, lg.msgs
end

num(z) = z === nothing ? NaN : z isa AbstractString ? (z == "Inf" ? Inf : z == "-Inf" ? -Inf : parse(Float64, z)) : Float64(z)
mat(a) = a isa AbstractVector && !isempty(a) && a[1] isa AbstractVector ? permutedims(reduce(hcat, [Float64.(r) for r in a])) :
         a isa AbstractVector ? Float64.(a) : a
function kwargs(args)
    kw = Dict{Symbol,Any}()
    for (k, v) in args
        kw[Symbol(replace(k, "." => "_"))] =
            k == "btt" ? (v isa AbstractVector ? (v[1] isa AbstractVector ? [Int.(b) for b in v] : Int.(v)) : Int(v)) :
            k in ("X", "newmods", "rhs") ? mat(v) : k == "transf" ? getfield(Base, Symbol(v)) : v
    end
    kw
end

function fit(f)
    d = NamedTuple(Symbol(k) => Float64.(v) for (k, v) in f["data"])
    s = f["spec"]
    x = with_logger(NullLogger()) do
        if s["kind"] == "uni"
            MP.rma_uni(d.yi, d.vi; mods=s["mods"], data=d, tau2=s["tau2"], (s["w"] ? (weights=d.w,) : (;))...)
        else
            sg = Float64.(s["sigma2"])
            MP.rma_mv(d.yi, d.vi; mods=s["mods"], random=s["nested"] ? "~ 1 | cl/esid" : "~ 1 | cl", data=d,
                      sigma2=s["nested"] ? sg : sg[1:1], (s["w"] ? (W=d.w,) : (;))...)
        end
    end
    rob = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in f["rob"])
    cl = pop!(rob, :cluster_other, false) ? ceil.(d.cl ./ 2) : d.cl
    capture(() -> MP.robust(x; cluster=cl, clubSandwich=true, rob...))
end

same(g, w) = (isnan(g) && isnan(w)) || g == w || abs(g - w) <= 1e-8 * max(abs(g), abs(w)) || abs(g - w) < 1e-14
function cmp(name, got, want)
    haskey(want, "chr") && return (String.(got isa AbstractString ? [got] : got) == String.(want["chr"])) ? "" : "$name: $got vs $(want["chr"])"
    w = num.(haskey(want, "num") ? want["num"] : want["data"])
    g = Float64[z === missing ? NaN : z for z in (got isa Number || got === missing ? [got] : got isa Tuple ? collect(got) : vec(got))]
    length(g) == length(w) || (length(w) == 1 && isnan(w[1]) && all(isnan, g)) || return "$name: length $(length(g)) vs $(length(w))"
    all(same(a, b) for (a, b) in zip(g, w)) ? "" : "$name: $g vs $w"
end
function cmp_anova(a, r)
    bad = String[]
    for (f, g) in (("QM", :QM), ("QMdf", :QMdf), ("QMp", :QMp), ("Xb", :Xb), ("se", :se), ("zval", :zval), ("pval", :pval), ("ddf", :ddf),
                   ("btt", :btt), ("m", :m), ("k", :k), ("p", :p), ("test", :test), ("type", :type))
        haskey(r, f) && push!(bad, cmp(f, getproperty(a, g), r[f]))
    end
    haskey(r, "hyp") && push!(bad, cmp("hyp", String.(a.hyp[Symbol("1")]), r["hyp"]))
    filter(!isempty, bad)
end
function cmp_predict(res, r, skip)
    bad = String[]
    pr = res
    if haskey(r, "vcov")
        pr = res.pred; push!(bad, cmp("vcov", Matrix{Float64}(res.vcov), r["vcov"]))
        r = r["pred"]["sub"]
    end
    for (f, g) in (("pred", :pred), ("se", :se), ("ci.lb", :ci_lb), ("ci.ub", :ci_ub), ("pi.lb", :pi_lb), ("pi.ub", :pi_ub), ("cr.lb", :cr_lb),
                   ("cr.ub", :cr_ub), ("ddf", :ddf), ("pi.ddf", :pi_ddf), ("pi.se", :pi_se), ("pi.dist", :pi_dist), ("X", :X))
        (haskey(r, f) && !(f in skip)) && push!(bad, hasproperty(pr, g) ? cmp(f, getproperty(pr, g), r[f]) : "$f: missing")
    end
    filter(!isempty, bad)
end
lines(s) = (l = rstrip.(split(s, '\n')); while !isempty(l) && isempty(l[1]); popfirst!(l); end; while !isempty(l) && isempty(l[end]); pop!(l); end; l)

@testset "robust(clubSandwich = TRUE), anova() and predict(): review cases" begin
    FITS = Dict(f["id"] => fit(f) for f in SPEC["fits"])
    @testset "robust $id" for (id, (rb, err, ws)) in FITS
        o = ORC["fits"][id]
        @test err === nothing
        @test ws == o["rob_warnings"]
        err === nothing || continue
        @test all(same.(Float64.(vec(rb isa MP.RobustRma ? rb["ddf"] : rb.ddf)), num.(o["ddf"])))
    end
    @testset "$(c["id"])" for c in SPEC["cases"]
        rb, rerr, _ = FITS[c["fit"]]
        rerr === nothing || continue      # reported above
        o = ORC["results"][c["id"]]
        res, err, ws = capture(() -> (c["fun"] == "anova" ? MP.anova : MP.predict)(rb; kwargs(c["args"])...))
        if haskey(o, "error")
            @test err == o["error"]
            continue
        end
        if c["id"] == TIE
            if err === nothing
                @test res.QM > 1e14 && isequal(Float64(coalesce(res.QMp, NaN)), NaN) && ws == o["warnings"]
            else
                @test err == "Could not obtain the cluster-robust Wald test (use verbose=TRUE for more details)."
            end
            ev = eigvals(Symmetric(rb.vb))
            @test abs(ev[1]) < 1e-13 * ev[end]       # singular: whether chol() succeeds is decided by rounding
            @test_skip res.QM == num(o["result"]["QM"]["num"][1])
            continue
        end
        @test err === nothing
        @test ws == o["warnings"]
        err === nothing || continue
        r = o["result"]
        bad = if c["fun"] == "predict"
            cmp_predict(res, r, ())
        elseif res isa MP.ListAnovaRma
            length(res.tests) == length(r) ? reduce(vcat, [cmp_anova(a, r[join(length(a.btt) > 1 ? [first(a.btt), last(a.btt)] : a.btt, ":")]["sub"]) for a in res.tests]) : ["number of tests"]
        else
            cmp_anova(res, r)
        end
        isempty(bad) || println(c["id"], ": ", join(bad, " | "))
        @test isempty(bad)
        if !any(occursin("NaN", z) for z in o["print"])
            @test lines(sprint(show, MIME"text/plain"(), res)) == lines(join(o["print"], "\n"))
        end
    end
end
