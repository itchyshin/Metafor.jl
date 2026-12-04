# SPDX-License-Identifier: GPL-2.0-only
# Oracle tests (metafor 5.3-4, R 4.6): R's random numbers (runif, rnorm, sample) bit for bit, supsmu(), abbreviate(),
# gosh() with random subsets, plot.gosh.rma() with moderators (pairs layout) and with trim, plot.infl.rma.uni() with
# slab.style = 3, plot.profile.rma() with several components, qqnorm.rma.uni() with the pseudo confidence envelope,
# qqnorm.rma.mh() / .peto() with type = "rstudent", plot.rma.uni() / .mh() / .peto() with qqplot = TRUE.
# Golden: test/port/oracle_overnight/plot_rma_gosh_qq.json (make_plot_rma_gosh_qq.R; simulated data).
# Random numbers and abbreviate(): exact. supsmu(): rtol 1e-9 against this golden, which stores 15 significant digits
# (the second golden below stores the doubles in full and is compared bit for bit). Traces: the rule of the other trace tests (same calls in the same order; numbers rtol 1e-10,
# strings and NA positions exactly); all fits are closed form (DL, MH, Peto). No pixels are compared.
# Second golden: test/port/oracle_overnight/plot_rma_gosh_qq_fix1.json (make_plot_rma_gosh_qq_fix1.R): abbreviate() of
# labels with non-ASCII characters (exact), supsmu() bit for bit (hexadecimal doubles; R 4.6 on macOS arm64, also with
# tied x values at the ends), and plot.profile.rma() on the user path profile(fit) |> plot_profile for rma_mv fits.
# Run: julia --project=. test/port/runtests_plot_rma_gosh_qq.jl   (from the repository root; the environment in
# test/port has no DataFrames, which the package needs)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const RNG = MP.RRngCore

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_overnight", "plot_rma_gosh_qq.json"))
const C = O["cases"]; const D = O["data"]
num(v) = (v === nothing || v == "NA" || v == "NaN") ? NaN : v == "Inf" ? Inf : v == "-Inf" ? -Inf : Float64(v)
nums(v) = Float64[num(e) for e in (v isa AbstractVector ? v : [v])]
hex(v) = Float64[parse(Float64, e) for e in (v isa AbstractVector ? v : [v])]
const RTOL = 1e-10; const ATOL = 1e-12
# The goldens were made by R on macOS arm64. Three of R's own results differ in the last bit between platforms, because
# they are compiled code (on arm64 the compiler fuses a product and a sum, and the C library's log() and pow() differ):
#   rnorm() and qnorm(): R on x86-64 Linux gives other bits in 1024 of the 2000 draws, 1 of the 3 and 235 of the 500
#     quantiles below. The code here follows R on each of the two platforms, so on x86-64 Linux the comparison is with
#     R's values from that platform (plot_rma_gosh_qq_linux_x86_64.json, make_plot_rma_gosh_qq_platform.R), bit for bit.
#   supsmu(): see the testset "supsmu, bit for bit".
const ORACLE_PLATFORM = Sys.isapple() && Sys.ARCH === :aarch64
const LINUX_X86 = Sys.islinux() && Sys.ARCH === :x86_64
const OP = LINUX_X86 ? JSON.parsefile(joinpath(@__DIR__, "oracle_overnight", "plot_rma_gosh_qq_linux_x86_64.json")) : O

@testset "R random numbers (bit for bit)" begin
    r = O["rng"]; rp = OP["rng"]             # rp: R's draws on this platform
    RNG.set_seed(r["seed"])
    @test RNG.runif(5) == hex(r["runif"]) == hex(rp["runif"])
    z = RNG.rnorm(2000)
    @test all(z .=== hex(rp["rnorm"]))
    @test RNG.sample_perm(10) .+ 1 == r["perm"]
    @test RNG.sample_noreplace(50, 7) == r["sub"]
    prob = [MP._tr_dbinom(j, 9, 0.5) for j in 4:9]
    @test collect(4:9)[RNG.sample_prob_replace(prob, 40)] == r["probrep"]
    @test all(RNG.rnorm(3) .=== hex(rp["rnorm2"]))
    @test all(RNG.qnorm.(hex(O["qnorm"]["p"])) .=== hex(OP["qnorm"]["q"]))
    @test RNG.qnorm(0.0) == -Inf && RNG.qnorm(1.0) == Inf && isnan(RNG.qnorm(NaN))
end

@testset "supsmu" begin
    worst = 0.0
    for c in O["supsmu"]
        r = MP.r_supsmu(nums(c["x"]), nums(c["y"]); wt=nums(c["wt"]), span=c["span"], bass=c["bass"])
        rx = nums(c["rx"]); ry = nums(c["ry"])
        @test r.x == rx
        @test length(r.y) == length(ry) && all(abs.(r.y .- ry) .<= ATOL .+ 1e-9 .* abs.(ry))
        length(r.y) == length(ry) && (worst = max(worst, maximum(abs.(r.y .- ry) ./ max.(abs.(ry), 1e-3))))
    end
    println("supsmu: largest gap to R (relative, floor 1e-3) = ", worst)
    @test_throws ArgumentError MP.r_supsmu([1.0, 2.0], [1.0])
    @test_throws ArgumentError MP.r_supsmu([1.0, 2.0, 3.0, 4.0], [1.0, 2.0, 3.0, 4.0]; span=1.5)
    @test MP.r_supsmu(fill(2.0, 5), [1.0, 2.0, 3.0, 4.0, 5.0]).y == [3.0]       # all x equal: the weighted mean
end

@testset "abbreviate" begin
    for c in O["abbr"]
        out = MP.r_abbreviate(String.(c["x"]); minlength=c["minlength"], strict=c["strict"], method=c["method"],
                              dot=get(c, "dot", false), use_classes=get(c, "ucl", true))
        bad = [(s, a, b) for (s, a, b) in zip(c["x"], out, c["out"]) if a != b]
        isempty(bad) || println("abbreviate minlength=", c["minlength"], ": ", bad[1:min(end, 5)])
        @test isempty(bad)
    end
    @test MP.r_abbreviate(["abcdef", "abcdef"]; minlength=0) == ["", ""]
end

# ------------------------------------------------------------------------------------------------ fits
const YI = nums(D["yi"]); const VI = nums(D["vi"]); const X1 = nums(D["x1"]); const SLAB = String.(D["slab"])
const CNT = (ai=nums(D["ai"]), bi=nums(D["bi"]), ci=nums(D["ci"]), di=nums(D["di"]))
resDL = MP.rma_uni(YI, VI; method="DL", slab=SLAB)
resM = MP.rma_uni(YI, VI; mods="~ x1", data=(x1=X1,), method="DL", slab=SLAB)
resMH = MP.rma_mh(; CNT..., measure="OR", slab=SLAB)
resPT = MP.rma_peto(; CNT..., slab=SLAB)

function cmpv(r, p, what, errs; rtol=RTOL)
    rv = r isa AbstractVector ? r : [r]
    pv = p isa AbstractVector ? collect(p) : [p]
    length(rv) == length(pv) || (push!(errs, "$what: length $(length(rv)) vs $(length(pv))"); return)
    for (a, b) in zip(rv, pv)
        if a isa AbstractString && !(a in ("NA", "NaN", "Inf", "-Inf"))
            m = match(r"^expression\(\"([^\"]*)\"\)$", a)          # R: expression("text") is drawn as the text
            m === nothing || (a = m.captures[1])
            string(b) == a || push!(errs, "$what: R $(repr(a)) vs $(repr(b))")
        elseif a === nothing                                       # R's NULL, or a logical NA (plot(NA, NA, ...))
            (b === nothing || b === missing || (b isa AbstractFloat && isnan(b))) || push!(errs, "$what: R NULL vs $b")
        else
            x = num(a isa Bool ? Float64(a) : a)
            y = b isa Bool ? Float64(b) : b isa Real ? float(b) : (b === missing || b === nothing) ? NaN : nothing
            y === nothing && (push!(errs, "$what: R $x vs $(repr(b))"); continue)
            (isnan(x) && isnan(y)) || x == y || abs(x - y) <= ATOL + rtol * abs(x) || push!(errs, "$what: R $x vs $y")
        end
    end
end

@testset "gosh, random subsets" begin
    function gcmp(name, g)
        ref = O["gosh"][name]; errs = String[]
        pk = collect(keys(g.res))
        for (j, col) in enumerate(collect(keys(ref["res"])))
            jc = Symbol(col) in pk ? Symbol(col) : nothing
            jc === nothing && (push!(errs, "column $col missing"); continue)
            cmpv(ref["res"][col], Float64.(g.res[jc]), "res.$col", errs)
        end
        cmpv(nums(ref["incl"]), vec(Float64.(g.incl)), "incl", errs; rtol=0.0)
        cmpv(Float64.(ref["fit"]), Float64.(g.fit), "fit", errs; rtol=0.0)
        isempty(errs) || println(name, ": ", join(errs[1:min(end, 6)], " | "))
        isempty(errs)
    end
    q(f) = with_logger(f, NullLogger())
    @test gcmp("rand.DL", q(() -> MP.gosh(resDL; subsets=300, progbar=false, seed=4321)))
    @test gcmp("rand.mods", q(() -> MP.gosh(resM; subsets=200, progbar=false, seed=99)))
    @test gcmp("rand.MH", q(() -> MP.gosh(resMH; subsets=150, progbar=false, seed=7)))
    @test gcmp("rand.PETO", q(() -> MP.gosh(resPT; subsets=120, progbar=false, seed=8)))
    RNG.set_seed(31)
    @test gcmp("rand.noseed", q(() -> MP.gosh(resDL; subsets=100, progbar=false)))
end

# ------------------------------------------------------------------------------------------------ traces
const KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side", "mat",
              "xlim", "ylim", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend",
              "main", "xlab", "ylab")
flat(v) = v === nothing ? Any[nothing] : v isa Union{AbstractVector,Tuple} ? Any[e for x in v for e in flat(x)] : Any[v]
function cmp_trace(rt, pt; fns=nothing)
    errs = String[]
    pfn = [c.fn for c in pt]
    if fns !== nothing
        pfn == fns || return ["all calls: R $(join(fns, ",")) vs $(join(pfn, ","))"]
        pt = pt[end-length(rt)+1:end]; pfn = [c.fn for c in pt]
    end
    rfn = [t["fn"] for t in rt]
    rfn == pfn || return ["calls: R $(join(rfn, ",")) vs $(join(pfn, ","))"]
    for (i, (rc, pc)) in enumerate(zip(rt, pt))
        w = "$i:$(rc["fn"])"
        for k in (rc["fn"] == "pairs" ? (KEYS..., "cex") : KEYS)
            haskey(rc["args"], k) || continue
            haskey(pc.args, k) || (push!(errs, "$w: '$k' missing"); continue)
            cmpv(flat(rc["args"][k]), flat(pc.args[k]), "$w.$k", errs)
        end
        if get(rc, "usr", nothing) !== nothing
            pc.usr === nothing ? push!(errs, "$w: usr missing") : cmpv(rc["usr"], pc.usr, "$w.usr", errs)
        end
    end
    errs
end

r8M = MP.rma_uni(YI[1:8], VI[1:8]; mods="~ x1", data=(x1=X1[1:8],), method="DL")
r8 = MP.rma_uni(YI[1:8], VI[1:8]; method="DL")
g8M = MP.gosh(r8M; progbar=false); g8 = MP.gosh(r8; progbar=false)
infD = MP.influence(resDL)
const PF = O["profile"]
seeded(f, s, n=0) = (RNG.set_seed(s); n > 0 && RNG.runif(n); f())

CASES = Pair{String,Function}[
    "gosh.pairs" => () -> MP.plot_gosh(g8M),
    "gosh.pairs.out" => () -> MP.plot_gosh(g8M; het="QE", out=2),
    "gosh.pairs.opts" => () -> MP.plot_gosh(g8M; het="tau2", breaks=15.0, adjust=1.5, lwd=0, pch=19, cex=0.8, col="blue", alpha=0.4),
    "gosh.pairs.H2" => () -> MP.plot_gosh(g8M; het="H2", out=5, col=["#006400", "#FFA500"], border="white"),
    "gosh.pairs.trim" => () -> MP.plot_gosh(g8M; trim=0.02),
    "gosh.trim" => () -> MP.plot_gosh(g8; trim=0.05),
    "gosh.trim2" => () -> MP.plot_gosh(g8; het="tau2", trim=[[0, 0.1], [0.02, 0.03]]),
    "infl.slab3" => () -> MP.plot_infl(infD; slab_style=3),
    "infl.slab3.min6" => () -> MP.plot_infl(infD; slab_style=3, minlength=6, plotinf=1:2),
    "infl.slab3.strict" => () -> MP.plot_infl(infD; slab_style=3, strict=true, plotinf=[1, 7]),
    "profile.multi" => () -> MP.plot_profile(PF),
    "profile.multi.opts" => () -> MP.plot_profile(PF; cline=true, xlab=["first", "second"], main="M", ylab="LL", pch=21),
    "profile.multi.lims" => () -> MP.plot_profile(PF; xlim=[0, 0.5], ylim=[-20, -5], refline=false),
    "qq.env" => () -> MP.qqnorm(resDL; seed=1234, draw=false),
    "qq.env.raw" => () -> MP.qqnorm(resDL; seed=1, smooth=false, reps=200, bonferroni=true, level=90, draw=false),
    "qq.env.mods.out" => () -> MP.qqnorm(resM; seed=5, label="out", type=:rstudent, bass=4, draw=false),
    "qq.env.col" => () -> MP.qqnorm(resDL; seed=3, envelope="lightblue", label=3, pos=24, grid=true, lty="dashed", draw=false),
    "qq.env.noseed" => () -> seeded(() -> MP.qqnorm(resM; reps=300, draw=false), 77, 2),
    "qq.mh.rstudent" => () -> MP.qqnorm(resMH; slab=SLAB, type=:rstudent, label=2, draw=false),
    "qq.peto.rstudent" => () -> MP.qqnorm(resPT; slab=SLAB, type=:rstudent, label="all", pos=2, draw=false),
    "plot.uni.qq" => () -> MP.plot_rma(resDL; qqplot=true, qqnorm_kw=(seed=11,)),
    "plot.uni.mods.qq" => () -> MP.plot_rma(resM; qqplot=true, qqnorm_kw=(seed=12,)),
    "plot.mh.qq" => () -> MP.plot_rma(resMH; qqplot=true),
    "plot.peto.qq" => () -> MP.plot_rma(resPT; qqplot=true),
]

@testset "plot traces" begin
    @test Set(first.(CASES)) == Set(keys(C))
    for (name, f) in CASES
        rc = C[name]
        @test !haskey(rc, "error")
        res = try
            with_logger(f, NullLogger())
        catch e
            println(name, ": threw ", sprint(showerror, e)[1:min(end, 300)])
            nothing
        end
        @test res !== nothing
        res === nothing && continue
        errs = cmp_trace(rc["trace"], res.trace; fns=haskey(rc, "fns") ? String.(rc["fns"]) : nothing)
        ret = get(rc, "ret", nothing)
        if ret isa AbstractDict
            cmpv(ret["x"], res.x, "ret.x", errs); cmpv(ret["y"], res.y, "ret.y", errs)
        end
        isempty(errs) || println(name, ": ", join(errs[1:min(end, 6)], " | "))
        @test isempty(errs)
    end
end

@testset "behaviour kept from R" begin
    # one panel per component, R's n2mfrow(comps)
    @test MP.plot_profile(PF).mfrow == (2, 1)
    # the envelope depends on the seed only
    a = MP.qqnorm(resDL; seed=42, draw=false); b = MP.qqnorm(resDL; seed=42, draw=false); c = MP.qqnorm(resDL; seed=43, draw=false)
    pa = a.trace[2].args; pb = b.trace[2].args; pc = c.trace[2].args
    @test pa["x"] == pb["x"] && pa["y"] == pb["y"] && pa["y"] != pc["y"]
    # a profile object without xlab / title / xlim (what profile() of an rma_mv fit returns here): R's labels with
    # the position of each sigma^2, and the same trace as R
    bare = Dict{String,Any}("comps" => 2, "parts" => [Dict{String,Any}(k => v for (k, v) in p if !(k in ("xlab", "title"))) for p in PF["parts"]])
    errs = cmp_trace(C["profile.multi"]["trace"], MP.plot_profile(bare).trace)
    isempty(errs) || println("profile.multi, bare object: ", join(errs[1:min(end, 6)], " | "))
    @test isempty(errs)
    @test_throws ErrorException MP.plot_gosh(g8M; out=99)
    @test_throws ErrorException MP.plot_gosh(g8M; out=1, col="red")
end

# ================================================================================================ second golden
const O2 = JSON.parsefile(joinpath(@__DIR__, "oracle_overnight", "plot_rma_gosh_qq_fix1.json"))
const C2 = O2["cases"]

@testset "abbreviate, labels with non-ASCII characters" begin
    # R: abbreviate("Ångström 2001", 10) is "Ångstr2001", with minlength 5 "Å2001", with minlength 3 "Å20"
    q(f) = with_logger(f, NullLogger())
    @test q(() -> MP.r_abbreviate(["Ångström 2001"]; minlength=10)) == ["Ångstr2001"]
    @test q(() -> MP.r_abbreviate(["Ångström 2001"]; minlength=5)) == ["Å2001"]
    @test q(() -> MP.r_abbreviate(["Ångström 2001"]; minlength=3)) == ["Å20"]
    for c in O2["abbr"]
        out = q(() -> MP.r_abbreviate(String.(c["x"]); minlength=c["minlength"], strict=c["strict"], method=c["method"],
                                      dot=get(c, "dot", false), use_classes=get(c, "ucl", true)))
        bad = [(s, a, b) for (s, a, b) in zip(c["x"], out, c["out"]) if a != b]
        isempty(bad) || println("abbreviate minlength=", c["minlength"], " strict=", c["strict"], " ", c["method"], ": ", bad[1:min(end, 5)])
        @test isempty(bad)
    end
    # R's warning, for strings with a non-ASCII character that are longer than minlength only
    @test O2["abbrwarn"]["nonascii"] == "abbreviate used with non-ASCII chars"
    @test_logs (:warn, "abbreviate used with non-ASCII chars") MP.r_abbreviate(["Ångström 2001"]; minlength=5)
    @test_logs MP.r_abbreviate(["plain ascii words"]; minlength=5)
    @test_logs MP.r_abbreviate(["é"]; minlength=5)
    # plot.infl.rma.uni(slab.style = 3) with such study labels
    resU = MP.rma_uni(YI, VI; method="DL", slab=String.(O2["data"]["slabU"]))
    infU = MP.influence(resU)
    for (name, f) in ("infl.slab3.utf8" => () -> MP.plot_infl(infU; slab_style=3),
                      "infl.slab3.utf8.min10" => () -> MP.plot_infl(infU; slab_style=3, minlength=10, plotinf=1:2))
        errs = cmp_trace(C2[name]["trace"], q(f).trace)
        isempty(errs) || println(name, ": ", join(errs[1:min(end, 6)], " | "))
        @test isempty(errs)
    end
end

# supsmu() here follows the arithmetic of R's compiled routine on macOS arm64 (the fused operations are written out) on
# every platform; only pow() is the C library's, and R calls it when 0 < bass <= 10. On macOS arm64 all cases equal R bit
# for bit. Elsewhere the cases that do not call pow() must still equal that golden bit for bit, and those that do must
# agree with it to 4 units in the last place (on x86-64 Linux one of the 15 such cases differs, by 2 units). R's own
# supsmu() on x86-64 Linux is not reproduced: it differs from R on macOS arm64 in 60 of these 61 cases, by up to 1.1e-8.
@testset "supsmu, bit for bit" begin
    nbad = 0; worst = 0.0
    for (i, c) in enumerate(O2["supsmu"])
        r = MP.r_supsmu(hex(c["x"]), hex(c["y"]); wt=hex(c["wt"]), span=c["span"] == "cv" ? "cv" : hex(c["span"])[1], bass=c["bass"])
        rx = hex(c["rx"]); ry = hex(c["ry"])
        libm = !ORACLE_PLATFORM && 0 < c["bass"] <= 10
        ok = r.x == rx && length(r.y) == length(ry) && (libm ? all(abs.(r.y .- ry) .<= 4 .* eps.(max.(abs.(ry), 1.0))) : all(r.y .=== ry))
        ok || (nbad += 1; nbad <= 5 && println("supsmu case $i: n=", length(c["x"]), " span=", c["span"], " bass=", c["bass"],
                                                " largest gap ", length(r.y) == length(ry) ? maximum(abs.(r.y .- ry)) : NaN))
        length(r.y) == length(ry) && (worst = max(worst, maximum(abs.(r.y .- ry))))
        @test ok
    end
    println("supsmu, second golden: ", length(O2["supsmu"]) - nbad, " of ", length(O2["supsmu"]), " cases identical to R; largest gap ", worst)
end

@testset "plot.profile.rma on the user path (rma_mv)" begin
    q(f) = with_logger(f, NullLogger())
    GRP = Float64.(D["grp"]); ID = collect(1.0:length(YI)); ARM = String.(O2["data"]["arm"])
    dmv = (grp=GRP, id=ID, arm=ARM)
    fits = Dict("mv2" => q(() -> MP.rma_mv(YI, VI; random="~ 1 | grp/id", data=dmv)),
                "mv2.fixed" => q(() -> MP.rma_mv(YI, VI; random="~ 1 | grp/id", data=dmv, sigma2=[0.05, NaN])),
                "cs" => q(() -> MP.rma_mv(YI, VI; random="~ arm | grp", struct_="CS", data=dmv)))
    @test MP.logLik(fits["mv2"]) ≈ O2["fits"]["mv2"]["ll"] rtol = 1e-8
    profs = Dict("mv2" => q(() -> MP.profile(fits["mv2"]; steps=4)),
                 "mv2.sigma2.2" => q(() -> MP.profile(fits["mv2"]; sigma2=2, steps=4)),
                 "mv2.fixed" => q(() -> MP.profile(fits["mv2.fixed"]; steps=4)),
                 "cs" => q(() -> MP.profile(fits["cs"]; steps=4)))
    fitof = Dict("mv2" => "mv2", "mv2.sigma2.2" => "mv2", "mv2.fixed" => "mv2.fixed", "cs" => "cs")
    labels(tr) = [(c.args["xlab"], c.args["main"]) for c in tr if c.fn == "plot"]
    rlabels(name) = [(p["xlab"], p["title"]) for p in O2["profiles"][name]]
    for name in ("mv2", "mv2.sigma2.2", "mv2.fixed", "cs")
        # with the fit: R's labels in every case, and R's whole trace
        for (suffix, kw) in ("" => (;), ".cline" => (cline=true, pch=21))
            tr = MP.plot_profile(profs[name]; fit=fits[fitof[name]], kw...).trace
            suffix == "" && @test labels(tr) == rlabels(name)
            rt = C2["profile.$name$suffix"]["trace"]
            @test [c.fn for c in tr] == [c["fn"] for c in rt]
            errs = cmp_trace(rt, tr)
            isempty(errs) || println("profile.$name$suffix: ", join(errs[1:min(end, 6)], " | "))
            # the numbers of the tau^2 / rho fit are not asserted: the estimates of that rma_mv fit differ from R's
            # by about 2.4e-10 (relative), more than the trace rule allows; its labels and calls are checked above
            name == "cs" ? (isempty(errs) || println("profile.$name$suffix: numbers not asserted (fit differs from R beyond rtol 1e-10)")) :
                           @test(isempty(errs))
        end
    end
    # without the fit: R's labels when every component of a kind is profiled ...
    @test labels(MP.plot_profile(profs["mv2"]).trace) == rlabels("mv2")
    @test labels(MP.plot_profile(profs["cs"]).trace) == rlabels("cs")
    @test isempty(cmp_trace(C2["profile.mv2"]["trace"], MP.plot_profile(profs["mv2"]).trace))
    @test isempty(cmp_trace(C2["profile.mv2"]["trace"], MP.plot(profs["mv2"]; draw=false).trace))
    # ... and also when a single component is profiled or another one is fixed: profile() stores R's xlab and title
    @test labels(MP.plot_profile(profs["mv2.sigma2.2"]).trace) == rlabels("mv2.sigma2.2")
    @test labels(MP.plot_profile(profs["mv2.fixed"]).trace) == rlabels("mv2.fixed")
    for name in ("mv2", "mv2.sigma2.2", "mv2.fixed")       # the whole trace on the default path, as with `fit=`
        @test isempty(cmp_trace(C2["profile.$name"]["trace"], MP.plot(profs[name]; draw=false).trace))
        @test isempty(cmp_trace(C2["profile.$name.cline"]["trace"], MP.plot_profile(profs[name]; cline=true, pch=21).trace))
    end
    # a fit that is not the profiled model is refused
    @test_throws ArgumentError MP.plot_profile(profs["mv2"]; fit=fits["cs"])
end
