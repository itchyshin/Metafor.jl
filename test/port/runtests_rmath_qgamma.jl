# R's qchisq() / qgamma() ported from R's nmath (src/port/rmath_nmath.jl, module RNmath), and its use for the rma.ls scale CIs by refit
# (confint: objective = qchisq(1 - level, df = 1), `_lsr_qchisq1`; a table of seven levels did this before).
#
# Bit for bit against live R 4.6.0 on macOS arm64 (R is compiled there with fused multiply-adds; the port fuses the same expressions);
# elsewhere R's algorithm runs in plain double arithmetic and is compared at 1e-12 relative (no bit claim off macOS arm64).
# Oracle: oracle_rmath_qgamma/qchisq_grid.tsv, made by oracle_rmath_qgamma/make_qchisq.R: qchisq on 24 + 20 dfs (1e-12 to 1e6) x 86 probabilities
# (1e-300 to 1 - 2e-16, both tails) and 13 log-probabilities (-1e-20 to -1e4, both tails), qgamma with scales, and the levels of confint.
# The test runs R live (Rscript with R_LIBS_SITE= and R_LIBS=$METAFOR_R_LIBS, default /Users/z3437171/metafor-work/Rlib-5.3-4) on a second grid
# with another seed; without R only the stored file is used.
using Test
isdefined(Main, :Metafor) || @eval using Metafor      # a runner may include src/Metafor.jl into Main first
const MP = Main.Metafor
const ODIR = joinpath(@__DIR__, "oracle_rmath_qgamma")
const ARM_MAC = Sys.isapple() && Sys.ARCH === :aarch64

pnum(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
function read_grid(path)
    rows = NamedTuple[]
    for (i, l) in enumerate(eachline(path))
        i == 1 && continue
        f, p, a, b, lo, lg, v = split(l, '\t')
        push!(rows, (fun=String(f), p=pnum(p), a=pnum(a), b=pnum(b), lower=lo == "1", log=lg == "1", value=pnum(v)))
    end
    rows
end
same(x, y) = x === y || (isnan(x) && isnan(y))
close_(x, y) = same(x, y) || (isfinite(x) && isfinite(y) && abs(x - y) <= 1e-12 * max(abs(x), abs(y), floatmin(Float64)))
agree(x, y) = ARM_MAC ? same(x, y) : close_(x, y)

function rvalue(r)
    r.fun == "qchisq" && return MP.RNmath.qchisq(r.p, r.a; lower_tail=r.lower, log_p=r.log)
    r.fun == "qgamma" && return MP.RNmath.qgamma(r.p, r.a, r.b, r.lower, r.log)
    return MP._lsr_qchisq1(r.p)       # ls_level: R's qchisq(1 - level, 1)
end

function live_grid()
    libs = get(ENV, "METAFOR_R_LIBS", "/Users/z3437171/metafor-work/Rlib-5.3-4")
    rs = Sys.which("Rscript")
    (rs === nothing || !isdir(libs)) && return nothing
    out = tempname() * ".tsv"
    cmd = addenv(Cmd(`$rs make_qchisq.R $out 777 120`; dir=ODIR), "R_LIBS_SITE" => "", "R_LIBS" => libs)
    ok = try; success(pipeline(cmd; stdout=devnull, stderr=devnull)); catch; false; end
    ok && isfile(out) ? out : nothing
end

function check(rows; label)
    bad = NamedTuple[]
    for r in rows
        v = rvalue(r)
        agree(v, r.value) || push!(bad, (r..., got=v))
    end
    for b in Iterators.take(bad, 6)
        @info "$label mismatch" b
    end
    return length(bad)
end

@testset "RNmath.qchisq / qgamma against R" begin
    stored = read_grid(joinpath(ODIR, "qchisq_grid.tsv"))
    @test length(stored) > 11000
    @testset "stored grid ($(length(stored)) rows)" begin
        @test check(stored; label="stored") == 0
        @test check(filter(r -> r.fun == "qchisq" && !r.log && r.lower, stored); label="stored lower") == 0
    end
    lg = live_grid()
    if lg === nothing
        @info "runtests_rmath_qgamma: Rscript or the R library not found; live grid skipped"
    else
        live = read_grid(lg)
        @testset "live R, another seed ($(length(live)) rows)" begin
            @test check(live; label="live") == 0
        end
    end
end

@testset "rma.ls scale CI objective is R's qchisq(1 - level, 1) for every level" begin
    lev = filter(r -> r.fun == "ls_level", read_grid(joinpath(ODIR, "qchisq_grid.tsv")))
    @test length(lev) == 19
    # the levels of the old lookup table and levels it never had (0.025, 0.15, 0.4, 0.9, ...: the exact quantile was used there)
    @test all(r -> agree(MP._lsr_qchisq1(r.p), r.value), lev)
    @test all(r -> agree(MP.RNmath.qchisq(1 - r.p, 1.0), r.value), lev)
end

@testset "boundaries and edge cases (R's own conventions)" begin
    q = MP.RNmath.qchisq
    @test q(0.0, 3.0) == 0.0 && q(1.0, 3.0) == Inf
    @test q(0.0, 3.0; lower_tail=false) == Inf && q(1.0, 3.0; lower_tail=false) == 0.0
    @test q(-1e-3, 2.0; log_p=true) > 0 && q(0.0, 2.0; log_p=true) == Inf
    @test isnan(q(1.5, 2.0)) && isnan(q(0.5, -1.0)) && isnan(q(NaN, 1.0))
    @test q(0.5, 0.0) == 0.0
end
