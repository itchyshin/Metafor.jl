# SPDX-License-Identifier: GPL-2.0-only
# nlminb (PORT routine DRMNF, src/port/nlminb_drmnf.jl) against R's nlminb(): 44 named cases and 2,300 seeded
# random objectives. Required identical: par and objective as bit patterns, convergence code, iteration count,
# function and gradient evaluation counts, message, number of NaN objective values, number of objective calls.
#
# Expected values: test/port/oracle_nlminb_drmnf/expected.json, written by make_expected.py in that folder from the
# Python translation of the same Fortran, and every case checked there against real R 4.6.0 nlminb() (arm64, reference
# BLAS). The bitwise target is arm64; the objectives call exp and log of the system math library, as R does.
# Run: julia --project=test/port test/port/runtests_nlminb_drmnf.jl
using Test, Base64
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "port", "nlminb_drmnf.jl"))
using .NlminbDrmnf: nlminb

const _LM = NlminbDrmnf._LIBM
_cexp(x::Float64) = ccall((:exp, _LM), Float64, (Float64,), x)
_clog(x::Float64) = x < 0 ? NaN : x == 0 ? -Inf : ccall((:log, _LM), Float64, (Float64,), x)
_csqrt(u::Float64) = u < 0 ? NaN : sqrt(u)

# The objective families of the Stage 2 tests (cases.py), in the same operation order.
function mk(fam::String, n::Int, p::Vector{Float64})
    if fam == "rosen"
        return function (x)
            s = 0.0
            for i in 1:2:n
                t1 = x[i + 1] - x[i] * x[i]
                t2 = 1 - x[i]
                s = s + (100 * (t1 * t1) + t2 * t2)
            end
            s
        end
    elseif fam == "quad"
        A = p[1:n * n]; b = p[n * n + 1:n * n + n]
        return function (x)
            s = 0.0
            for i in 1:n
                t = 0.0
                for j in 1:n
                    t = t + A[(i - 1) * n + j] * x[j]
                end
                s = s + x[i] * t
            end
            bx = 0.0
            for i in 1:n
                bx = bx + b[i] * x[i]
            end
            0.5 * s - bx
        end
    elseif fam == "powell"
        return function (x)
            s = 0.0
            for i in 1:4:n
                a = x[i] + 10 * x[i + 1]
                b = x[i + 2] - x[i + 3]
                c = x[i + 1] - 2 * x[i + 2]
                e = x[i] - x[i + 3]
                s = s + (((a * a + 5 * (b * b)) + (c * c) * (c * c)) + 10 * ((e * e) * (e * e)))
            end
            s
        end
    elseif fam == "wood"
        k1 = p[1]; k2 = p[2]
        return function (x)
            a = x[2] - x[1] * x[1]
            b = 1 - x[1]
            c = x[4] - x[3] * x[3]
            e = 1 - x[3]
            g = x[2] - 1
            h = x[4] - 1
            ((((100 * (a * a) + b * b) + 90 * (c * c)) + e * e) + k1 * ((g * g) + (h * h))) + k2 * (g * h)
        end
    elseif fam == "plateau"
        c = p[1:n]; w = p[n + 1]
        return function (x)
            s = 0.0
            for i in 1:n
                a = abs(x[i] - c[i]) - w
                if a > 0
                    s = s + a * a
                end
            end
            s
        end
    elseif fam == "sqrtnan"
        t = p[1:n]; sh = p[n + 1]
        return function (x)
            s = 0.0
            for i in 1:n
                u = x[i] + sh
                r = _csqrt(u)
                r = r - t[i]
                s = s + r * r
            end
            s
        end
    elseif fam == "neglog"
        c = p[1:n]
        return function (x)
            s = 0.0
            for i in 1:n
                r = _clog(x[i])
                s = s + (0.5 * (x[i] * x[i]) - c[i] * r)
            end
            s
        end
    elseif fam == "logistic"
        m = length(p) ÷ (n + 1)
        X = p[1:m * n]; y = p[m * n + 1:m * n + m]
        return function (x)
            s = 0.0
            for r in 1:m
                eta = 0.0
                for j in 1:n
                    eta = eta + X[(r - 1) * n + j] * x[j]
                end
                e = _cexp(eta)
                s = s + (_clog(1 + e) - y[r] * eta)
            end
            s
        end
    elseif fam == "brown"
        k1 = p[1]; k2 = p[2]
        return function (x)
            a = x[1] - k1
            b = x[2] - k2
            c = x[1] * x[2] - 2
            (a * a + b * b) + c * c
        end
    elseif fam == "beale"
        return function (x)
            a = (1.5 - x[1]) + x[1] * x[2]
            b = (2.25 - x[1]) + x[1] * (x[2] * x[2])
            c = (2.625 - x[1]) + x[1] * (x[2] * (x[2] * x[2]))
            (a * a + b * b) + c * c
        end
    elseif fam == "frot"
        return function (x)
            f1 = (-13 + x[1]) + ((5 - x[2]) * x[2] - 2) * x[2]
            f2 = (-29 + x[1]) + ((x[2] + 1) * x[2] - 14) * x[2]
            f1 * f1 + f2 * f2
        end
    elseif fam == "himmel"
        return function (x)
            a = (x[1] * x[1] + x[2]) - 11
            b = (x[1] + x[2] * x[2]) - 7
            a * a + b * b
        end
    elseif fam == "quartic"
        c = p[1:n]
        return function (x)
            s = 0.0
            for i in 1:n
                t = x[i] - c[i]
                t2 = t * t
                s = s + (t2 * t2 + 0.125 * (x[i] * x[i]))
            end
            s
        end
    elseif fam == "poly1"
        return x -> ((x[1] * x[1]) * (x[1] * x[1]) - 3 * (x[1] * (x[1] * x[1]))) + 2
    elseif fam == "expfl1"
        return x -> (x[1] - 3) * (x[1] - 3) + _cexp(-x[1])
    elseif fam == "abskink"
        c = p[1:n]
        return function (x)
            s = 0.0
            for i in 1:n
                s = s + (abs(x[i] - c[i]) + 0.0009765625 * (x[i] * x[i]))
            end
            s
        end
    elseif fam == "floornoise"
        c = p[1:n]
        return function (x)
            s = 0.0
            for i in 1:n
                t = x[i] - c[i]
                s = s + (t * t + 6.103515625e-05 * floor(x[i] * 1000))
            end
            s
        end
    elseif fam == "expsum"
        return function (x)
            s = 0.0
            for i in 1:n
                s = s + (_cexp(x[i]) - 2 * x[i])
            end
            for i in 1:n - 1
                s = s + 0.125 * (x[i] * x[i + 1])
            end
            s
        end
    elseif fam == "infbox"
        c = p[1:n]
        return function (x)
            s = 0.0
            for i in 1:n
                abs(x[i]) > 3 && return Inf
                t = x[i] - c[i]
                s = s + t * t
            end
            s
        end
    end
    error("unknown family $fam")
end

_f64(s::AbstractString) = Float64[reinterpret(Float64, ltoh(u)) for u in reinterpret(UInt64, base64decode(s))]
_bits(a) = reinterpret.(UInt64, collect(Float64, a))
_msg(m) = m isa AbstractVector ? join(m, " | ") : m

# Bitwise agreement in every case is promised on arm64 macOS, where the expected values were made. The algorithm
# itself uses only correctly rounded operations (and three pow() calls); the objectives of four families call exp
# or log of the system math library, which may round a value differently on another system. There, identity is
# required for the 15 families without exp and log, and for at least 95 percent of the other cases
# (measured on x86_64 Linux with glibc: 65 of 2344 differ, all in the four families). Set
# METAFOR_NLMINB_STRICT=1 to require identity everywhere.
const LIBM_FAMILIES = ("neglog", "logistic", "expfl1", "expsum")
const STRICT = (Sys.ARCH === :aarch64 && Sys.isapple()) || get(ENV, "METAFOR_NLMINB_STRICT", "0") == "1"

function run_cases()
    O = JSON.parsefile(joinpath(@__DIR__, "oracle_nlminb_drmnf", "expected.json"))
    ncase = 0; nbad = 0; bad = String[]; nbad_nolibm = 0
    for c in O["cases"]
        name, fam, n, cn, inp, par_e, obj_e, conv, iter, nf, ng, msg, nanw, calls = c
        vals = _f64(inp)
        start = vals[1:n]; scale = vals[n + 1:2n]
        nc = length(cn)
        control = Pair{String,Float64}[String(cn[k]) => vals[2n + k] for k in 1:nc]
        params = vals[2n + nc + 1:end]
        f = mk(String(fam), Int(n), params)
        r = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            nlminb(start, f; scale=scale, control=control, trace_io=devnull)
        end
        ok = _bits(r.par) == _bits(_f64(par_e)) && _bits([r.objective]) == _bits(_f64(obj_e)) &&
             r.convergence == conv && r.iterations == iter && r.evaluations.function == nf &&
             r.evaluations.gradient == ng && _msg(r.message) == msg && r.nan_warnings == nanw &&
             r.objective_calls == calls
        ncase += 1
        if !ok
            nbad += 1
            fam in LIBM_FAMILIES || (nbad_nolibm += 1)
            length(bad) < 20 && push!(bad, String(name))
        end
    end
    return ncase, nbad, nbad_nolibm, bad, O["meta"]
end

@testset "nlminb (DRMNF) identical to R" begin
    ncase, nbad, nbad_nolibm, bad, meta = run_cases()
    println("nlminb DRMNF: $ncase cases ($(meta["sets"])); $(meta["r_checked"]) checked against R ($(meta["r_version"]), ",
            "$(meta["r_blas"])); not identical here: $nbad, of which in families without exp and log: $nbad_nolibm",
            isempty(bad) ? "" : " (first: " * join(bad, ", ") * ")")
    @test ncase == 2344
    @test nbad_nolibm == 0
    if STRICT
        @test nbad == 0
    else
        @test nbad <= ncase ÷ 20
    end

    # the control list and the trace output behave as in R
    rosen(x) = (t1 = x[2] - x[1] * x[1]; t2 = 1 - x[1]; 0.0 + (100 * (t1 * t1) + t2 * t2))
    io = IOBuffer()
    r = nlminb([-1.2, 1.0], rosen; control=Dict("trace" => 1, "iter.max" => 2), trace_io=io)
    @test String(take!(io)) == "  0:     24.200000: -1.20000  1.00000\n  1:     11.298089: -0.916319  1.11579\n" *
                               "  2:     3.6832723: -0.878970 0.811671\n  2:     3.6832723: -0.878970 0.811671\n"   # R's output
    @test r.message == "iteration limit reached without convergence (10)" && r.convergence == 1
    @test_logs (:warn, "unrecognized control element named ‘foo’ ignored") nlminb([-1.2, 1.0], rosen; control=["foo" => 1.0])
    # R: ngettext(length(nap), ...) counts every control element, so one unknown name among two gives "elements"
    @test_logs (:warn, "unrecognized control elements named ‘foo’ ignored") nlminb([-1.2, 1.0], rosen; control=["foo" => 1.0, "iter.max" => 200.0])
    @test_logs (:warn, "unrecognized control elements named ‘foo’, ‘bar’ ignored") nlminb([-1.2, 1.0], rosen; control=["foo" => 1.0, "bar" => 2.0])
    @test nlminb([-1.2, 1.0], rosen; control=(var"rel.tol"=-1.0,)).message == "'control' component 'rel.tol' = -1, is out of range"
    @test nlminb([-1.2, 1.0], rosen; scale=[1.0, -1.0]).message == "See PORT documentation.  Code (18)"
    rn = nlminb([-1.2, 1.0], x -> NaN)       # R: 5 warnings "NA/NaN function evaluation", X-convergence (3)
    @test rn.nan_warnings == 5 && rn.message == "X-convergence (3)" && rn.objective == Inf && rn.iterations == 1
end
