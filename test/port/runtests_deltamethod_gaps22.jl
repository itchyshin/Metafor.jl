# deltamethod(): four gaps against live R (metafor 5.3-4, calculus 1.1.0); oracle_dm_gaps22/make-dm-gaps22.R.
#  1. an Inf or NaN among the function values at a stencil point: the finite elements are R's to the last bit
#  2. a function that returns logical values: R stops with "Error when computing the gradient."
#  3. sqrt(x) at 0 and 1e-12 (Julia's sqrt throws a DomainError where R gives NaN): NaN standard error and vcov
#  4. order 3 with two or more coefficients
# Where R's libraries are in use (macOS arm64) the numbers are compared bit for bit; elsewhere to 1e-6.
using Test, Printf
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

Vm(p) = [i == j ? (4 + i) / 16 : (-1.0)^(i + j) / 64 for i in 1:p, j in 1:p]
const V1 = fill(0.25, 1, 1)
fq(x) = (p = length(x); s = sum(x .* x); [s + prod(x), x[1] / (1 + x[p]^2), sqrt(2 + s)])
const BASE = [0.5, -1.25, 2.0, 0.75, -0.375]
const CASES = Dict{String,Any}()
for o in 1:3
    CASES["pole2d o$o"] = () -> MP.deltamethod([0.5, 1.0], Vm(2); fun=x -> [x[1] / (x[1] - 0.5), x[2]], order=o)
    CASES["infvalue o$o"] = () -> MP.deltamethod([0.0, 1.0], Vm(2); fun=x -> [1 / x[1], x[2]], order=o)
    CASES["infvalue3 o$o"] = () -> MP.deltamethod([0.0, 1.0, 0.5], Vm(3); fun=x -> [1 / x[1], x[2] * x[3], x[3] + x[2]], order=o)
    CASES["bool o$o"] = () -> MP.deltamethod([0.5, 1.0], Vm(2); fun=x -> true, order=o)
    CASES["boolvec o$o"] = () -> MP.deltamethod([0.5, 1.0], Vm(2); fun=x -> [true, false], order=o)
    CASES["booldep o$o"] = () -> MP.deltamethod([0.5, 1.0], Vm(2); fun=x -> x[1] > 0.5, order=o)
    CASES["sqrt0 o$o"] = () -> MP.deltamethod([0.0], V1; fun=x -> sqrt(x[1]), order=o)
    CASES["sqrt1e-12 o$o"] = () -> MP.deltamethod([1e-12], V1; fun=x -> sqrt(x[1]), order=o)
end
for p in 2:5
    CASES["grid p$p o3"] = () -> MP.deltamethod(BASE[1:p], Vm(p); fun=fq, order=3)
end

hexv(s) = [parse(Float64, t) for t in split(s)]
same(a, b) = length(a) == length(b) && all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] === b[i], eachindex(a))
close_(a, b) = length(a) == length(b) && all(i -> (isnan(a[i]) && isnan(b[i])) || (isinf(a[i]) && a[i] == b[i]) ||
                                              abs(a[i] - b[i]) <= 1e-6 * max(1.0, abs(b[i])), eachindex(a))

@testset "deltamethod: gaps of 22 December" begin
    bitwise = MP.MvROrder.ON[]
    seen = 0
    for line in eachline(joinpath(@__DIR__, "oracle_dm_gaps22", "dm-gaps22-r534.txt"))
        id, rest = split(line, "\t"; limit=2)
        seen += 1
        if startswith(rest, "ERR")
            err = try; CASES[id](); nothing; catch e; e; end
            @test err isa ArgumentError
            @test err isa ArgumentError && occursin("Error when computing the gradient.", err.msg)
        else
            se_s, v_s = split(rest[4:end], "|")
            r = try; CASES[id](); catch e; e; end
            @test r isa MP.DeltaMethod
            r isa MP.DeltaMethod || continue
            se, v = hexv(se_s), hexv(v_s)
            if bitwise
                @test same(Float64.(r.tab.se), se)
                @test same(vec(r.vcov), v)
            else
                @test close_(Float64.(r.tab.se), se)
                @test close_(vec(r.vcov), v)
            end
        end
    end
    @test seen == 28
end
