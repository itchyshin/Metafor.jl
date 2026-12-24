# deltamethod() against metafor 5.3-4 (calculus 1.1.0), 289 calls of orders 1 to 3 (oracle_dm_rorder/make-deltamethod.R).
# Where R's libraries are in use (macOS arm64) the numerical derivatives and the matrix products are summed in R's order
# and vcov is R's to the last bit, apart from one third-order case that is one rounding step away. Elsewhere the sums
# are Julia's and only agreement is tested.
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const V2 = [0.04 0.012; 0.012 0.09]
const V3 = [0.05 0.01 0.0; 0.01 0.08 0.02; 0.0 0.02 0.06]
const FUNS = Dict(
    "prod" => (a, b) -> a * b, "ratio" => (a, b) -> a / b, "poly" => (a, b) -> a * a * b + b * b - a,
    "sq" => (a, b) -> sqrt(a * a + b * b + 1), "zero" => (a, b) -> b,
    "m" => x -> [x[1] + x[2] + x[3], x[1] * x[2], x[3] / (1 + x[1] * x[1])],
    "one" => x -> x[1] * x[2] * x[3] + x[3] * x[3],
    "two" => x -> [sqrt(2 + x[1] * x[1]), x[2] / (3 + x[3] * x[3])],
    "u" => x -> x[1] * x[1] * x[1] / (1 + x[1] * x[1]))

@testset "deltamethod in R's order" begin
    bitwise = MP.MvROrder.ON[]
    n = 0; same = 0
    for line in eachline(joinpath(@__DIR__, "oracle_dm_rorder", "deltamethod-r534.txt"))
        left, right = split(line, "|")
        t = split(left)
        name = t[3]; order = parse(Int, t[4])
        x = parse.(Float64, t[5:end]); want = parse.(Float64, split(right))
        V = name == "zero" ? [0.031 0.0; 0.0 0.0] : t[1] == "1" ? 0.25 : t[1] == "2" ? V2 : V3
        got = vec(MP.vcov(MP.deltamethod(x, V; fun=FUNS[name], order=order)))
        n += 1
        same += all(got .=== want)
        # "zero": the exact answer is 0 and both numbers are rounding residue
        name == "zero" || @test maximum(abs.(got .- want)) <= (bitwise ? 1e-14 : 1e-5) * maximum(abs.(want))
    end
    @test n == 289
    bitwise && @test same >= 288
end
