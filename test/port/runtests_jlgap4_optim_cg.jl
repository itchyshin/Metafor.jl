# SPDX-License-Identifier: GPL-2.0-only
# The conjugate gradient method of optim() (R's cgmin(), with R's numerical gradient) against real R on smooth test
# functions (oracle_jlgap4_ls/make_optim_cg.R). par, value, counts and the convergence code must agree.
using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap4_ls", "optim_cg.json"))
F = Dict(
  "rosen"  => x -> 100*(x[2]-x[1]^2)^2 + (1-x[1])^2,
  "beale"  => x -> (1.5-x[1]+x[1]*x[2])^2 + (2.25-x[1]+x[1]*x[2]^2)^2 + (2.625-x[1]+x[1]*x[2]^3)^2,
  "booth"  => x -> (x[1]+2*x[2]-7)^2 + (2*x[1]+x[2]-5)^2,
  "himmel" => x -> (x[1]^2+x[2]-11)^2 + (x[1]+x[2]^2-7)^2,
  "quart3" => x -> sum((x .- [1,2,3]).^4) + sum((x .- [1,2,3]).^2),
  "poly3"  => x -> x[1]^2 + x[1]^4/12 + (x[2]-x[1])^2 + 0.5*x[3]^2 + (x[3]-x[2])^2 + 0.1*x[1]*x[3]^3 + 0.2*x[2]^4,
  "expq"   => x -> exp(x[1]) + exp(-x[1]) + (x[2]-x[1])^2 + 0.5*x[3]^2 + (x[3]-x[2])^2)
nok = 0; fails = String[]
for c in O
    global nok
    r = Metafor._sel_optim_cg(F[c["fn"]], Float64.(c["start"]); maxit=Int(c["maxit"]), type=Int(c["type"]))
    pd = maximum(abs.(r.par .- Float64.(c["par"])) ./ max.(abs.(Float64.(c["par"])), 1e-8))
    # expq calls exp(): Julia's exp and the system exp of R can differ in the last bit, which moves the end point
    # (same path and counts) by up to 1e-4 here; the other functions use only + - * / and ^ and must agree closely
    ok = pd < (c["fn"] == "expq" ? 1e-3 : 1e-9) && isapprox(r.value, c["value"]; rtol=1e-9, atol=1e-12) && collect(r.counts) == Int.(c["counts"]) && r.convergence == c["convergence"]
    ok ? (nok += 1) : push!(fails, "$(c["fn"]) start=$(c["start"]) type=$(c["type"]) maxit=$(c["maxit"]): par diff $pd, counts $(r.counts) vs $(c["counts"]), conv $(r.convergence) vs $(c["convergence"])")
end
println("optim CG: $nok of $(length(O)) cases equal R's")
foreach(f -> println("FAIL ", f), fails)
@testset "optim CG" begin; @test isempty(fails); end
