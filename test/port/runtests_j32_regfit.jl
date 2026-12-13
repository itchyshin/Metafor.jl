# SPDX-License-Identifier: GPL-2.0-only
# J32 lane jl-selmodel-profile (14 December 2026): the slab and control elements of an rma.uni fit follow R.
# R: x$slab is the integer vector of ids when no slab was given (slab.null TRUE) or an integer slab, else the labels;
#    x$control is the list the user passed (list() when none). The port kept the labels as text and the merged control list.
# Oracle: oracle_j32_regfit/oracle-regfit.json (make_regfit.R, live R 4.6.0 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=<env with JSON> test/port/runtests_j32_regfit.jl
# (METAFOR_SRC=<folder> runs it on another copy of src.)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(get(ENV, "METAFOR_SRC", joinpath(@__DIR__, "..", "..", "src")), "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_j32_regfit", "oracle-regfit.json"))
yi = Float64.(O["yi"]); vi = Float64.(O["vi"]); sl = String.(O["slab"])
yiNA = copy(yi); yiNA[[2, 5]] .= NaN
isint(v) = eltype(v) <: Integer
function chk(x, o; ctl=nothing)
    @test x.slab == (o["slab_is_int"] ? Int.(o["slab"]) : String.(o["slab"]))
    @test isint(x.slab) == o["slab_is_int"]
    @test x.slab_null === o["slab_null"]
    @test collect(x.ids) == Int.(o["ids"])
    names = o["control_names"] === nothing ? String[] : o["control_names"] isa AbstractString ? [o["control_names"]] : String.(o["control_names"])
    @test sort(String.(collect(keys(x.control)))) == sort(names)
end
@testset "slab and control of rma.uni fits (R: x\$slab, x\$control)" begin
    chk(quiet(() -> MP.rma_uni(yi, vi)), O["plain"])
    chk(quiet(() -> MP.rma_uni(yi, vi; slab=sl)), O["named"])
    chk(quiet(() -> MP.rma_uni(yiNA, vi)), O["na"])
    chk(quiet(() -> MP.rma_uni(yi, vi; subset=[1, 2, 4:13...])), O["sub"])
    x = quiet(() -> MP.rma_uni(yi, vi; control=Dict(:maxiter => 100, :stepadj => 0.5)))
    chk(x, O["ctl"])
    @test x.control[:maxiter] == 100 && x.control[:stepadj] == 0.5
    chk(quiet(() -> MP.rma_uni(yi, vi; method="DL", control=Dict(:verbose => false))), O["ctl_dl"])
end
@testset "the auxiliary fit of regtest() (R: regtest(...)\$fit)" begin
    chk(quiet(() -> MP.regtest(yi; vi=vi, ret_fit=true))["fit"], O["reg_vec"])
    chk(quiet(() -> MP.regtest(quiet(() -> MP.rma_uni(yi, vi)); ret_fit=true))["fit"], O["reg_fit"])
    chk(quiet(() -> MP.regtest(quiet(() -> MP.rma_uni(yi, vi; slab=sl)); ret_fit=true))["fit"], O["reg_named"])
    chk(quiet(() -> MP.regtest(quiet(() -> MP.rma_uni(yiNA, vi)); ret_fit=true))["fit"], O["reg_na"])
end
@testset "the port's own use of the labels and the control list is unchanged" begin
    x = quiet(() -> MP.rma_uni(yi, vi))
    @test MP._slabs(x) == string.(1:13)
    @test MP._fullcontrol(x) isa AbstractDict && haskey(MP._fullcontrol(x), :maxiter)
    @test MP._slabs(quiet(() -> MP.rma_uni(yi, vi; slab=sl))) == sl
end
