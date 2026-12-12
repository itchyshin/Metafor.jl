# SPDX-License-Identifier: GPL-2.0-only
# J28: radial() of an rma.mv fit (and robust(rma.mv)) stops with R's text (oracle: oracle_j28/make_j28_radial.R, metafor 5.3-4).
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j28_radial_mv.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
d = MP.load_dataset("dat.bcg")
e = MP.escalc("RR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg)
x = with_logger(() -> MP.rma_mv(e.yi, e.vi; random=["~ 1 | trial"], data=(trial=d.trial,)), NullLogger())
r = with_logger(() -> MP.robust(x; cluster=d.trial), NullLogger())
orc = readlines(joinpath(@__DIR__, "oracle_j28", "radial_mv_msg.txt"))
msg(o) = try; MP.radial(o; draw=false); "NO ERROR"; catch err; err isa ArgumentError ? err.msg : sprint(showerror, err); end
@testset "radial(rma.mv) matches R" begin
    @test msg(x) == orc[1]
    @test msg(r) == orc[2]
end
