# SPDX-License-Identifier: GPL-2.0-only
# Successor of runtests_l4_addpoly_glmm_mv.jl on the merged tree (merge C, 16 Dec 2026); the original file is untouched. By design (case now matches R): with lme4's
# order of arithmetic in rma_glmm (Metafor.GlmmROrder.ON[], default on macOS arm64 when R's libRlapack and vecLib load) the rma.glmm UM.FS fit equals R's end point,
# so the two UM.FS addpoly cases (glmm_UMFS_row-1, glmm_UMFS_level90) now match R and the original @test_broken for them ends as "Unexpected Pass". Here they are plain @test
# when the path is on, and stay @test_broken where it is off. glmm_CMEL_row-1 stays @test_broken: R's CM.EL default Hessian is not copied (owner ruling of 16 Dec 2026), which moves the label.
# SPDX-License-Identifier: GPL-2.0-only
# L4 fault 5 (16 Dec 2026): addpoly() of an rma.glmm and an rma.mv fit after forest(<rma.uni>, ylim = c(-3, 16)), the graphics calls of the
# addpoly step, against live R 5.3-4 (oracle_l4/make_addpoly_glmm_mv.R, trace harness of the argument sweep). Compared: the sequence of calls,
# text labels exactly, numbers kind B (|port - R| <= 1e-8 + 1e-6 |R|; the tolerance of the sweep), polygon length, first and last 5 values and the
# sum of x and y.
# The rma.glmm cases are @test_broken, not loosened: the fitted estimate itself differs from R's (UM.FS end point 3e-5, the L2 question, glmm in
# lme4 arithmetic; CM.EL, the open ruling G2), which moves the polygon and the label; addpoly takes the fit's numbers as they are. They turn into an
# error here (Unexpected Pass) when the fits agree.
# Run: OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_l4_addpoly_glmm_mv.jl   (JSON from another environment on JULIA_LOAD_PATH)
using Test, Logging, JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_l4", "addpoly_glmm_mv.json"))
kb(a, b) = (isnan(a) && isnan(b)) || abs(a - b) <= 1e-8 + 1e-6 * abs(b)
fl(v) = Float64[(z === nothing || z == "NA") ? NaN : Float64(z) for z in (v isa AbstractVector ? v : [v])]
b = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
uD = MP.rma_uni(e.yi, e.vi; method="DL")
k0 = MP.load_dataset("dat.konstantopoulos2011")
mv = quiet(() -> MP.rma_mv(Float64.(k0.yi), Float64.(k0.vi); random="~ 1 | district/school", data=(district=Int.(k0.district), school=Int.(k0.school))))
gl = quiet(() -> MP.rma_glmm(; measure="OR", ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg))
glc = quiet(() -> MP.rma_glmm(; measure="OR", ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg, model="CM.EL"))
const FITS = Dict("mv" => mv, "gl" => gl, "glc" => glc)
const BROKEN = Metafor.GlmmROrder.ON[] ? Set(["glmm_CMEL_row-1"]) : Set(["glmm_UMFS_row-1", "glmm_UMFS_level90", "glmm_CMEL_row-1"])
function compare(calls, ocalls)
    length(calls) == length(ocalls) || return false
    for (c, oc) in zip(calls, ocalls)
        c.fn == oc["fn"] || return false
        for (k, ov) in oc["args"]
            haskey(c.args, k) || return false
            pv = c.args[k]
            pv isa AbstractVector && length(pv) == 1 && !(ov isa AbstractDict) && (pv = pv[1])      # the port records a one-element vector where R records a scalar
            if ov isa AbstractDict                     # polygon summary
                v = fl(pv)
                length(v) == ov["n"] || return false
                all(kb(a, z) for (a, z) in zip(v[1:5], fl(ov["head"]))) || return false
                all(kb(a, z) for (a, z) in zip(v[end-4:end], fl(ov["tail"]))) || return false
                # the sum of 40000 values: the relative bound of the sweep applies to the sum itself
                kb(sum(v), Float64(ov["sum"])) || return false
            elseif ov isa AbstractString
                (pv isa AbstractString ? strip(pv) == strip(ov) : false) || return false
            elseif ov isa Number || ov isa AbstractVector
                a = fl(pv); z = fl(ov)
                length(a) == length(z) && all(kb(x, y) for (x, y) in zip(a, z)) || return false
            end
        end
    end
    return true
end
@testset "L4: addpoly_rma for rma.glmm and rma.mv" begin
    for (cs, o) in zip(O["cases"], O["out"])
        kw = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in cs["kw"])
        r = MP.Recorder(); MP.forest_trace(uD; rec=r, ylim=[-3, 16]); n0 = length(r.calls)
        res = quiet(() -> MP.addpoly(FITS[cs["fit"]]; rec=r, kw...))
        calls = r.calls[n0+1:end]
        ok = compare(calls, o["trace"])
        cs["id"] in BROKEN ? (@test_broken ok) : (@testset "$(cs["id"])" begin @test ok end)
    end
end
