# SPDX-License-Identifier: GPL-2.0-only
# NEW COPY of runtests_j31_updfam.jl (lane JF, 17 December 2026; the original is untouched and still pins the old message).
# Only change: update(<rma.glmm fit without mods>, ~ ablat) now stops with R's own message "formula expected" (the lane update_allclasses_fresh
# compares error text; case update/G_bcg_UMFS-formula_ablat failed on the port's own message).
# J31 updfam (lane jl-update-family-13dec, 13 December 2026), against live R 4.6.0 / metafor 5.3-4.
# print(anova(x, btt = list(...)), digits = 2) (print.list.anova.rma): the port's form of print(x, digits=) is
#   show(IOContext(io, :digits => 2), MIME"text/plain"(), x); it must give R's text (it ignored the digits before).
# (The oracle also holds the function name of a selection model's call, selmodel.rma.uni; the port keeps the name
#  `selmodel` because two frozen comparisons disagree on the Julia spelling; see the lane REPORT.md. Not tested here.)
# Oracle: oracle_j31_updfam/oracle-j31-updfam.json (make_j31_updfam.R).
# Second part (oracle_j31_updfam/oracle-j31-updfam-mhx.json, make_j31_updfam_mhx.R): two R faults the port does not copy, pinned:
#   rma.mh / rma.peto have no X element; R's `res\$X` partially matches X.f (k.f rows, studies with missing values
#   included), and model.matrix() with na.action "na.omit" returns object\$X, i.e. X.f too; the port keeps the k fitted rows.
#   update(<rma.glmm fit without mods>, ~ ablat): R's update.formula(NULL, f) stops with "formula expected" (metafor handles a
#   missing mods formula for rma.uni / rma.mv but not for rma.glmm); the port stopped with its own message (JF: now R's message).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j31_updfam_jf16.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_updfam", "oracle-j31-updfam.json"))
yi = Float64.(O["yi"]); vi = Float64.(O["vi"])
dat = (yi=yi, vi=vi, ablat=Float64.(O["ablat"]), yrc=Float64.(O["yrc"]))
# text equal after trailing blanks of each line and surrounding empty lines are removed (kind S of the lanes)
function strip_trailing(v)
    l = [rstrip(String(s)) for s in v]
    while !isempty(l) && isempty(l[1]); popfirst!(l); end
    while !isempty(l) && isempty(l[end]); pop!(l); end
    l
end

@testset "j31 updfam" begin
    @testset "print.list.anova.rma digits" begin
        uM = quiet(() -> MP.rma_uni(:yi, :vi; mods="~ ablat + yrc", method="DL", data=dat))
        a = MP.anova(uM; btt=Any[[2], [3]])
        @test strip_trailing(split(sprint(show, MIME("text/plain"), a; context=:digits => 2), '\n')) == strip_trailing(O["lanova_d2"])
        @test strip_trailing(split(sprint(show, MIME("text/plain"), a), '\n')) == strip_trailing(O["lanova_d0"])
    end
end

const O2 = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_updfam", "oracle-j31-updfam-mhx.json"))
errmsg(f) = try f(); nothing catch e; e isa ArgumentError ? e.msg : e isa ErrorException ? e.msg : sprint(showerror, e) end
# dat.bcg (metadat); ai[2] missing for the rma.mh / rma.peto fits
const TPOS = [4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27]
const TNEG = [119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886]
const CPOS = [11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29]
const CNEG = [128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825]
const AINA = Union{Missing,Int}[i == 2 ? missing : TPOS[i] for i in 1:13]

# Both behaviours are R faults that the port does NOT copy (owner rule; classification of lane jl-update-simulate-allclasses,
# causes R1 and R4): these tests pin the port's documented deviation and read R's values from the oracle to show the difference.
@testset "j31 updfam: rma.mh / rma.peto X keeps the k fitted rows (R fault x\$X = X.f not copied)" begin
    mh = quiet(() -> MP.fit_call(MP.rma_mh; ai=AINA, bi=TNEG, ci=CPOS, di=CNEG, measure="OR"))
    pe = quiet(() -> MP.fit_call(MP.rma_peto; ai=AINA, bi=TNEG, ci=CPOS, di=CNEG))
    @test mh.k == O2["mh_k"] && mh.k_f == O2["mh_kf"]
    @test pe.k == O2["pe_k"] && pe.k_f == O2["pe_kf"]
    @test O2["mh_X_dim"] == [O2["mh_kf"], 1] && O2["mh_mm_dim"] == [O2["mh_kf"], 1]       # R: k.f rows (partial match of X.f)
    @test collect(size(mh.X)) == [mh.k, 1] && collect(size(pe.X)) == [pe.k, 1]            # port: the k fitted rows
    @test collect(size(MP.model_matrix_rma(mh))) == [mh.k, 1]
    @test collect(size(MP.model_matrix_rma(pe))) == [pe.k, 1]
    @test collect(size(MP.model_matrix_rma(mh; na_action="na.exclude"))) == O2["mh_mm_exclude_dim"]  # na.exclude: X.f on both sides
end

@testset "j31 updfam: update(rma.glmm fit without mods, formula) stops (R's message is an R fault, not copied)" begin
    gl = quiet(() -> MP.fit_call(MP.rma_glmm; ai=TPOS, bi=TNEG, ci=CPOS, di=CNEG, measure="OR", model="UM.FS", method="ML"))
    @test O2["glmm_update_formula_error"] == "formula expected"
    @test errmsg(() -> MP.update_rma(gl, "~ ablat")) == O2["glmm_update_formula_error"]
end
