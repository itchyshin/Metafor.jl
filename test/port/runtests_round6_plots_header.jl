# SPDX-License-Identifier: GPL-2.0-only
# forest(), forest_default() and forest_cumul() with header = FALSE or annotate = FALSE: R passes NULL as the labels of the
# header text() calls (nothing is drawn); the recorded call had the label NA. Checked against R 4.6.0 with metafor 5.3-4
# (the graphics calls of forest.rma(), forest.default() and forest.cumul.rma() recorded with the tracing harness: the last
# two text() calls have labels NULL for header = FALSE, and the right one for annotate = FALSE).
using Test
using Metafor
const MP = Metafor

bcg = load_dataset("dat.bcg")
dat = escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg)
f = rma_uni(dat.yi, dat.vi; method="DL", measure="RR")
header_texts(calls) = [c for c in calls if c.fn == "text" && get(c.args, "font", nothing) == 2.0]
labs(calls) = [get(c.args, "labels", :none) for c in header_texts(calls)]

@testset "header / annotate = FALSE: NULL labels" begin
    @test labs(MP.forest_trace(f; header=false).trace) == [nothing, nothing]
    @test labs(MP.forest_trace(f; annotate=false).trace)[2] === nothing
    @test labs(MP.forest_trace(f; annotate=false).trace)[1] == "Study"
    @test labs(MP.forest_trace(f; header=["A", "B"], annotate=false).trace) == ["A", nothing]
    @test labs(MP.forest_default_trace(dat.yi; vi=dat.vi, annotate=false).trace)[2] === nothing
    @test labs(MP.forest_default_trace(dat.yi; vi=dat.vi, header=false).trace) == [nothing, nothing]
    cu = MP.cumul_plot_data(f)
    @test labs(MP.forest_cumul_trace(cu; header=false).trace) == [nothing, nothing]
    @test labs(MP.forest_cumul_trace(cu; annotate=false).trace)[2] === nothing
    @test labs(MP.forest_trace(f).trace)[2] isa String      # default header unchanged
end
