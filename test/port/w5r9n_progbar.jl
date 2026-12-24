# SPDX-License-Identifier: GPL-2.0-only
# W5 round 9 night, package 8: R's progbar / parallel / ncpus / cl arguments of cumul, leave1out, rstudent, rstandard (rma.mv),
# dfbetas and cooks_distance (src/port/influence.jl: _chk_par_dots, _chk_par_mv). Every expected number and message is R metafor
# 5.3-4 output (R 4.6.0) of 6 December 2026. The leave-one-out models are fitted one after another whatever the arguments, so a
# result must be the one of the default call. Lane: planning/w5/jl-progbar.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/w5r9n_progbar.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

quiet(f) = with_logger(f, NullLogger())
emsg(f) = try quiet(f); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
sameA(got, want) = length(got) == length(want) && all(abs(g - w) <= 1e-12 + 1e-10 * abs(w) for (g, w) in zip(got, want))
fld(r, nm) = r isa AbstractDict ? r[nm] : (hasfield(typeof(r), :d) ? getfield(r, :d)[nm] : getproperty(r, Symbol(replace(nm, "." => "_"))))

const yi = [0.2, -0.1, 0.5, 0.0, 0.3, -0.2, 0.7, 0.1]; const vi = [0.05, 0.02, 0.07, 0.01, 0.03, 0.04, 0.08, 0.02]
const D = Dict{Symbol,Any}(:yi => yi, :vi => vi, :g => [1, 1, 2, 2, 3, 3, 4, 4])
const tab = (; ai=[4, 6, 3, 62, 33, 180, 8, 505], bi=[119, 300, 228, 13536, 5036, 1361, 2537, 87886],
             ci=[11, 29, 11, 248, 47, 372, 10, 499], di=[128, 274, 209, 12619, 5761, 1079, 619, 87892])
const u = MP.rma_uni(yi, vi; method="DL"); const mh = MP.rma_mh(; tab...); const pe = MP.rma_peto(; tab...)
const mv = quiet(() -> MP.rma_mv(yi, vi; random="~ 1 | g", data=D, sigma2=0.02))

@testset "w5r9n progbar / parallel arguments" begin
    @testset "numbers equal R" begin
        @test sameA(fld(MP.cumul(u; progbar=false), "estimate"), [0.19999999999999998, 2.6830389761774617e-17, 0.14590264661038158,
            0.063337920927585681, 0.11180180019614243, 0.070106371743643994, 0.13677646218041181, 0.12225211005056046])
        @test sameA(fld(MP.leave1out(u; progbar=false), "estimate"), [0.11887402433770247, 0.16574234019596912, 0.087524543714089492,
            0.16139099892429429, 0.096401474568177228, 0.15988090238255975, 0.069152973429653139, 0.13677646218041181])
        @test sameA(fld(MP.rstudent(u; progbar=false), "z"), [0.26922013102587716, -1.1134935029768196, 1.3175726588827339,
            -0.66190181104483192, 0.79631028062546338, -1.3410265786252389, 2.0362824639158847, -0.14054799031742729])
        @test sameA(fld(MP.rstudent(mv; progbar=false, parallel="no", ncpus=1, cl=nothing), "z"), [0.4608419629872334, -1.0306119109582421,
            1.3753575679340426, -0.70905285581677691, 1.0608078965581511, -1.2343747473867512, 1.9519449147798782, -0.043383631872587966])
        @test sameA(MP.cooks_distance(mv; progbar=false, parallel="snow", ncpus=1), [0.026968290665426924, 0.22812294909301994,
            0.036287038958303729, 0.38521672114192845, 0.22894236725162478, 0.17461010246579564, 0.100533067792498, 0.067929070103990158])
        @test sameA(fld(MP.dfbetas(mv; progbar=false, parallel="no"), "intrcpt"), [0.16422025047303673, -0.47762218237119169,
            0.19049157188259991, -0.62065829660283145, 0.47847922342733412, -0.4178637367202323, 0.31706949994046729, -0.26063205885690682])
    end
    @testset "same as the default call" begin
        for (f, x, nm) in ((MP.cumul, u, "estimate"), (MP.cumul, mh, "estimate"), (MP.cumul, pe, "ci.lb"), (MP.leave1out, u, "Q"),
                           (MP.leave1out, mh, "estimate"), (MP.leave1out, pe, "se"), (MP.rstudent, u, "resid"), (MP.rstudent, mh, "z"),
                           (MP.rstudent, pe, "z"), (MP.dfbetas, u, "intrcpt"), (MP.influence, u, "is.infl"))
            # R gives no warning for progbar = FALSE
            @test_logs min_level=Logging.Warn (@test isequal(fld(f(x; progbar=false), nm), fld(f(x), nm)))
        end
        @test isequal(MP.cooks_distance(u; progbar=false), MP.cooks_distance(u))
        for kw in ((; progbar=false), (; parallel="no", ncpus=1, cl=nothing), (; progbar=false, parallel="multicore", ncpus=2), (; parallel="snow", ncpus=4))
            @test isequal(fld(MP.rstudent(mv; kw...), "z"), fld(MP.rstudent(mv), "z"))
            @test isequal(fld(MP.rstandard(mv; kw...), "z"), fld(MP.rstandard(mv), "z"))
            @test isequal(fld(MP.dfbetas(mv; kw...), "intrcpt"), fld(MP.dfbetas(mv), "intrcpt"))
            @test isequal(MP.cooks_distance(mv; kw...), MP.cooks_distance(mv))
        end
        @test isequal(fld(MP.leave1out(mh; cluster=D[:g], progbar=false), "estimate"), fld(MP.leave1out(mh; cluster=D[:g]), "estimate"))
    end
    @testset "rma.mv argument checks as in R" begin
        for f in (MP.rstudent, MP.cooks_distance, MP.dfbetas)
            @test emsg(() -> f(mv; parallel="foo")) == "'arg' should be one of “no”, “snow”, “multicore”"
            @test emsg(() -> f(mv; parallel="multicore", ncpus=0)) == "Argument 'ncpus' must be >= 1."
            @test emsg(() -> f(mv; parallel=["no", "snow"])) == "'arg' must be of length 1"
            @test emsg(() -> f(mv; parallel="snow", ncpus=0)) == "no error"     # R: "snow" with fewer than 2 processes is "no"
            @test emsg(() -> f(mv; parallel="no", ncpus=0)) == "no error"
            @test emsg(() -> f(mv; cl=3)) == "no error"                          # R: a 'cl' that is not a SOCKcluster is not used
        end
        @test emsg(() -> MP.rstudent(mv; parallel="multi", ncpus=0)) == "Argument 'ncpus' must be >= 1."   # partial matching of match.arg()
        @test emsg(() -> MP.rstandard(mv; progbar=false, parallel="foo")) == "no error"                    # R: rstandard.rma.mv ignores '...'
    end
    @testset "parallel / ncpus / cl on rma.uni, rma.mh, rma.peto: R's warning" begin
        @test_logs (:warn, "Extra argument ('parallel') disregarded.") MP.cumul(u; parallel="no")
        @test_logs (:warn, "Extra arguments ('parallel', 'ncpus') disregarded.") MP.leave1out(u; parallel="no", ncpus=1)
        @test_logs (:warn, "Extra argument ('parallel') disregarded.") MP.rstudent(u; parallel="no")
        @test_logs (:warn, "Extra argument ('ncpus') disregarded.") MP.cooks_distance(u; ncpus=2)
        @test_logs (:warn, "Extra argument ('cl') disregarded.") MP.dfbetas(u; cl=nothing)
        @test_logs (:warn, "Extra argument ('parallel') disregarded.") MP.rstudent(mh; parallel="no")
        @test_logs (:warn, "Extra argument ('cl') disregarded.") MP.cumul(mh; cl=nothing)
        @test_logs (:warn, "Extra argument ('parallel') disregarded.") MP.leave1out(pe; parallel="no")
    end
end
