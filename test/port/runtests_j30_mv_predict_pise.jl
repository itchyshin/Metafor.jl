# SPDX-License-Identifier: GPL-2.0-only
# J30 (13 December 2026): predict() of an rma.mv fit with rows left out for a missing moderator. R's predict.rma() subsets pred, se, ci.lb, ci.ub, pi.lb, pi.ub,
# cr.lb, cr.ub and slab to the fitted rows, but stores pi.se, ddf and pi.ddf at full length (`out$pi.se <- pi.se`): length 13 here, NA where a moderator is
# missing. The port subset pi.se to 11 (record rma_mv_fits_fresh, case V_na/predict: "pi.se: length 11 vs R 13").
# Oracle: oracle_j30/oracle-j30-pise.json (make_j30_mv_pise.R, live R 4.6 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j30_mv_predict_pise.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j30", "oracle-j30-pise.json"))
dec(x) = x === nothing || x == "NA" ? missing : Float64(x)
D = O["data"]
d = (trial = Float64.(D["trial"]), yi = Union{Missing,Float64}[dec(x) for x in D["yi"]], vi = Union{Missing,Float64}[dec(x) for x in D["vi"]],
     ablat = Union{Missing,Float64}[dec(x) for x in D["ablat"]])
fitz = quiet(() -> MP.rma_mv(d.yi, d.vi; data=d, random=["~ 1 | trial"], mods="~ ablat", method="REML"))
fitt = quiet(() -> MP.rma_mv(d.yi, d.vi; data=d, random=["~ 1 | trial"], mods="~ ablat", method="REML", test="t"))
fite = quiet(() -> MP.rma_mv(d.yi, d.vi; data=d, mods="~ ablat", method="FE"))
asnum(v) = Float64[x === nothing || x == "NA" ? NaN : Float64(x) for x in v]
same(a, b) = length(a) == length(b) && all((isnan(x) && isnan(y)) || isapprox(x, y; rtol=1e-6, atol=1e-8) for (x, y) in zip(a, b))
const KEYS = (("pred", :pred), ("se", :se), ("ci.lb", :ci_lb), ("ci.ub", :ci_ub), ("pi.lb", :pi_lb), ("pi.ub", :pi_ub), ("cr.lb", :cr_lb), ("cr.ub", :cr_ub),
              ("pi.se", :pi_se), ("ddf", :ddf), ("pi.ddf", :pi_ddf))
function chk(name, p)
    o = O["cases"][name]
    for (rk, jk) in KEYS
        if haskey(o, rk)
            @test hasproperty(p, jk)
            hasproperty(p, jk) && @test same(collect(Float64, getproperty(p, jk)), asnum(o[rk]))      # same length as R, same values (NA at the same places)
        else
            # R holds no such element (z tests have no ddf)
            jk in (:pi_lb, :pi_ub, :cr_lb, :cr_ub) || @test !hasproperty(p, jk) || getproperty(p, jk) === nothing
        end
    end
end
@testset "predict(rma.mv) with NA rows: pi.se, ddf, pi.ddf keep full length (R)" begin
    quiet() do
        chk("z_default", MP.predict(fitz))
        chk("z_level90", MP.predict(fitz; level=90))
        chk("t_default", MP.predict(fitt))
        chk("fe_default", MP.predict(fite))
        chk("z_exclude", MP.predict(fitz; na_action="na.exclude"))
        chk("z_newmods_na", MP.predict(fitz; newmods=[NaN, 10.0, 30.0]))
        chk("t_newmods_na", MP.predict(fitt; newmods=[NaN, 10.0, 30.0]))
    end
    p = quiet(() -> MP.predict(fitz))
    @test length(p.pred) == 11 && length(p.pi_se) == 13 && count(isnan, p.pi_se) == 2
    # the printed table and the data-frame coercion are unchanged (11 rows)
    @test size(MP.as_data_frame(p))[1] == O["df_z_default_rows"]
    @test collect(size(parent(MP.as_matrix(p)))) == Int.(O["mat_dim"])
    # head() and `[` keep the fitted-row labels of R (printing of these two objects is not compared: the port shows cr.lb / cr.ub columns that R hides)
    @test MP.as_data_frame(MP.head_list_rma(p, 3)).names == MP.as_data_frame(p).names && size(MP.as_data_frame(MP.head_list_rma(p, 3)))[1] == 3
    @test string.(MP.subset_list_rma(p, [2, 5]).slab) == ["3", "7"]
    txt = sprint(show, MIME("text/plain"), p)
    @test [rstrip(l) for l in split(txt, '\n') if !isempty(strip(l))] == [rstrip(l) for l in O["print_z_default"] if !isempty(strip(l))]
end
