# SPDX-License-Identifier: GPL-2.0-only
# L4 fault 4 (16 Dec 2026): predict() of an rma.mv fit with struct "UN" (the tau2.level element) against live R 5.3-4
# (oracle_l4/make_predict_mv_un.R). Compared: the element names, tau2.level, pred / se / ci / pi (kind B: |port - R| <= 1e-8 + 1e-6 |R|,
# the tolerance of the argument sweep and of runtests_j26_predict_un_matrix.jl), vcov and X, the printed text (numbers as
# runtests_rmalist_show.jl: layout exact, numbers rtol 1e-6) and the columns of as_data_frame().
# Run: OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_l4_predict_mv_un.jl   (JSON from another environment on JULIA_LOAD_PATH)
using Test, Logging, JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_l4", "predict_mv_un.json"))
L(v) = v isa AbstractVector ? v : [v]
fl(v) = Float64[(x === nothing || x == "NA") ? NaN : Float64(x) for x in L(v)]
kb(a, b) = all((isnan(x) && isnan(y)) || abs(x - y) <= 1e-8 + 1e-6 * abs(y) for (x, y) in zip(Float64.(vec(a)), fl(b))) && length(vec(a)) == length(L(b))
shown(x) = rstrip(sprint(show, MIME"text/plain"(), x), '\n')
const NUMRE = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
function same_text(a, b; rtol=1e-6)
    la, lb = split(a, '\n'), split(b, '\n')
    length(la) == length(lb) || return false
    for (x, y) in zip(la, lb)
        replace(x, NUMRE => "#") == replace(y, NUMRE => "#") || return false
        nx = [parse(Float64, m.match) for m in eachmatch(NUMRE, x)]; ny = [parse(Float64, m.match) for m in eachmatch(NUMRE, y)]
        all(isapprox.(nx, ny; rtol=rtol, atol=1e-12)) || return false
    end
    return true
end
V = quiet(() -> MP.vcalc(fl(O["v1i"]); cluster=String.(O["author"]), type=String.(O["outcome"]), rho=0.5))
x = quiet(() -> MP.rma_mv(fl(O["yi"]), V; mods="~0+outcome", random="~ outcome | trial", struct_="UN",
                          data=(outcome=String.(O["outcome"]), trial=fl(O["trial"]))))
const CALLS = Dict(
    "default" => () -> MP.predict(x), "newmods" => () -> MP.predict(x; newmods=[1.0 0; 0 1]),
    "newmods_lev" => () -> MP.predict(x; newmods=[1.0 0; 0 1], tau2_levels=["PD", "AL"]),
    "newmods_one" => () -> MP.predict(x; newmods=[0.0, 1.0], tau2_levels="AL"),
    "addx" => () -> MP.predict(x; newmods=[1.0 0; 0 1], tau2_levels=["PD", "AL"], addx=true),
    "level90" => () -> MP.predict(x; newmods=[1.0 0; 0 1], tau2_levels=["PD", "AL"], level=90),
    "vcov" => () -> MP.predict(x; newmods=[1.0 0; 0 1], tau2_levels=["PD", "AL"], vcov=true))
@testset "L4: predict(rma.mv, struct UN)" begin
    for nm in ("default", "newmods", "newmods_lev", "newmods_one", "addx", "level90", "vcov")
        @testset "$nm" begin
            o = O["out"][nm]
            p = quiet(CALLS[nm])
            q = nm == "vcov" ? p.pred : p
            @test :tau2_level in propertynames(q)
            if :tau2_level in propertynames(q)
                @test [ismissing(v) ? "NA" : String(v) for v in q.tau2_level] == String.(L(o["tau2_level"]))
            end
            @test kb(q.pred, o["pred"]) && kb(q.se, o["se"]) && kb(q.ci_lb, o["ci_lb"]) && kb(q.ci_ub, o["ci_ub"])
            @test kb(q.pi_lb, o["pi_lb"]) && kb(q.pi_ub, o["pi_ub"])
            nm == "vcov" && @test isapprox(Matrix(p.vcov), Matrix(reduce(hcat, [fl(r) for r in L(o["vcov"])])'); rtol=1e-6, atol=1e-8)
            @test same_text(shown(nm == "vcov" ? q : p), rstrip(o["print"], '\n'))
            nm == "vcov" || @test String.(MP.as_data_frame(p).names) == String.(L(o["df_names"]))
        end
    end
end
