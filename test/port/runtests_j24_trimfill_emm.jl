# SPDX-License-Identifier: GPL-2.0-only
# J7 (TrimfillRma representation) and J11 (emmprep_args needs a model formula), against real R (metafor 5.3-4, R 4.6.0).
# Expected values below were read from R: trimfill(rma(yi, vi, method = "DL", ni = <total sample sizes>)) on the BCG data
# (dat.bcg, measure RR), slab.null / slab / b / ni / digits / add / to / drop00, and emmprep() of a fit with `mods` as a matrix.
# Run: julia --project=. test/port/runtests_j24_trimfill_emm.jl   (from the Julia worktree root)
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

ai = [4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27]; bi = [119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886]
ci = [11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29]; di = [128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825]
yi = log.((ai ./ (ai .+ bi)) ./ (ci ./ (ci .+ di)))
vi = 1 ./ ai .- 1 ./ (ai .+ bi) .+ 1 ./ ci .- 1 ./ (ci .+ di)
ni = ai .+ bi .+ ci .+ di
quiet(f) = with_logger(f, NullLogger())

# R elements of rma.uni.trimfill that the port now carries (R-internal ones are not: chksumyi, chksumvi, chksumX, outdat.f,
# data, version, call, time)
const CARRIED = ["b", "ni", "ni.f", "subset", "digits", "verbose", "add", "to", "drop00", "formula.yi", "formula.mods", "slab.null"]

@testset "J7 trimfill representation" begin
    r = quiet(() -> MP.rma_uni(yi, vi; method="DL", ni=ni))
    t = quiet(() -> MP.trimfill(r))
    @test t["k0"] == 1
    for k in CARRIED
        @test haskey(t, k)
    end
    @test t["slab.null"] === false                       # R: FALSE once k0 > 0 (slab becomes "Study i" / "Filled j")
    @test t.slab_null === false
    @test t["b"] isa AbstractMatrix && size(t["b"]) == (1, 1)
    @test t["b"][1, 1] ≈ -0.65607321298860188 rtol = 1e-10
    @test t["ni"] == [262, 609, 451, 26465, 10877, 2992, 3174, 176782, 14776, 3381, 77972, 4839, 34767, 3174]
    @test t["ni.f"] == t["ni"]
    @test t["subset"] === nothing && t["formula.yi"] === nothing && t["formula.mods"] === nothing
    @test t["verbose"] === false && t["add"] == 0.5 && t["to"] == "only0" && t["drop00"] === false
    @test all(==(4), values(t["digits"]))

    # k0 = 0: R keeps x$slab (whole numbers 1:k when no labels were given) and slab.null = TRUE
    r3 = quiet(() -> MP.rma_uni(yi, vi; method="DL", ni=ni, digits=3))
    t0 = quiet(() -> MP.trimfill(r3; side="left"))
    @test t0["k0"] == 0
    @test t0["slab.null"] === true
    @test t0["slab"] == collect(1:13) && eltype(t0["slab"]) <: Integer
    @test t0["b"][1, 1] ≈ -0.71411722207322725 rtol = 1e-10
    @test all(==(3), values(t0["digits"]))
    @test t0["ni"] == ni

    # labels given: kept, with the filled study appended
    r1 = quiet(() -> MP.rma_uni(yi[1:5], vi[1:5]; method="DL", slab=["a", "b", "c", "d", "e"]))
    t1 = quiet(() -> MP.trimfill(r1))
    @test t1["k0"] == 1 && t1["slab.null"] === false
    @test t1["slab"] == ["a", "b", "c", "d", "e", "Filled 1"]
end

@testset "J11 emmprep_args: no model formula" begin
    # R: emmprep(rma(yi, vi, mods = cbind(ablat))) stops with this message; emmprep_args() shares the check
    ablat = [44.0, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33]
    rm = quiet(() -> MP.rma_uni(yi, vi; mods=reshape(ablat, :, 1), method="REML"))
    msg = "Cannot use function when model was fitted without a formula specification."
    e1 = try; MP.emmprep(rm); nothing; catch e; e; end
    e2 = try; MP.emmprep_args(rm); nothing; catch e; e; end
    @test e1 isa ErrorException && e1.msg == msg
    @test e2 isa ErrorException && e2.msg == msg
    # an intercept-only fit and a formula fit still work
    ri = quiet(() -> MP.rma_uni(yi, vi; method="DL"))
    @test MP.emmprep_args(ri).names == ["(Intercept)"]
    rf = quiet(() -> MP.rma_uni(yi, vi; mods="~ ablat", data=(ablat=ablat,), method="REML"))
    @test MP.emmprep_args(rf).names == ["(Intercept)", "ablat"]
end

# ------------------------------------------------------------------------------------------------------------------
# Adversarial-check follow-up (F1 to F5): NA in yi, subset, add/to/drop00, verbose and digits, with k0 = 0 and k0 > 0.
# Expected values are R 5.3-4 output (same inputs).
yA = [0.1, 0.15, 0.3, 0.4, 0.45, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.3]; vA = [0.01, 0.012, 0.02, 0.03, 0.035, 0.05, 0.06, 0.07, 0.09, 0.1, 0.12, 0.15]
nA = [200, 180, 150, 120, 110, 90, 80, 70, 60, 50, 45, 40.0]
fl(v) = Union{Missing,Float64}[v...]
rmaq(a...; kw...) = quiet(() -> MP.rma_uni(a...; kw...))
tfq(r; kw...) = quiet(() -> MP.trimfill(r; kw...))
shown(t) = sprint(show, MIME("text/plain"), t)

@testset "F1 ni / ni.f with NA in yi, subset" begin
    y2 = fl(yA); y2[[1, 12]] .= missing
    t = tfq(rmaq(y2, vA; slab=string.('a':'l'), ni=nA, method="DL"))
    @test t["k0"] == 5
    @test t["ni"] == [180, 150, 120, 110, 90, 80, 70, 60, 50, 45, 80, 70, 60, 50, 45]
    @test t["ni.f"] == [200, 180, 150, 120, 110, 90, 80, 70, 60, 50, 45, 40, 80, 70, 60, 50, 45]
    yb = fl(yi); yb[4] = missing; nb = fl(ni); nb[2] = missing
    t = tfq(rmaq(yb, vi; ni=nb, method="DL"); side="left")
    @test t["k0"] == 0
    nbe = [262, NaN, 451, 10877, 2992, 3174, 176782, 14776, 3381, 77972, 4839, 34767]
    @test isequal(t["ni"], nbe)       # the port stores a missing size as NaN
    @test isequal(t["ni.f"], [262, NaN, 451, 26465, 10877, 2992, 3174, 176782, 14776, 3381, 77972, 4839, 34767])
    t = tfq(rmaq(yb, vi; ni=ni, subset=2:13, method="DL"); side="left")
    @test t["ni"] == [609, 451, 10877, 2992, 3174, 176782, 14776, 3381, 77972, 4839, 34767]
    @test t["ni.f"] == [609, 451, 26465, 10877, 2992, 3174, 176782, 14776, 3381, 77972, 4839, 34767]
end

@testset "F2 subset" begin
    t = tfq(rmaq(yA, vA; ni=nA, subset=1:10, method="REML"))                 # k0 = 5: the refit has no subset
    @test t["k0"] == 5 && t["subset"] === nothing
    @test t["ni"] == [200, 180, 150, 120, 110, 90, 80, 70, 60, 50, 90, 80, 70, 60, 50]
    t = tfq(rmaq(yi, vi; ni=ni, subset=1:12, method="DL"); side="left")      # k0 = 0: x's evaluated logical vector
    @test t["k0"] == 0 && t["subset"] == [trues(12); false]
    yb = fl(yi); yb[4] = missing
    t = tfq(rmaq(yb, vi; ni=ni, subset=2:13, method="DL"); side="left")
    @test t["subset"] == [false; trues(12)]
    t = tfq(rmaq(yi, vi; ni=ni, slab=string.('a':'m'), subset=2:13, method="DL"); side="left")
    @test t["subset"] == [false; trues(12)]
end

@testset "F3 add / to / drop00" begin
    t = tfq(rmaq(yi, vi; add=0.3, to="all", drop00=true, method="DL"))               # k0 = 1: the refit has the defaults
    @test t["k0"] == 1 && t["add"] == 0.5 && t["to"] == "only0" && t["drop00"] === false
    t = tfq(rmaq(yi, vi; add=0.3, to="all", drop00=true, method="DL"); side="left")  # k0 = 0: x itself
    @test t["k0"] == 0 && t["add"] == 0.3 && t["to"] == "all" && t["drop00"] === true
end

@testset "F4 verbose" begin
    t = tfq(rmaq(yi, vi; verbose=true, method="DL"); side="left")
    @test t["k0"] == 0 && t["verbose"] === true
    t = tfq(rmaq(yi, vi; verbose=true, method="DL"))
    @test t["k0"] == 1 && t["verbose"] === false
end

@testset "F5 digits reach the refit" begin
    t = tfq(rmaq(yi, vi; digits=2, method="DL"))                                      # k0 = 1
    s = shown(t)
    @test occursin("on the right side: 1 (SE = 2.45)", s)
    @test occursin("tau^2 (estimated amount of total heterogeneity): 0.31 (SE = 0.23)", s)
    t = tfq(rmaq(yi, vi; digits=2, method="DL"); side="left")                        # k0 = 0
    @test occursin("on the left side: 0 (SE = 2.17)", shown(t))
    t = tfq(rmaq(yA, vA; digits=(est=2, se=3), method="REML"))                       # k0 = 5, digits = c(est=2, se=3)
    @test occursin("on the left side: 5 (SE = 2.168)", shown(t))
    @test t["digits"].est == 2 && t["digits"].se == 3 && t["digits"].test == 4
end
