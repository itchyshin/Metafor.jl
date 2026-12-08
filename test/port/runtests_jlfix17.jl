# SPDX-License-Identifier: GPL-2.0-only
# JLFIX17, expected values from R 5.3-4 (emmeans 2.0.3 for the reference grid):
#   1. escalc columns can be resized (DataFrame filter!, dropmissing!, push!) without changing the source object
#   2. x.yi[i] = v is seen by rma() and by printing
#   3. rma(x.yi, x.vi) takes the measure of the column
#   4. factor moderators keep their declared level order; ordered factors get polynomial contrasts
#   5. named digits given with strings or pairs
#   6. default study labels of rstandard()/rstudent() are numbers; the stored call has no default method;
#      an ambiguous abbreviation of an emmeans() argument stops
#   7-11. copies on DataFrame assignment, slab/ni of changed columns, regtest "ni", factors in conv_*, CategoricalArray
# The CategoricalArrays checks need that package in the load path (it is not a dependency of this project).
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix17.jl

using Test, Logging, DataFrames
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const HASCAT = Base.find_package("CategoricalArrays") !== nothing
HASCAT && @eval using CategoricalArrays

quiet(f) = with_logger(f, NullLogger())
bcg() = DataFrame(load_dataset("dat.bcg"))
esc() = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcg())

@testset "jlfix17" begin

@testset "1. resizing escalc columns" begin
    d = esc()
    y0 = collect(d.yi); v0 = collect(d.vi)
    df = bcg(); df.yi = d.yi; df.vi = d.vi; df.trial2 = d.trial
    filter!(:year => >(1960), df)
    @test DataFrames.nrow(df) == 9 && all(c -> length(c) == 9, eachcol(df))
    @test collect(d.yi) == y0 && collect(d.vi) == v0 && length(d.trial) == 13
    df = bcg(); df.yi = d.yi; df.vi = d.vi
    df.flag = [i == 1 ? missing : i for i in 1:13]
    dropmissing!(df)
    @test DataFrames.nrow(df) == 12 && length(df.yi) == 12 && collect(d.yi) == y0
    df = bcg(); df.yi = d.yi
    push!(df, df[1, :])
    @test DataFrames.nrow(df) == 14 && length(df.yi) == 14 && collect(d.yi) == y0
    y = d.yi; push!(y, 1.0); @test length(y) == 14 && length(d.yi) == 13
    y = d.yi; filter!(<(0), y); @test all(<(0), y) && collect(d.yi) == y0
    y = d.vi; append!(y, [1.0, 2.0]); deleteat!(y, 1); @test length(y) == 14 && collect(d.vi) == v0
    y = d["yi"]; pop!(y); @test length(d.yi) == 13
    s = summary(d); y = s.yi; push!(y, 1.0); @test length(s.yi) == 13
end

@testset "2. element assignment reaches the fit and the printout" begin
    d = esc()
    d.yi[1] = 5.0
    @test d.yi[1] == 5.0
    @test coef(rma(:yi, :vi; data=d))[1] ≈ -0.315405746335 rtol = 1e-9
    @test coef(rma(d))[1] ≈ -0.315405746335 rtol = 1e-9
    @test occursin("5.0000", sprint(show, MIME"text/plain"(), d))
    c = copy(d); c.yi[1] = 7.0
    @test d.yi[1] == 5.0
end

@testset "3. measure of an escalc column" begin
    d = esc()
    r = rma(d.yi, d.vi)
    @test r.measure == "RR"
    @test coef(r)[1] ≈ -0.714532348365 rtol = 1e-9
    @test rma(d.yi, d.vi; measure="OR").measure == "OR"
    df = bcg(); df.yi = d.yi; df.vi = d.vi
    @test rma(:yi, :vi; data=df).measure == "RR"
    @test rma(d.yi[1:13], d.vi).measure == "GEN"            # R: `[` drops the attributes
end

@testset "4. R factor columns in escalc data keep their level order" begin
    g = MP.EscalcMethods.EFactor(["b", "a", "b", "a"]; levels=["b", "a"])
    t = (yi=[.1, .5, .2, .9], vi=fill(.1, 4), g=g)
    r = rma(:yi, :vi; mods="~ g", data=t)
    @test r.coefnames == ["intrcpt", "ga"] && coef(r) ≈ [0.15, 0.55]
end

if HASCAT
@testset "4. CategoricalArrays moderators" begin
    t = (yi=[.1, .5, .2, .9], vi=fill(.1, 4), g=categorical(["b", "a", "b", "a"]; levels=["b", "a"]))
    for data in (t, DataFrame(t))
        r = rma(:yi, :vi; mods="~ g", data=data)
        @test r.coefnames == ["intrcpt", "ga"] && coef(r) ≈ [0.15, 0.55]
        m = rma_mv(:yi, :vi; mods="~ g", data=data)
        @test m.coefnames == ["intrcpt", "ga"] && coef(m) ≈ [0.15, 0.55]
    end
    o = categorical(["lo", "hi", "mid", "lo", "hi", "mid", "lo"]; levels=["lo", "mid", "hi"], ordered=true)
    t = (yi=[.1, .5, .2, .9, .3, .4, .8], vi=[.1, .2, .1, .3, .1, .2, .1], g=o, x=[1.0, 3, 2, 5, 4, 7, 6], s=1:7)
    r = rma(:yi, :vi; mods="~ g", data=t)
    @test r.coefnames == ["intrcpt", "g.L", "g.Q"]
    @test coef(r) ≈ [0.383524250719163, -0.104762537157792, 0.142134337121812] rtol = 1e-6
    r = rma(:yi, :vi; mods="~ factor(g)", data=t)
    @test r.coefnames == ["intrcpt", "factor(g).L", "factor(g).Q"]
    r = rma(:yi, :vi; mods="~ g - 1", data=t)
    @test r.coefnames == ["glo", "gmid", "ghi"]
    @test coef(r) ≈ [0.515628651303940, 0.267472050426774, 0.367472050426774] rtol = 1e-6
    r = rma(:yi, :vi; mods="~ g * x", data=t)
    @test r.coefnames == ["intrcpt", "g.L", "g.Q", "x", "g.L:x", "g.Q:x"]
    @test coef(r) ≈ [0.39507246376810284, 0.80241247778123836, 0.33689358926103952, -0.00405797101449219,
                     -0.24595018476053376, -0.05395977404391725] rtol = 1e-6
    m = rma_mv(:yi, :vi; mods="~ g", random="~ 1 | s", data=t)
    @test coef(m) ≈ [0.383524707374, -0.104762716581, 0.142134440712] rtol = 1e-5
    e = emmeans(emmprep(rma(:yi, :vi; mods="~ g", data=t)), "~ g")
    @test e["g"] == ["lo", "mid", "hi"]
    @test e["emmean"] ≈ [0.5156287, 0.2674721, 0.3674721] rtol = 1e-5
    # unused first level: kept (redundant column dropped), but removed by factor()
    u = categorical(["b", "a", "b", "a", "b", "a", "b"]; levels=["c", "b", "a"])
    t2 = merge(t, (u=u,))
    r = quiet(() -> rma(:yi, :vi; mods="~ u", data=t2))
    @test r.coefnames == ["intrcpt", "ub"]
    @test coef(r) ≈ [0.5625, -0.2125] rtol = 1e-6
    r = rma(:yi, :vi; mods="~ factor(u)", data=t2)
    @test r.coefnames == ["intrcpt", "factor(u)a"]
    @test coef(r) ≈ [0.35, 0.2125] rtol = 1e-6
    # inner factor of a '~ inner | outer' term
    g = categorical(repeat(["b", "a"], 4); levels=["b", "a"])
    t3 = (yi=[.1, .5, .2, .9, .3, .4, .8, .2], vi=[.1, .2, .1, .3, .1, .2, .1, .15], s=repeat(1:4; inner=2), g=g)
    m = quiet(() -> rma_mv(:yi, :vi; mods="~ g", random="~ g | s", struct_="HCS", data=t3))
    @test coef(m) ≈ [0.35, 0.09897700713] rtol = 1e-4
    @test m.tau2 ≈ [0.0167955173, 0.0096932973] rtol = 1e-3
end
else
    @info "CategoricalArrays not found: its checks are skipped"
end

@testset "5. named digits" begin
    r = rma(:yi, :vi; data=esc())
    want = [2.0, 4, 4, 4, 4, 4, 4, 4, 4]
    for dg in (Dict("est" => 2), ["est" => 2], [:est => 2], Dict(:est => 2), (est=2,))
        for f in (blup, leave1out, rstandard, rstudent)
            @test f(r; digits=dg).digits == want
        end
        @test cumul(r; digits=dg) !== nothing
        @test MP.influence(r; digits=dg) !== nothing
        @test occursin("-0.22", sprint(show, MIME"text/plain"(), MP.influence(r; digits=dg)))
    end
end

@testset "6. study labels, stored call, ambiguous argument" begin
    d = esc()
    r = rma(:yi, :vi; data=d)
    @test rstandard(r).slab == 1:13 && eltype(rstandard(r).slab) <: Integer
    @test rstudent(r).slab == 1:13 && eltype(rstudent(r).slab) <: Integer
    for m in (rma_mv(d.yi, d.vi), rma_mh(ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcg())), f in (rstandard, rstudent)
        @test eltype(f(m).slab) <: Integer
    end
    @test MP.rcall(r)[:method] === nothing
    @test MP.rcall(rma(:yi, :vi; data=d, method="DL"))[:method] == "DL"
    @test rma(:yi, :vi; data=d, method="DL").method == "DL" && r.method == "REML"
    g = emmprep(rma(:yi, :vi; mods="~ alloc", data=d))
    @test_throws ErrorException("argument 3 matches multiple formal arguments") emmeans(g, "alloc"; o=1)
end

@testset "7. assigning an escalc column to a DataFrame stores a copy" begin
    d = esc()
    y0 = collect(d.yi); v0 = collect(d.vi); a0 = collect(d.author)
    df = bcg(); df.yi = d.yi; df[!, :vi] = d.vi; df[!, "au"] = d.author
    sort!(df, :year)
    @test collect(d.yi) == y0 && collect(d.vi) == v0 && collect(d.author) == a0
    @test coef(rma(:yi, :vi; mods="~ ablat", data=d)) ≈ [0.25146429437, -0.02910166093] rtol = 1e-8
    @test rma(:yi, :vi; data=df).measure == "RR"
    df = bcg(); df.vi = d[:, "vi"]; df.yi = d[:, "yi"]; sort!(df, :year)
    @test collect(d.yi) == y0 && collect(d.vi) == v0
    g = MP.EsFactor(["b", "a", "c"])
    df = DataFrame(k=[3, 1, 2]); df.g = g; sort!(df, :k)
    @test collect(g) == ["b", "a", "c"]
    d.yi[1] = 5.0                                          # on the object itself: still reaches the fit
    @test coef(rma(:yi, :vi; data=d))[1] ≈ -0.315405746335 rtol = 1e-9
end

@testset "8. slab/ni of a column are used only while its values are unchanged" begin
    d = escalc("GEN"; yi=[1.0, 2, 3], vi=[.1, .2, .3], slab=["c", "a", "b"], data=DataFrame(k=[3, 1, 2]))
    df = DataFrame(k=[3, 1, 2]); df.yi = d.yi; df.vi = d.vi
    @test rma(:yi, :vi; data=df).slab == ["c", "a", "b"]
    sort!(df, :k)
    @test rma(:yi, :vi; data=df).slab == ["1", "2", "3"]
    @test rma(df.yi, df.vi).slab == ["1", "2", "3"]
    df2 = DataFrame(k=1:3); df2.yi = df.yi; df2.vi = df.vi   # copying a reordered column does not revive them
    @test rma(:yi, :vi; data=df2).slab == ["1", "2", "3"]
    d.yi[1] = 5.0                                            # R: d$yi[1] <- 5 keeps the attributes
    @test rma(d.yi, d.vi).slab == ["c", "a", "b"]
end

@testset "9. regtest(predictor=\"ni\") with escalc columns" begin
    d = esc()
    df = bcg(); df.yi = d.yi; df.vi = d.vi
    for r in (rma(d.yi, d.vi), rma(:yi, :vi; data=df))
        x = regtest(r; predictor="ni")
        @test x.zval ≈ 2.04875356586 rtol = 1e-8
        @test x.pval ≈ 0.04048621838 rtol = 1e-7
    end
    r = rma(:yi, :vi; data=df)
    sort!(df, :year)                                         # the sizes no longer line up with the rows
    @test MP.fit_ni(r) === nothing
    @test MP.fit_ni(rma(:yi, :vi; data=df)) === nothing
end

@testset "10. conv_delta / conv_fivenum with a factor in a NamedTuple" begin
    g = MP.HFactor(["lo", "hi"], [1, 2])
    x = conv_delta(; yi=:yi, vi=:vi, data=(yi=[.1, .2], vi=[.1, .1], g=g), transf=exp, var_names=["e", "ev"])
    @test x.cols[3] isa MP.HFactor && x.cols[3].levels == ["lo", "hi"]
    x = conv_fivenum(; q1=:a, median=:m, q3=:b, n=:n, data=(a=[1.0, 2], m=[2.0, 3], b=[3.0, 5], n=[20, 30], g=g))
    @test x.cols[5] isa MP.HFactor
end

if HASCAT
@testset "11. escalc objects with CategoricalArray columns" begin
    t = bcg()
    t.ao = categorical(t.alloc; levels=["systematic", "random", "alternate"], ordered=true)
    e = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=t)
    @test occursin("alternate", sprint(show, MIME"text/plain"(), e))
    s = e[1:11, :]
    for data in (s, s[1:11, :])                              # the order of the levels and 'ordered' survive
        r = rma(:yi, :vi; mods="~ ao", data=data)
        @test r.coefnames == ["intrcpt", "ao.L", "ao.Q"]
        @test coef(r) ≈ [-0.7673097163, 0.2118561644, 0.2445084381] rtol = 1e-6
    end
    @test occursin("random", sprint(show, MIME"text/plain"(), s))
    @test length(summary(e).zi) == 13
end
end

@testset "12. a copy of a factor or column wrapper keeps its type" begin
    f = MP.EFactor(["b", "a", missing]; levels=["b", "a"], ordered=true)
    c = copy(f)
    @test c isa MP.EFactor && c.levels == ["b", "a"] && c.ordered && isequal(c.codes, f.codes)
    c.codes[1] = 2
    @test f[1] == "b"
    x = MP.EscalcFrame(["f", "n"], Any[f, [1, 2, 3]])
    v = MP.rsubset(x, :, "f")                                # x[, "f"] is the factor, as in R
    @test v isa MP.EFactor && v.levels == ["b", "a"] && v.ordered
    @test copy(MP.Reshape.MatrixColumn([1, 2])) isa MP.Reshape.MatrixColumn
    l = copy(MP._LevelCol(["a"], ["a", "b"], false))
    @test l isa MP._LevelCol && l.levels == ["a", "b"]
end

end
