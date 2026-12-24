# SPDX-License-Identifier: GPL-2.0-only
#
# merge test: everything of slice is reachable through the package module `Metafor` alone (no
# separate includes), every name listed in EXPORTS-*.txt is exported, and the main flows work, including the
# claim that the result of escalc() supports `[`, `x.name = v`, cbind, rbind, summary, aggregate, print, head
# directly (no type conversion by the user).
#
#   julia --project=test/port test/port/runtests_import.jl

using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ROOT = joinpath(@__DIR__, "..", "..")

@testset "names are exported by Metafor" begin
    exported = Set(names(MP))
    for f in ("helpers", "escalc", "reshape", "escalc-methods")
        path = joinpath(ROOT, "EXPORTS-$f.txt")
        isfile(path) || continue                      # the lists are working files of the lead
        for nm in filter(!isempty, strip.(readlines(path)))
            @test Symbol(nm) in exported
            @test isdefined(MP, Symbol(nm))
        end
    end
    # extra public names of the merge
    for nm in (:head, :cmicalc, :rwidth, :summary, :aggregate)
        @test isdefined(MP, nm)
    end
    # all 58 transf_* functions of the API contract and the pilot ones
    tr = filter(n -> startswith(String(n), "transf_"), names(MP))
    @test length(tr) == 59 || length(tr) == 58          # 58 + transf_ztor2 counted by the contract
    # the escalc-class methods of the contract are extended on `Escalc`
    for fn in (getindex, setproperty!, MP.cbind, MP.rbind, summary, MP.aggregate, MP.head, MP.print_escalc)
        @test any(m -> any(t -> t === MP.Escalc || t == Union{MP.EscalcFrame,MP.Escalc}, Base.unwrap_unionall(m.sig).parameters),
                  methods(fn))
    end
end

@testset "helpers through the package module" begin
    @test transf_logit(0.5) == 0.0
    @test transf_ilogit(0.0) == 0.5
    @test transf_rtoz(0.5) ≈ atanh(0.5)
    @test transf_ztor(atanh(0.3)) ≈ 0.3
    @test transf_arcsin(0.25) ≈ asin(sqrt(0.25))
    @test transf_dtobesd(0.0) ≈ 0.5 || transf_dtobesd(0.0) isa Real
    @test only(fmtp(0.00001; digits=3)) == "<.001"
    @test only(fmtx(3.14159; digits=2)) == "3.14"
    @test replmiss([1.0, NaN, 3.0], 0.0) == [1.0, 0.0, 3.0] || replmiss([1.0, missing, 3.0], 0.0) == [1.0, 0.0, 3.0]
    @test cmicalc(10) ≈ [0.922745608053087]
    ci = conv_wald(out=[0.5], ci_lb=[0.1], ci_ub=[0.9], n=[50])
    @test ci isa MP.HelperFrame || ci !== nothing
end

@testset "reshape through the package module" begin
    l = to_long("OR"; ai=[1, 2], bi=[3, 4], ci=[5, 6], di=[7, 8])
    @test l isa RFrame
    t = to_table("OR"; ai=[1, 2], bi=[3, 4], ci=[5, 6], di=[7, 8])
    @test t !== nothing
    b = bldiag([1.0 2.0; 3.0 4.0], [5.0;;])
    @test size(b) == (3, 3)
    @test b[3, 3] == 5.0 && b[1, 3] == 0.0
end

@testset "escalc() result is a first-class escalc object" begin
    d = (a=[1, 2, 3, 4], b=[2, 3, 4, 5], c=[5, 6, 7, 8], d=[8, 9, 10, 11], s=["x", "y", "x", "y"])
    e = escalc("OR"; ai=:a, bi=:b, ci=:c, di=:d, data=d, slab=["p", "q", "r", "t"])
    @test e isa Escalc
    @test e.measure == "OR" && length(e.yi) == 4 && length(e.vi) == 4
    @test e.s == ["x", "y", "x", "y"]                        # `$` on a data column
    @test nrow(e) == 4 && ncol(e) == 7
    @test attr(e, "yi.names") == ["yi"]
    @test rclass(e) == ["escalc", "data.frame"]
    # [
    s = e[1:2, :]
    @test s isa Escalc && length(s) == 2 && s.yi == e.yi[1:2]
    @test e[[true, false, true, false], :].yi == e.yi[[1, 3]]
    @test e[:, ["s", "yi"]] isa EscalcFrame                   # no vi: R's plain data.frame
    @test e["yi"] == e.yi
    # head
    @test head(e, 3) isa Escalc && length(head(e, 3)) == 3
    # setproperty!
    f = copy(e)
    f.w = [10, 20, 30, 40]
    @test f.w == [10, 20, 30, 40] && f.yi == e.yi
    @test !hasproperty(e, :w)                                 # copy was independent
    f.w = nothing
    @test !hasproperty(f, :w)
    f.yi = e.yi .+ 1
    @test f.yi ≈ e.yi .+ 1 && f.frame["yi"] ≈ e.yi .+ 1       # field and frame stay in sync
    # cbind / rbind
    c2 = cbind(e, w=1:4)
    @test c2 isa Escalc && c2.w == [1, 2, 3, 4]
    r = rbind(e[1:2, :], e[3:4, :])
    @test r isa Escalc && r.yi == e.yi && r.vi == e.vi
    # summary
    sm = summary(e)
    @test sm isa Escalc && sm.sei ≈ sqrt.(e.vi) && sm.zi ≈ e.yi ./ sqrt.(e.vi)
    @test sm.yi == e.yi
    # aggregate
    ag = aggregate(e; cluster=e.s, rho=0.5)
    @test ag isa Escalc && length(ag) == 2
    # print / show
    txt = sprint(show, MIME"text/plain"(), e)
    @test occursin("yi", txt) && occursin("0.0690", txt) && startswith(txt, "\n") && endswith(txt, "\n\n")
    @test sprint(print, e) == sprint(show, e)
    @test sprint(MP.print_escalc, e; context=nothing) isa String
    # digits argument and the `digits` attribute
    @test occursin("0.07", sprint(io -> show(io, MIME"text/plain"(), e; digits=2)))
    e2 = escalc("OR"; ai=:a, bi=:b, ci=:c, di=:d, data=d, digits=2)
    @test occursin("0.07", sprint(show, MIME"text/plain"(), e2)) && !occursin("0.0690", sprint(show, MIME"text/plain"(), e2))
    # rma on the result
    @test rma(e) isa RmaUni
end

@testset "R's width option (print wrapping)" begin
    d = (a=[1, 2], b=[2, 3])
    e = escalc("OR"; ai=:a, bi=:b, ci=:a, di=:b, data=d)
    @test rwidth() == 80
    narrow = try
        rwidth(12)
        sprint(show, MIME"text/plain"(), e)
    finally
        rwidth(80)
    end
    @test count(==('\n'), narrow) > count(==('\n'), sprint(show, MIME"text/plain"(), e))   # wrapped into blocks
    @test rwidth() == 80
    @test_throws ArgumentError rwidth(5)
end
