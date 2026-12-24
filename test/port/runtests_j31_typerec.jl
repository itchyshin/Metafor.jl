# SPDX-License-Identifier: GPL-2.0-only
# j31 (lane jl-type-records-13dec): the element lists of the result types AnovaWald, Confint and PredictRma follow R's names()
# of anova.rma, confint.rma and predict.rma ("." -> "_"); the `class` element of a Wald.btt test is R's class(x); the top-level
# `digits` of a list.confint.rma (rma.ls, several scale coefficients) is R's 9-vector; predict()'s default study labels are
# whole numbers as in R (`seq_len(k.new)` or the fit's default labels), "" for a single new value, the user's labels as text.
# Oracle: oracle_j31_typerec/oracle-j31-typerec.json (R 4.6.0, metafor 5.3-4; made by oracle_j31_typerec/make_j31_typerec.R).
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. test/port/runtests_j31_typerec.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const TRM = Metafor

const TR_O = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_typerec", "oracle-j31-typerec.json"))
const TR_D = let d = TR_O["data"]
    Dict{Symbol,Any}(:yi => Float64.(d["yi"]), :vi => Float64.(d["vi"]), :ablat => Float64.(d["ablat"]), :trial => Int.(d["trial"]),
                     :ai => Int.(d["ai"]), :bi => Int.(d["bi"]), :ci => Int.(d["ci"]), :di => Int.(d["di"]), :author => String.(d["author"]))
end
trq(f) = with_logger(f, NullLogger())
rset(v) = Set(replace(String(s), "." => "_") for s in v if !isempty(s))
pset(x) = Set(String(s) for s in propertynames(x))

const D = TR_D
const U_dl = trq(() -> TRM.rma_uni(D[:yi], D[:vi]; method="DL"))
const U_fe = trq(() -> TRM.rma_uni(D[:yi], D[:vi]; method="FE"))
const U_m1 = trq(() -> TRM.rma_uni(D[:yi], D[:vi]; mods="~ ablat", data=D, method="REML"))
const U_kn = trq(() -> TRM.rma_uni(D[:yi], D[:vi]; mods="~ ablat", data=D, method="REML", test="knha"))
const LS1 = trq(() -> TRM.rma_uni(D[:yi], D[:vi]; scale="~ ablat", data=D, method="REML"))
const MV = trq(() -> TRM.rma_mv(D[:yi], D[:vi]; random="~ 1 | trial", data=D))
const MVm = trq(() -> TRM.rma_mv(D[:yi], D[:vi]; mods="~ ablat", random="~ 1 | trial", data=D))
const MH = trq(() -> TRM.rma_mh(; ai=D[:ai], bi=D[:bi], ci=D[:ci], di=D[:di], measure="OR"))
const PT = trq(() -> TRM.rma_peto(; ai=D[:ai], bi=D[:bi], ci=D[:ci], di=D[:di]))
const GL = trq(() -> TRM.rma_glmm(; ai=D[:ai], bi=D[:bi], ci=D[:ci], di=D[:di], measure="OR", model="UM.FS", mods="~ ablat", data=D))
const U_au = trq(() -> TRM.rma_uni(D[:yi], D[:vi]; mods="~ ablat", data=D, slab=D[:author]))
col(v) = reshape(Float64.(v), :, 1)

@testset "j31 type records: AnovaWald element names (R anova.rma)" begin
    A = TR_O["anova"]
    port = Dict("U_m1_btt" => () -> TRM.anova(U_m1), "U_kn_btt" => () -> TRM.anova(U_kn), "MVm_btt" => () -> TRM.anova(MVm),
                "LS1_btt" => () -> TRM.anova(LS1; btt=1), "U_m1_X" => () -> TRM.anova(U_m1; X=[1.0 30.0]),
                "MVm_X" => () -> TRM.anova(MVm; X=[1.0 30.0]), "LS1_att" => () -> TRM.anova(LS1; att=2),
                "LS1_Z" => () -> TRM.anova(LS1; Z=[1.0 30.0]))
    for (k, f) in sort(collect(port); by=first)
        @testset "$k" begin
            @test pset(trq(f)) == rset(A[k])
        end
    end
    C = TR_O["anova_class"]
    @test trq(() -> TRM.anova(U_m1)).class == String.(C["U_m1"])
    @test trq(() -> TRM.anova(MVm)).class == String.(C["MVm"])
    @test trq(() -> TRM.anova(LS1; btt=1)).class == String.(C["LS1"])
    # 14 Dec 2026 (lane jl-misc-14dec): R's class(x) also for robust(), trimfill() and selmodel() fits (the first version of this
    # test covered only rma.uni, rma.ls and rma.mv)
    U_rb = trq(() -> TRM.robust(U_m1, D[:trial]))
    MVm_rb = trq(() -> TRM.robust(MVm, D[:trial]))
    U_tf = trq(() -> TRM.trimfill(U_dl))
    U_sel = trq(() -> TRM.selmodel(U_dl; type="halfnorm"))
    @test trq(() -> TRM.anova(U_rb)).class == String.(C["U_rb"])
    @test trq(() -> TRM.anova(MVm_rb)).class == String.(C["MVm_rb"])
    @test trq(() -> TRM.anova(U_tf)).class == String.(C["U_tf"])
    @test trq(() -> TRM.anova(U_sel)).class == String.(C["U_sel"])
    @test pset(trq(() -> TRM.anova(U_rb))) == rset(C["U_rb_names"])
    @test pset(trq(() -> TRM.anova(U_tf))) == rset(C["U_tf_names"])
    # the port's own fields stay readable and are listed with private = true
    a = trq(() -> TRM.anova(U_m1))
    @test :class_f in propertynames(a, true) && :Xb in propertynames(a, true)
end

@testset "j31 type records: Confint element names (R confint.rma)" begin
    C = TR_O["confint"]
    port = Dict("U_dl" => () -> TRM.confint(U_dl), "U_dl_fixed" => () -> TRM.confint(U_dl; fixed=true),
                "U_dl_fixedonly" => () -> TRM.confint(U_dl; fixed=true, random=false), "MH" => () -> TRM.confint(MH),
                "PT" => () -> TRM.confint(PT), "LS1_alpha2" => () -> TRM.confint(LS1; alpha=2), "MV" => () -> TRM.confint(MV))
    for (k, f) in sort(collect(port); by=first)
        @testset "$k" begin
            @test pset(trq(f)) == rset(C[k])
        end
    end
    # list.confint.rma of an rma.ls fit with two scale coefficients: the elements 1, 2 and R's 9-vector digits
    L = trq(() -> TRM.confint(LS1))
    @test L.digits isa AbstractVector && Float64.(collect(L.digits)) == Float64.(TR_O["confint_list_digits"])
    @test Set(String(s) for s in propertynames(L)) == Set(["1", "2", "digits"])
    ci = trq(() -> TRM.confint(U_dl))
    @test :fixed_names in propertynames(ci, true) && :random_names in propertynames(ci, true)
end

@testset "j31 type records: PredictRma element names and slab (R predict.rma)" begin
    P = TR_O["predict"]
    port = Dict("U_fe" => () -> TRM.predict(U_fe), "U_dl" => () -> TRM.predict(U_dl), "U_m1" => () -> TRM.predict(U_m1),
                "U_kn" => () -> TRM.predict(U_kn), "U_m1_new" => () -> TRM.predict(U_m1; newmods=col([10, 30])),
                "LS1" => () -> TRM.predict(LS1), "MVm" => () -> TRM.predict(MVm))
    for (k, f) in sort(collect(port); by=first)
        @testset "$k" begin
            @test pset(trq(f)) == rset(P[k])
        end
    end
    S = TR_O["predict_slab"]
    sl = Dict("U_m1" => () -> TRM.predict(U_m1), "U_m1_new" => () -> TRM.predict(U_m1; newmods=col([10, 30, 50])),
              "U_m1_new1" => () -> TRM.predict(U_m1; newmods=col([10])), "U_dl" => () -> TRM.predict(U_dl),
              "LS1" => () -> TRM.predict(LS1), "GL" => () -> TRM.predict(GL), "U_m1_author" => () -> TRM.predict(U_au))
    for (k, f) in sort(collect(sl); by=first)
        @testset "slab $k" begin
            s = trq(f).slab
            @test (eltype(s) <: Integer) == S[k]["num"][1]
            @test string.(s) == String.(S[k]["val"])
        end
    end
    # rma.mv: needs the patch planning/w5/jl-type-records-13dec/tr_confint_rma_mv-slab.patch (file in use by another lane)
    @testset "slab MVm" begin
        s = trq(() -> TRM.predict(MVm)).slab
        if eltype(s) <: Integer
            @test string.(s) == String.(S["MVm"]["val"])
        else
            @test_broken eltype(s) <: Integer
        end
    end
    p = trq(() -> TRM.predict(U_fe))
    @test :test in propertynames(p, true) && p.test == "z"       # readable, not listed (R has no element 'test')
end
