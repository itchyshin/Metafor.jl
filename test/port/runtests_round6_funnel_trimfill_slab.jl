# SPDX-License-Identifier: GPL-2.0-only
# funnel() of a trimfill() result with a `slab` of the wrong length: R's funnel.rma() compares it with x$k.all (the size of the
# original data set plus the filled-in studies) and stops with a clear error; the port stopped later with a BoundsError.
# Reference: R 4.6.0, metafor 5.3-4, dat.bcg with trimfill(rma(yi, vi, method = "DL")) (k = 13, one study filled in, k.all = 14):
# slab of length 5, 13 and 20 stop with "Length of the 'slab' argument (n) does not correspond to the size of the original
# dataset (14)."; length 14 draws, with and without label = TRUE.
using Test
using Metafor
const MP = Metafor

bcg = load_dataset("dat.bcg")
dat = escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg)
tf = trimfill(rma_uni(dat.yi, dat.vi; method="DL"))
letters14 = string.(collect('a':'n'))

@testset "funnel(trimfill) with a slab of the wrong length" begin
    @test tf["k.all"] == 14
    for n in (5, 13, 20), lab in (false, true)
        sl = n <= 14 ? letters14[1:n] : vcat(letters14, string.(collect('o':'t')))
        e = try MP.funnel(tf; draw=false, slab=sl, label=lab); nothing catch err; err end
        @test e isa ArgumentError
        @test e.msg == "Length of the 'slab' argument ($n) does not correspond to the size of the original dataset (14)."
    end
    for lab in (false, true)
        o = MP.funnel(tf; draw=false, slab=letters14, label=lab)
        @test o.slab == letters14
    end
    @test MP.funnel(tf; draw=false, label=true) !== nothing
end

@testset "funnel(trimfill) of a fit with a missing study or a subset: the result's own labels are not checked" begin
    # R 5.3-4: with study 3 missing k.all = 13 and a slab of 13 labels is cut to the 12 studies; with subset = c(1:4, 6:13)
    # x$slab has 13 labels and x$k.all is 14: the default plot draws, a slab of 13 labels stops with the length message, and
    # one of 14 labels stops too (R: "arguments imply differing number of rows: 13, 14")
    yna = Vector{Union{Missing,Float64}}(dat.yi); yna[3] = missing
    ta = trimfill(rma_uni(yna, dat.vi; method="DL"))
    @test ta["k.all"] == 13
    @test MP.funnel(ta; draw=false, slab=["s$i" for i in 1:13]).slab == ["s$i" for i in 1:13 if i != 3]
    ts = trimfill(rma_uni(dat.yi, dat.vi; method="DL", subset=[1:4; 6:13]))
    @test ts["k.all"] == 14 && length(ts["slab"]) == 13
    @test MP.funnel(ts; draw=false).slab == [["Study $i" for i in 1:13 if i != 5]; "Filled 1"]
    e = try MP.funnel(ts; draw=false, slab=["s$i" for i in 1:13]); nothing catch err; err end
    @test e isa ArgumentError && startswith(e.msg, "Length of the 'slab' argument (13)")
    @test_throws Exception MP.funnel(ts; draw=false, slab=["s$i" for i in 1:14])
end
