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
