# SPDX-License-Identifier: GPL-2.0-only
# forest(predstyle = "shade") and addpoly(predstyle = "shade"): all 10000 colours of the shaded prediction distribution as
# exact strings against R metafor 5.3-4. R's last colour is decided by a comparison in the last bit (is the density at the
# upper end equal to the smallest density?), so this file checks, bit for bit,
#   nmath: qnorm(), dnorm() of the plotting code and exp(), tanh() as used for transformations against R's values;
#   exact: addpoly_default() with the estimate and the SE of the prediction interval given as R's doubles (57 fits of R
#          and 52 random pairs; normal and t based): every colour is R's when the interval is normal based (t based: colours 2 to 9999);
#   fits:  forest() of 62 Julia fits against forest.rma() of the same fits in R: colours 2 to 9999 always, and all
#          10000 whenever the Julia fit has R's pred and pi.se bit for bit (the last bit of an R fit depends on the BLAS
#          library R runs with, see COMPATIBILITY.md).
# The oracle is R 4.6.0 on arm64 macOS. The C library (exp, log, tanh) and the use of fused multiply-adds in compiled R
# differ between platforms in the last bit, so the bit for bit assertions run on arm64 macOS only; elsewhere the values
# are compared within a few units in the last place and the colours without the two ends.
# Oracle: oracle_forest_shade_exact/oracle-forest-shade-exact.json (make_forest_shade_exact.R).
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_forest_shade_exact.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const ORACLE_PLATFORM = Sys.isapple() && Sys.ARCH === :aarch64
const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_forest_shade_exact", "oracle-forest-shade-exact.json"))
hx(s) = parse(Float64, s)
aslist(v) = v isa AbstractVector ? v : Any[v]
dec(c) = reduce(vcat, [fill(String(v), Int(n)) for (v, n) in zip(aslist(c["values"]), aslist(c["lengths"]))])
shade(tr) = String.([c for c in tr if c.fn == "rect" && length(get(c.args, "col", [])) > 1000][1].args["col"])
quiet(f) = with_logger(f, NullLogger())
f64(v) = Float64.(collect(v))

@testset "R's qnorm, dnorm, exp and tanh, bit for bit" begin
    nm = OR["nmath"]
    p = hx.(nm["p"]); x = hx.(nm["x"]); z = hx.(nm["z"])
    same(a, b) = ORACLE_PLATFORM ? a == b : all(abs.(a .- b) .<= 4 .* eps.(max.(abs.(b), 1.0)))
    @test same(MP._plot_qnorm.(p), hx.(nm["qnorm"]))
    @test same(MP._plot_qnorm.(p, 0.3, 0.7), hx.(nm["qnorm2"]))
    @test same(MP._plot_dnorm_r.(x), hx.(nm["dnorm"]))
    @test same(MP._plot_dnorm_r.(x, 0.3, 0.7), hx.(nm["dnorm2"]))
    @test same(MP._plot_sapply(tanh, z), hx.(nm["tanh"]))   # the molloy2014 row of forest(transf = tanh) is among these
    @test same(MP._plot_sapply(exp, z), hx.(nm["exp"]))
end

bcg = load_dataset("dat.bcg")
dat = escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg)
resD = rma_uni(dat.yi, dat.vi; method="DL", slab=["T" * string(Int(t)) for t in bcg.trial], measure="RR")

@testset "shade colours from R's doubles (addpoly_default)" begin
    nnorm = 0; nsame = 0; nt = 0; tsame = 0
    for (name, c) in sort(collect(OR["exact"]); by=first)
        pred = hx(c["pred"]); se = hx(c["pi_se"]); ddf = hx(c["ddf"]); dist = String(c["dist"])
        r = MP.Recorder()
        quiet() do
            MP.forest_trace(resD; rec=r, addfit=false, ylim=[-3, resD.k + 5], rows=3:(resD.k + 2), alim=[-6, 6], xlim=[-12, 10])
            MP.addpoly_default([pred]; ci_lb=[pred - se / 3], ci_ub=[pred + se / 3], pi_lb=[hx(c["pi_lb"])], pi_ub=[hx(c["pi_ub"])],
                               pi_se=se, pi_dist=dist, pi_ddf=ddf, rows=1, level=c["level"], predstyle="shade", rec=r)
        end
        jc = shade(r.calls); rc = dec(c["cols"])
        @test length(jc) == length(rc) == c["cols"]["n"]
        if dist == "norm"
            nnorm += 1; nsame += jc == rc
            jc == rc || println("  $name: ", count(jc .!= rc), " colours differ, first at ", findfirst(jc .!= rc))
            ORACLE_PLATFORM ? @test(jc == rc) : @test(jc[2:end-1] == rc[2:end-1])
        else
            # t based: R's qt() and dt() are not reproduced bit for bit, so the colour at either end (the end with the
            # smallest density gets the lightest colour) can differ (COMPATIBILITY.md)
            nt += 1; tsame += jc == rc
            @test jc[2:end-1] == rc[2:end-1]
        end
    end
    println("  normal based: all 10000 colours equal in $nsame of $nnorm cases; t based: in $tsame of $nt cases")
    @test nnorm >= 90
end

@testset "shade colours of 62 fits (forest)" begin
    hk = load_dataset("dat.hackshaw1998"); hy = f64(hk.yi); hv = f64(hk.vi)
    rd = load_dataset("dat.raudenbush1985"); ry = f64(rd.yi); rv = f64(rd.vi)
    kn = load_dataset("dat.konstantopoulos2011")
    ml = load_dataset("dat.molloy2014"); mz = escalc("ZCOR"; ri=ml.ri, ni=ml.ni)
    rD = rma_uni(ry, rv; method="DL", measure="SMD"); rK = rma_uni(ry, rv; method="REML", test="knha", measure="SMD")
    bR = rma_uni(dat.yi, dat.vi; measure="RR"); mD = rma_uni(mz.yi, mz.vi; method="DL", measure="ZCOR")
    F = Dict{String,Any}()
    for k in 20:37, m in ("DL", "REML"); F["hk$(k)$m"] = (rma_uni(hy[1:k], hv[1:k]; method=m, measure="OR"), (;)); end
    for k in 6:19; F["rd$(k)PM"] = (rma_uni(ry[1:k], rv[1:k]; method="PM", measure="SMD"), (;)); end
    F["rdDL"] = (rD, (;)); F["rdK"] = (rK, (;)); F["knDL"] = (rma_uni(f64(kn.yi), f64(kn.vi); method="DL", measure="SMD"), (;))
    F["rdDL.atransf.exp"] = (rD, (; atransf=exp)); F["rdDL.t"] = (rD, (; predtype="t")); F["rdK.riley"] = (rK, (; predtype="riley"))
    F["rdDL90"] = (rD, (; level=90)); F["bcgREML"] = (bR, (;))
    F["rdDL.transf.exp"] = (rD, (; transf=exp)); F["bcgREML.transf.exp"] = (bR, (; transf=exp))
    F["molloyDL.transf.tanh"] = (mD, (; transf=tanh)); F["molloyDL.transf.ztor"] = (mD, (; transf=transf_ztor))
    @test sort(collect(keys(F))) == sort(collect(keys(OR["fits"])))
    nfit = 0; nbits = 0; nall = 0
    for (name, c) in sort(collect(OR["fits"]); by=first)
        res, kw = F[name]
        tr = quiet(() -> forest(res; predstyle="shade", draw=false, kw...))
        jc = shade(tr.trace); rc = dec(c["cols"])
        p = quiet(() -> haskey(kw, :predtype) ? predict(res; level=c["level"], predtype=kw.predtype) : predict(res; level=c["level"]))
        samebits = p.pred[1] == hx(c["pred"]) && p.pi_se[1] == hx(c["pi_se"])
        nfit += 1; nbits += samebits; nall += jc == rc
        @test length(jc) == length(rc)
        @test isapprox(p.pred[1], hx(c["pred"]); rtol=1e-12) && isapprox(p.pi_se[1], hx(c["pi_se"]); rtol=1e-10)
        jc[2:end-1] == rc[2:end-1] || println("  $name: ", count(jc .!= rc), " colours differ, first at ", findfirst(jc .!= rc))
        @test jc[2:end-1] == rc[2:end-1]            # the colours at the two ends rest on the last bit of the fit
        if ORACLE_PLATFORM && samebits && String(c["dist"]) == "norm"
            @test jc == rc
        end
    end
    println("  $nfit fits: pred and pi.se equal to R's bit for bit in $nbits; all 10000 colours equal in $nall")
end

@testset "labels of forest(transf = tanh) and forest(atransf = exp)" begin
    ml = load_dataset("dat.molloy2014"); mz = escalc("ZCOR"; ri=ml.ri, ni=ml.ni)
    mD = rma_uni(mz.yi, mz.vi; method="DL", measure="ZCOR")
    rd = load_dataset("dat.raudenbush1985"); rD = rma_uni(f64(rd.yi), f64(rd.vi); method="DL", measure="SMD")
    labs(res; kw...) = (tr = quiet(() -> forest(res; draw=false, kw...));
                        String[string(l) for c in tr.trace if c.fn == "text" for l in (c.args["labels"] isa AbstractVector ? c.args["labels"] : [c.args["labels"]])])
    # all 16 rows of dat.molloy2014: row 7 is tanh(yi) = 0.17500000000000002 in R (label 0.18), one ulp less with Julia's own tanh
    if ORACLE_PLATFORM
        @test labs(mD; transf=tanh) == String.(OR["labels"]["molloy.tanh"])
        @test labs(mD; atransf=tanh) == String.(OR["labels"]["molloy.atransf.tanh"])
    else        # row 7 sits on a rounding boundary that depends on the C library's tanh: all other labels
        keep = [i for (i, l) in enumerate(String.(OR["labels"]["molloy.tanh"])) if !startswith(l, " 0.18 [ 0.03")]
        @test labs(mD; transf=tanh)[keep] == String.(OR["labels"]["molloy.tanh"])[keep]
        @test labs(mD; atransf=tanh)[keep] == String.(OR["labels"]["molloy.atransf.tanh"])[keep]
    end
    @test labs(rD; atransf=exp, digits=4) == String.(OR["labels"]["rd.atransf.exp"])
end
