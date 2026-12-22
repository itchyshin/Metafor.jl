# permutest.rma.ls(): the permutation data frames of the result (beta.perm, zval.perm, alpha.perm, zval.alpha.perm) carry R's column names, so that
# R's out$alpha.perm$ablat works, and exist (as one NA cell) when a part of the model is skipped. The port returned plain matrices without names and
# left the four elements out of the result when skip_beta / skip_alpha was set (fits lane: `alpha.perm$ablat: element absent in port result`).
#
# Oracle: oracle_permutest_ls_frames/frames_oracle.tsv, made by oracle_permutest_ls_frames/make_frames.R (live R 4.6.0 + metafor 5.3-4: five rma.ls fits on
# BCG with measure RR, permutest(iter, seed, btt, att, skip.beta, skip.alpha)). The test runs R live (Rscript with R_LIBS_SITE= and R_LIBS=$METAFOR_R_LIBS,
# default /Users/z3437171/metafor-work/Rlib-5.3-4) and compares with the same script's output; without R it uses the stored file.
# Values: the permutations are R's (seeded), the refits agree to rtol 1e-6 + atol 1e-8 (the measured gap is far smaller, see the printed maximum).
using Test, Logging
isdefined(Main, :Metafor) || @eval using Metafor
const MP = Main.Metafor
const ODIR = joinpath(@__DIR__, "oracle_permutest_ls_frames")

function read_oracle(path)
    data = Dict{String,Vector{Float64}}(); frames = Dict{Tuple{String,String,String},Vector{Float64}}(); flags = Dict{Tuple{String,String},Bool}()
    vecs = Dict{Tuple{String,String},Vector{Float64}}(); order = Dict{Tuple{String,String},Vector{String}}()
    for (n, l) in enumerate(eachline(path))
        n == 1 && continue
        kind, case, el, col, i, v = split(l, '\t')
        x = v == "NaN" ? NaN : parse(Float64, v)
        if kind == "data"; push!(get!(data, String(el), Float64[]), x)
        elseif kind == "frame"
            push!(get!(frames, (String(case), String(el), String(col)), Float64[]), x)
            cols = get!(order, (String(case), String(el)), String[]); String(col) in cols || push!(cols, String(col))
        elseif kind == "vec"; push!(get!(vecs, (String(case), String(el)), Float64[]), x)
        else flags[(String(case), String(el))] = x == 1.0
        end
    end
    data, frames, flags, vecs, order
end
function live_oracle()
    libs = get(ENV, "METAFOR_R_LIBS", "/Users/z3437171/metafor-work/Rlib-5.3-4")
    rs = Sys.which("Rscript")
    (rs === nothing || !isdir(libs)) && return nothing
    out = tempname() * ".tsv"
    cmd = addenv(Cmd(`$rs make_frames.R $out`; dir=ODIR), "R_LIBS_SITE" => "", "R_LIBS" => libs)
    ok = try; success(pipeline(cmd; stdout=devnull, stderr=devnull)); catch; false; end
    ok && isfile(out) ? out : nothing
end
const LIVE = live_oracle()
LIVE === nothing && @info "runtests_permutest_ls_frames: Rscript or the R library not found; using the stored oracle"
const DATA, FRAMES, FLAGS, VECS, ORDER = read_oracle(LIVE === nothing ? joinpath(ODIR, "frames_oracle.tsv") : LIVE)

const CASES = Dict(   # id => (fit keywords, permutest keywords)
    "P1" => ((mods="~ 1", scale="~ ablat", method="REML"), (iter=50, seed=3)),
    "P2" => ((mods="~ ablat", scale="~ year", method="ML"), (iter=40, seed=5)),
    "P3" => ((mods="~ ablat + year", scale="~ ablat + year", method="ML"), (iter=30, seed=7, btt=2, att=3)),
    "P4" => ((mods="~ ablat", scale="~ year", method="ML"), (iter=30, seed=9, skip_alpha=true)),
    "P5" => ((mods="~ ablat", scale="~ year", method="ML"), (iter=30, seed=9, skip_beta=true)))
nt = (yi=DATA["yi"], vi=DATA["vi"], ablat=DATA["ablat"], year=DATA["year"])
quiet(f) = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do; f(); end

include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# Permutation distributions of location-scale fits. R's own rma.ls fit moves between arm64 macOS and x86-64 Linux (1e-6
# relative in se.alpha), and the port reaches R's numbers only on the R-order path of rma.ls (macOS arm64); with that path
# switched off on macOS arm64 18 of these comparisons fail.
const XF_FRAMES = xf_list(["P1/QS.perm", "P1/zval.alpha.perm/ablat", "P1/zval.alpha.perm/intrcpt",
                           "P2/beta.perm/ablat", "P2/beta.perm/intrcpt", "P2/QM.perm", "P2/zval.perm/ablat", "P2/zval.perm/intrcpt",
                           "P3/alpha.perm/ablat", "P3/alpha.perm/intrcpt", "P3/alpha.perm/year", "P3/QS.perm",
                           "P3/zval.alpha.perm/ablat", "P3/zval.alpha.perm/intrcpt", "P3/zval.alpha.perm/year"])
maxrel = Ref(0.0)
@testset "permutest.rma.ls data frames (names and cells) against R" begin
    for id in sort(collect(keys(CASES)))
        fk, pk = CASES[id]
        res = quiet() do
            x = MP.rma_uni(nt.yi, nt.vi; data=nt, fk...)
            MP.permutest_ls(x; pk...)
        end
        @testset "$id" begin
            @test res["skip.beta"] == FLAGS[(id, "skip.beta")] && res["skip.alpha"] == FLAGS[(id, "skip.alpha")]
            for el in ("beta.perm", "zval.perm", "alpha.perm", "zval.alpha.perm")
                m = res[el]
                cols = ORDER[(id, el)]
                @testset "$el" begin
                    @test m isa AbstractMatrix{Float64}
                    @test MP.PermutestLs.colnames(m) == cols                      # names(out$alpha.perm)
                    @test size(m, 2) == length(cols)
                    for (j, cn) in enumerate(cols)
                        want = FRAMES[(id, el, cn)]
                        @test size(m, 1) == length(want)
                        got = getproperty(m, Symbol(cn))                             # out$alpha.perm$ablat
                        @test isequal(got, m[:, j])
                        ok = all(i -> (isnan(got[i]) && isnan(want[i])) || isapprox(got[i], want[i]; rtol=1e-6, atol=1e-8), eachindex(want))
                        xf_test(XF_FRAMES, "$id/$el/$cn", ok)
                        for i in eachindex(want)
                            (isnan(got[i]) || isnan(want[i])) && continue
                            maxrel[] = max(maxrel[], abs(got[i] - want[i]) / max(abs(want[i]), 1e-8))
                        end
                    end
                end
            end
            for el in ("QM.perm", "QS.perm")
                got = res[el]; want = VECS[(id, el)]
                xf_test(XF_FRAMES, "$id/$el", length(got) == length(want) && all(i -> (isnan(got[i]) && isnan(want[i])) || isapprox(got[i], want[i]; rtol=1e-6, atol=1e-8), eachindex(want)))
            end
        end
    end
end
@info "runtests_permutest_ls_frames: largest relative gap to R over all cells" maxrel[]
