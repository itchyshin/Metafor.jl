# rma.ls (location-scale models of rma_uni, log link) in R's order of arithmetic: default on macOS arm64 when vecLib and R's libRlapack are
# found (METAFOR_LS_VECLIB=0 opts out, =1 forces; Metafor.ls_rorder!(true/false) in a session). Off elsewhere; the default arithmetic is unchanged there.
#
# Bit for bit against R 4.6.0 + metafor 5.3-4 on macOS arm64 (vecLib BLAS, R's libRlapack), skipped elsewhere. Tolerances are never loosened: the
# traced quantities are compared bitwise, the fit-level numbers at the lane tolerance (1e-8 + 1e-6 |R|).
# Oracle: oracle_ls_rorder/ls_rorder_oracle.tsv, made by oracle_ls_rorder/make_ls_rorder.R from oracle_ls_rorder/ls_rorder_models.json (38 models:
# 23 rma.ls fits of the fits / objects / predconf lanes, 7 more on dat.bcg with measure RR, 8 small-k fits). The test runs R live (Rscript with
# R_LIBS_SITE= and R_LIBS=$METAFOR_R_LIBS, default /Users/z3437171/metafor-work/Rlib-5.3-4) and compares with the stored file; without R it uses the stored file.
using Test, JSON, Logging
isdefined(Main, :Metafor) || @eval using Metafor      # a runner may include src/Metafor.jl into Main first
const MP = Main.Metafor
const ODIR = joinpath(@__DIR__, "oracle_ls_rorder")
const ARM_MAC = Sys.isapple() && Sys.ARCH === :aarch64

# ---- oracle (live R when available, else the stored file)
function read_oracle(path)
    T = Dict{Tuple{String,String},Vector{Float64}}(); models = String[]
    for (i, l) in enumerate(eachline(path))
        i == 1 && continue
        m, it, _, v = split(l, '\t')
        push!(get!(T, (String(m), String(it)), Float64[]), v == "NA" ? NaN : parse(Float64, v))
        (isempty(models) || models[end] != m) && push!(models, String(m))
    end
    T, models
end
function live_oracle()
    libs = get(ENV, "METAFOR_R_LIBS", "/Users/z3437171/metafor-work/Rlib-5.3-4")
    rs = Sys.which("Rscript")
    (rs === nothing || !isdir(libs)) && return nothing
    out = tempname() * ".tsv"
    cmd = addenv(Cmd(`$rs make_ls_rorder.R ls_rorder_models.json $out`; dir=ODIR), "R_LIBS_SITE" => "", "R_LIBS" => libs, "METAFOR_R_LIBS" => libs)
    ok = try; success(pipeline(cmd; stdout=devnull, stderr=devnull)); catch; false; end
    ok && isfile(out) ? out : nothing
end
const STORED = joinpath(ODIR, "ls_rorder_oracle.tsv")
const LIVE = live_oracle()
LIVE === nothing && @info "runtests_ls_rorder: Rscript or the R library with metafor 5.3-4 not found; using the stored oracle"
const T, MODELS = read_oracle(LIVE === nothing ? STORED : LIVE)
const SPEC = Dict(String(m["id"]) => m for m in JSON.parsefile(joinpath(ODIR, "ls_rorder_models.json")))
const IDS = [m for m in MODELS if haskey(T, (m, "trace"))]            # the models R fitted and traced (37 of 38; S12_ww does not converge in R)

ulps(a, b) = a == b || (isnan(a) && isnan(b)) ? 0.0 : (isfinite(a) && isfinite(b) ? abs(a - b) / eps(max(abs(a), abs(b))) : Inf)
sameall(a, b) = length(a) == length(b) && all(i -> ulps(a[i], b[i]) == 0, eachindex(a))
quiet(f) = with_logger(f, NullLogger())

@testset "ls_rorder: default resolution (all platforms)" begin
    L = MP.LsROrder
    ok() = true; bad() = false
    @test L.resolve_default("0", true, ok) == (false, "")
    @test L.resolve_default("", true, ok) == (true, "")
    @test L.resolve_default("", true, bad) == (false, "")            # libraries missing: silently off
    @test L.resolve_default("", false, ok) == (false, "")            # Linux, Windows, Intel Mac: off
    @test L.resolve_default("1", false, ok)[1] == true
    r = L.resolve_default("1", false, bad)                            # forced but not possible: off with one message
    @test r[1] == false && occursin("METAFOR_LS_VECLIB=1 cannot be honored", r[2])
    @test L.resolve_default("2", true, ok) == (true, "")             # any other value: the default
    @test L._platform_ok() == ARM_MAC
    ARM_MAC || @test L.ON[] == false
    # the opt-out reaches the fit path: with the switch off the R-order objective is not used
    ARM_MAC && MP.MvROrder.available() && get(ENV, "METAFOR_LS_VECLIB", "") != "0" && @test L.ON[] == true
end

if ARM_MAC && MP.MvROrder.available()
    @testset "ls_rorder: allocator alignment of LINPACK's work matrices" begin
        # R: a double matrix of more than 128 bytes is 16-byte aligned (malloc); one of 128 bytes or less sits 8 mod 16 in R's small-vector pool
        for (n, off) in ((4, 8), (16, 8), (17, 0), (26, 0), (60, 0))
            M = rand(n, 1); B = MP._lsr_amat(M)
            @test B == M
            @test Int(UInt(pointer(B)) % 16) == off
        end
    end

    @testset "ls_rorder: canary (stored R values, 8 x 2 and 13 x 2 models)" begin
        # S8_dd needs 8 mod 16 alignment, L_m_re (k = 13, 16-byte) needs 0 mod 16: if vecLib or the emulation changes, one of them stops being bit-exact
        for id in ("S8_dd", "L_m_re")
            yi = T[(id, "yi")]; vi = T[(id, "vi")]; k, p, q, reml = Int.(T[(id, "dims")])
            X = reshape(T[(id, "X")], k, p); Z = reshape(T[(id, "Z")], k, q)
            pts = reshape(T[(id, "pts")], 11, q)
            got = [MP._ll_rma_ls_sel(pts[i, :], yi, vi, X, Z, reml == 1, true, 0.0, Inf) for i in 1:11]
            @test sameall(got, T[(id, "pts.ll")])
        end
    end

    @testset "ls_rorder: bit for bit against R (objective, start chain, every nlminb evaluation, optimum, Hessian)" begin
        for id in IDS
            @testset "$id" begin
                yi = T[(id, "yi")]; vi = T[(id, "vi")]; k, p, q, reml = Int.(T[(id, "dims")]); reml = reml == 1
                X = reshape(T[(id, "X")], k, p); Z = reshape(T[(id, "Z")], k, q)
                pts = reshape(T[(id, "pts")], 11, q)
                negll(a) = MP._ll_rma_ls_sel(a, yi, vi, X, Z, reml, true, 0.0, Inf)
                @test sameall([negll(pts[i, :]) for i in 1:11], T[(id, "pts.ll")])
                # start chain
                r, se, t2 = MP._lsr_he_rstandard(yi, vi, X)
                @test sameall([t2], T[(id, "he.tau2")]); @test sameall(r, T[(id, "resid")]); @test sameall(se, T[(id, "se")])
                a0 = MP._lsr_alpha_init(yi, vi, X, Z)
                @test sameall(a0, T[(id, "alpha.init")])
                # nlminb from R's start, every evaluation (the call rma_uni makes: the same objective, the same hook)
                tr = T[(id, "trace")]; td = Int.(T[(id, "trace.dim")]); tr = reshape(tr, td[2], td[1])    # (q + 1) x n evaluations
                LOG = Vector{Vector{Float64}}()
                obj(a) = (v = negll(a); push!(LOG, vcat(a, v)); v)
                res = MP._lsr_with_nlminb() do
                    MP._nlminb_fit(obj, T[(id, "alpha.init")], Pair{String,Float64}[]; check=false)
                end
                @test length(LOG) == size(tr, 2)
                @test length(LOG) == size(tr, 2) && all(i -> sameall(LOG[i], tr[:, i]), 1:size(tr, 2))
                @test sameall(collect(res.par), T[(id, "opt.par")])
                H = MP.numderiv_hessian(negll, collect(Float64, T[(id, "opt.par")]); method_args=MP.numderiv_ctrl(nothing, 8))
                @test sameall(vec(H), T[(id, "H")])
            end
        end
    end
end

# ---- the fits themselves (rma_uni with scale =), at the lane tolerance
tocol(v0) = (v = [(x isa AbstractString && x == "NA") ? nothing : x for x in v0]; nn = [x for x in v if x !== nothing];
            !isempty(nn) && all(x -> x isa AbstractString, nn) ? Union{Missing,String}[x === nothing ? missing : String(x) for x in v] :
            Union{Missing,Float64}[x === nothing ? missing : Float64(x) for x in v])
function fit_model(id)
    m = SPEC[id]; d = m["data"]
    nt = NamedTuple{Tuple(Symbol.(collect(keys(d))))}(Tuple(tocol(v) for v in values(d)))
    kw = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in m["args"] if k != "ds")
    quiet(() -> MP.rma_uni(nt.yi, nt.vi; data=nt, kw...))
end
fl(x) = (ismissing(x) || x === nothing) ? NaN : Float64(x)
function fitq(f)
    t = f.tau2 isa Number ? fill(Float64(f.tau2), f.k) : Float64.(f.tau2)
    Dict("fit.beta" => Float64.(f.beta), "fit.alpha" => Float64.(f.alpha), "fit.vb" => Float64.(vec(f.vb)), "fit.va" => Float64.(vec(f.va)),
         "fit.tau2" => t, "fit.QS" => [fl(f.QS)], "fit.QM" => [fl(f.QM)])
end
withintol(a, b) = length(a) == length(b) && all(i -> (isnan(a[i]) && isnan(b[i])) || abs(a[i] - b[i]) <= 1e-8 + 1e-6 * abs(b[i]), eachindex(a))

if ARM_MAC && MP.MvROrder.available()
    @testset "ls_rorder: fits against R at the lane tolerance (macOS arm64)" begin
        nbit = Dict{String,Int}(); ntot = Ref(0)
        for id in MODELS
            @testset "$id" begin
                if haskey(T, (id, "ERR"))
                    @test_throws Exception fit_model(id)          # R stops with an error; so does the port (same error class)
                else
                    f = fit_model(id); q = fitq(f)
                    for (nm, v) in q
                        @test withintol(v, T[(id, nm)])
                    end
                    ntot[] += 1; for nm in keys(q); nbit[nm] = get(nbit, nm, 0) + sameall(q[nm], T[(id, nm)]); end
                end
            end
        end
        @info "ls_rorder: fits bit-identical to R, of $(ntot[]): " * join(["$(split(nm, '.')[2]) $(nbit[nm])" for nm in sort(collect(keys(nbit)))], ", ")
    end

    # Profile-likelihood CIs of the scale coefficients refit the model at every point of a root search whose path is chaotic in the last bits.
    # With R's order of arithmetic (and R's own qchisq value) the search follows R's path: the bound R cannot obtain is NaN here too.
    # Expected values: R 5.3-4 confint() on the same data, printed with 17 digits (17 Dec 2026).
    @testset "ls_rorder: scale CIs by refit follow R's root search (NaN where R cannot obtain a bound)" begin
        was = MP.LsROrder.ON[]; MP.ls_rorder!(true)
        try
            ci(x) = quiet_ci(x)
            quiet_ci(x) = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do; MP.confint(x); end
            d = (yi=[0.3, 0.5, -0.1], vi=[0.04, 0.09, 0.05], x=[1.0, 2.0, 4.0], z=[0.2, 0.7, 0.4])
            g = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do; MP.rma_uni(d.yi, d.vi; data=d, method="REML", mods="~ x", scale="~ z"); end
            c = ci(g)
            @test getproperty(c, Symbol("1")).random[1, 2] == -130.69243029522238 && getproperty(c, Symbol("1")).random[1, 3] == 159.73519258304958
            @test isnan(getproperty(c, Symbol("2")).random[1, 2]) && getproperty(c, Symbol("2")).random[1, 3] == 1675.0159735922507
            bcg = JSON.parsefile(joinpath(@__DIR__, "oracle_ls_rorder", "bcg_ls2.json"))
            nb = (yi=Float64.(bcg["yi"]), vi=Float64.(bcg["vi"]), ablat=Float64.(bcg["ablat"]), year=Float64.(bcg["year"]))
            f = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do; MP.rma_uni(nb.yi, nb.vi; data=nb, method="REML", mods="~ ablat + year", scale="~ ablat + year"); end
            c = ci(f)
            @test isnan(getproperty(c, Symbol("1")).random[1, 2]) && isnan(getproperty(c, Symbol("1")).random[1, 3])
            @test isnan(getproperty(c, Symbol("2")).random[1, 2]) && getproperty(c, Symbol("2")).random[1, 3] == 0.45453952341900239
            @test getproperty(c, Symbol("3")).random[1, 2] == -0.15363408920121963 && getproperty(c, Symbol("3")).random[1, 3] == 0.81262011106392784
        finally
            MP.ls_rorder!(was)
        end
    end

    @testset "ls_rorder: default arithmetic unchanged when switched off (golden values of the arithmetic of 16 Dec 2026, macOS arm64)" begin
        gold = Dict{Tuple{String,String},Vector{Float64}}()
        for (i, l) in enumerate(eachline(joinpath(ODIR, "ls_rorder_base_golden.tsv")))
            i == 1 && continue
            m, it, _, v = split(l, '\t'); push!(get!(gold, (String(m), String(it)), Float64[]), parse(Float64, v))
        end
        was = MP.LsROrder.ON[]
        MP.ls_rorder!(false)
        try
            for id in sort(unique(first.(keys(gold))))
                q = fitq(fit_model(id))
                for nm in ("fit.beta", "fit.alpha", "fit.vb", "fit.va")
                    @test sameall(q[nm], gold[(id, nm)])
                end
            end
        finally
            MP.ls_rorder!(was)
        end
    end
else
    @testset "ls_rorder: off here; sanity check of a default-arithmetic fit" begin
        @test MP.LsROrder.ON[] == false
        id = "L_re"; f = fit_model(id); q = fitq(f)
        @test isapprox(q["fit.alpha"], T[(id, "fit.alpha")]; rtol=1e-3, atol=1e-3)
    end
end
println("VERIFY_LS_RORDER_DONE")
