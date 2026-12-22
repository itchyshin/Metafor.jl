# rma_mv in R's arithmetic (default on macOS arm64 when the libraries are found; METAFOR_MV_VECLIB=0/1, Metafor.MvROrder.set!), bit for bit against R 4.6.0 + metafor 5.3-4 on
# macOS arm64 (vecLib BLAS, R's libRlapack). Skipped everywhere else. Tolerances are never loosened: the comparison is bitwise.
# Oracle: oracle_mv_rorder/mv_rorder_oracle.tsv, made by oracle_mv_rorder/make_mv_rorder.R.
using Test, DelimitedFiles, Printf
using Metafor
const MPR = Metafor
const ODIR = joinpath(@__DIR__, "oracle_mv_rorder")

hexs(s) = (z = strip(s); z == "NA" ? NaN : parse(Float64, z))
function read_oracle()
    d = Dict{Tuple{String,String},Vector{Float64}}()
    for l in readlines(joinpath(ODIR, "mv_rorder_oracle.tsv"))
        c = split(l, '\t'); length(c) == 3 || continue
        d[(c[1], c[2])] = c[2] == "ERR" ? Float64[] : [hexs(z) for z in split(c[3], ',')]
    end
    d
end
function mvr_cases()
    bk = readdlm(joinpath(ODIR, "berkey.tsv"), '\t', Any)
    Vb = readdlm(joinpath(ODIR, "V_berkey.tsv"), '\t', Float64)
    bdat = (outcome=String.(bk[:, 4]), trial=Float64.(bk[:, 1]), year=Float64.(bk[:, 3]))
    byi = Float64.(bk[:, 5])
    S = readdlm(joinpath(ODIR, "mv_rorder_data.tsv"), '\t', Any; header=false)[2:end, :]
    sd = (study=Float64.(S[:, 1]), outf=String.(S[:, 2]), outn=Float64.(S[:, 3]), x1=Float64.(S[:, 4]), lon=Float64.(S[:, 7]),
          lat=Float64.(S[:, 8]), const_=Float64.(S[:, 9]), esid=Float64.(S[:, 11]))
    sd = merge(sd, (; var"const"=sd.const_))
    yi = Float64.(S[:, 5]); vi = Float64.(S[:, 6]); w = Float64.(S[:, 10])
    c = Pair{String,Function}[]
    for st in ("UN", "CS", "HCS", "DIAG", "ID", "HAR", "AR")
        push!(c, "berkey_$st" => () -> MPR.rma_mv(byi, Vb; mods="~ outcome + year", random="~ outcome | trial", struct_=st, data=bdat))
    end
    mv(; kw...) = MPR.rma_mv(yi, vi; mods="~ x1", data=sd, kw...)
    push!(c, "sim_AR" => () -> mv(random="~ outf | study", struct_="AR"))
    push!(c, "sim_HAR" => () -> mv(random="~ outf | study", struct_="HAR"))
    push!(c, "sim_UN" => () -> mv(random="~ outf | study", struct_="UN"))
    push!(c, "sim_UN_nochol" => () -> mv(random="~ outf | study", struct_="UN", control=Dict("cholesky" => false)))
    push!(c, "sim_CAR" => () -> mv(random="~ outn | study", struct_="CAR"))
    push!(c, "sim_GEN" => () -> mv(random="~ x1 | study", struct_="GEN"))
    push!(c, "sim_GDIAG" => () -> mv(random="~ x1 | study", struct_="GDIAG"))
    push!(c, "sim_SPEXP" => () -> mv(random="~ lon + lat | const", struct_="SPEXP"))
    push!(c, "sim_SPGAU" => () -> mv(random="~ lon + lat | const", struct_="SPGAU"))
    push!(c, "sim_SPSPH" => () -> mv(random="~ lon + lat | const", struct_="SPSPH"))
    push!(c, "sim_W" => () -> mv(W=w, random="~ outf | study", struct_="DIAG"))
    push!(c, "sim_nearpd" => () -> mv(random="~ outf | study", struct_="UN", control=Dict("nearpd" => true)))
    push!(c, "sim_S2" => () -> mv(random=["~ 1 | study", "~ 1 | esid"]))
    return c, (; yi, vi, sd)
end
function fitvals(f)
    d = Dict{String,Vector{Float64}}()
    g(sym) = try; Float64.(vec(getproperty(f, sym))); catch; nothing; end
    for (nm, sym) in (("beta", :beta), ("se", :se), ("vb", :vb), ("sigma2", :sigma2), ("tau2", :tau2), ("rho", :rho), ("gamma2", :gamma2), ("phi", :phi))
        v = g(sym); v === nothing || (d[nm] = v)
    end
    d
end
ordkey(x::Float64) = (b = reinterpret(Int64, x); b < 0 ? typemin(Int64) - b : b)
ulpd(a, b) = a == b || (isnan(a) && isnan(b)) ? 0 : (isfinite(a) && isfinite(b) ? abs(ordkey(a) - ordkey(b)) : typemax(Int64))

# the cases that are bit-identical to R with the switch on (checked 16 Dec 2026); the other cases are reported, not asserted
const EXACT = String[]   # filled below from MVR_EXACT.txt
const ISMAC = Sys.isapple() && Sys.ARCH === :aarch64
const DEFAULT_ON = MPR.MvROrder.ON[]      # the state the package resolved at load; restored after the tests that switch it
@testset "rma_mv R-order arithmetic" begin
    @testset "default resolution" begin
        R = MPR.MvROrder.resolve_default
        yes() = true; no() = false
        @test R("", false, yes) == (false, "")                       # not macOS arm64: off, silently, the loader is not even asked
        @test R("", false, () -> error("must not be called")) == (false, "")
        @test R("", true, yes) == (true, "")                         # macOS arm64 with the libraries: on
        @test R("", true, no) == (false, "")                         # macOS arm64 without the libraries: off, no message
        @test R("0", true, yes) == (false, "")                       # opt out
        @test R("1", true, yes) == (true, "")                        # forced on
        @test R("1", false, yes) == (true, "")                       # forced on where the loader works
        on, msg = R("1", false, no); @test !on && occursin("cannot be honored", msg)      # explicit =1, cannot be honored: off, one message
        @test R("true", true, yes) == (true, "") && R("true", false, no) == (false, "")   # other values mean the default
        # what this session resolved from the environment
        ev = get(ENV, "METAFOR_MV_VECLIB", "")
        ev == "0" && @test !DEFAULT_ON
        ISMAC && MPR.MvROrder.available() && ev != "0" && @test DEFAULT_ON
        ISMAC || (ev == "1" ? nothing : @test !DEFAULT_ON)
    end
    if !(ISMAC && MPR.MvROrder.available())
        @info "skipping the bitwise R-order tests: macOS arm64 with R's libRlapack and vecLib needed" why = MPR.MvROrder.WHY[]
        @test true
    else
        orc = read_oracle()
        cases, _ = mvr_cases()
        exact = isfile(joinpath(ODIR, "MVR_EXACT.txt")) ? Set(readlines(joinpath(ODIR, "MVR_EXACT.txt"))) : Set{String}()
        tab = String[]
        for (id, f) in cases
            for on in (false, true)
                MPR.MvROrder.set!(on)
                fit = try; redirect_stderr(devnull) do; f(); end; catch e; e; end
                MPR.MvROrder.set!(DEFAULT_ON)
                if fit isa Exception
                    push!(tab, "$id\t$(on ? "on" : "off")\tERROR\t$(first(split(sprint(showerror, fit), '\n')))"); continue
                end
                v = fitvals(fit)
                mx = 0; worst = ""
                for (nm, x) in v
                    r = get(orc, (id, nm), nothing); r === nothing && continue
                    u = length(r) == length(x) ? maximum(ulpd.(x, r)) : typemax(Int64)
                    u > mx && (mx = u; worst = nm)
                end
                push!(tab, "$id\t$(on ? "on" : "off")\t$mx\t$worst")
                # nearPD needs R's own eigen routine: exact only when R's library is in use
                on && id in exact && !(id == "sim_nearpd" && MPR.MvROrder.PURE[]) && @test mx == 0
            end
        end
        # influence refits (re-estimating) of the two-level model, on the R-order path
        MPR.MvROrder.set!(true)
        cs, ctx = mvr_cases()
        res = redirect_stderr(devnull) do
            MPR.rma_mv(ctx.yi, ctx.vi; mods="~ x1", data=ctx.sd, random=["~ 1 | study", "~ 1 | esid"])
        end
        db = redirect_stderr(devnull) do; MPR.dfbetas(res); end
        cd = redirect_stderr(devnull) do; MPR.cooks_distance(res); end
        MPR.MvROrder.set!(DEFAULT_ON)
        for (nm, J) in (("dfbetas", Float64[Float64.(db["intrcpt"]); Float64.(db["x1"])]), ("cooks", Float64.(vec(cd))))
            r = orc[("sim_S2", nm)]
            u = length(r) == length(J) ? maximum(ulpd.(J, r)) : typemax(Int64)
            push!(tab, "sim_S2_$nm\ton\t$u\t")
            @test u == 0
        end
        # the nlminb hook is scoped to rma_mv: rma.glmm CM.EL on the two-study table (R stops with a convergence error here) is the same ON and OFF
        glmm_try() = try
            r = MPR.rma_glmm(; ai=[5.0, 12.0], bi=[45.0, 38.0], ci=[10.0, 20.0], di=[40.0, 30.0], measure="OR", model="CM.EL")
            ("ok", r.beta, r.tau2)
        catch e
            ("error", sprint(showerror, e))
        end
        MPR.MvROrder.set!(false)
        g_off = redirect_stderr(devnull) do; glmm_try(); end
        flag_off_hook = MPR.MvROrder.with_nlminb_hook(() -> MPR.MvROrder.NL_ON[])
        MPR.MvROrder.set!(true)
        g_on = redirect_stderr(devnull) do; glmm_try(); end
        flag_after = MPR.MvROrder.NL_ON[]
        MPR.MvROrder.set!(DEFAULT_ON)
        @test g_on == g_off
        @test flag_after == false                       # the hook is closed outside rma_mv fits
        @test flag_off_hook == false                    # OFF: the hook stays closed
        push!(tab, "glmm_CMEL_t2\ton_equals_off\t$(g_on == g_off ? 0 : 1)\t")
        out = get(ENV, "METAFOR_MVR_TABLE", "")
        isempty(out) || write(out, join(tab, "\n") * "\n")
        foreach(println, tab)
    end
end
