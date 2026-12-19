# anova() with more than two models. R's anova.rma(object, object2, btt, X, att, Z, rhs, adjust, digits, refit = FALSE, ...) binds further models given by
# position to btt, X, att, Z, rhs, adjust, digits and refit. With two models R does not use btt, X and rhs, so anova(m1, m2, m3) is the comparison of m1 and m2;
# att and Z stop unless the first model is a location-scale model; a model that lands on adjust, digits or (where R evaluates it) refit stops with R's text.
# The port had no method for three or more positional arguments (MethodError), and its two-model methods swallowed att, Z and adjust given by name.
#
# Oracle: oracle_anova_more_models/oracle.json, made by oracle_anova_more_models/make_oracle.R (live R 4.6.0 + metafor 5.3-4, BCG log risk ratios; 55 cases).
# The test runs R live (Rscript with R_LIBS_SITE= and R_LIBS=$METAFOR_R_LIBS, default /Users/z3437171/metafor-work/Rlib-5.3-4) and compares with that output;
# without R it uses the stored file. Numbers: rtol 1e-8 (plus atol 1e-10); integers, error and warning texts and printed lines exact.
using Test, Logging, JSON
isdefined(Main, :Metafor) || @eval using Metafor
const MP = Main.Metafor
const ODIR = joinpath(@__DIR__, "oracle_anova_more_models")
function live_oracle()
    libs = get(ENV, "METAFOR_R_LIBS", "/Users/z3437171/metafor-work/Rlib-5.3-4")
    rs = Sys.which("Rscript")
    (rs === nothing || !isdir(libs)) && return nothing
    out = tempname() * ".json"
    cmd = addenv(Cmd(`$rs make_oracle.R $out`; dir=ODIR), "R_LIBS_SITE" => "", "R_LIBS" => libs)
    ok = try; success(pipeline(cmd; stdout=devnull, stderr=devnull)); catch; false; end
    ok && isfile(out) ? out : nothing
end
const LIVE = live_oracle()
const O = JSON.parsefile(LIVE === nothing ? joinpath(ODIR, "oracle.json") : LIVE)
struct Collect <: AbstractLogger; w::Vector{String}; end
Logging.min_enabled_level(::Collect) = Logging.Warn; Logging.shouldlog(::Collect, a...) = true
Logging.handle_message(l::Collect, level, msg, a...; k...) = (level == Logging.Warn && push!(l.w, string(msg)); nothing)
errtxt(e) = e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e)
collapse(s) = strip(replace(String(s), r"\s+" => " "))
tokval(z) = z === nothing ? NaN : z isa AbstractString ? (z in ("NA", "NaN") ? NaN : z == "Inf" ? Inf : z == "-Inf" ? -Inf : error("token $z")) : Float64(z)
numv(v) = Float64[tokval(z) for z in (v isa AbstractVector ? v : [v])]
flat(v) = v === nothing ? Float64[] : v === missing ? [NaN] : v isa Number ? [float(v)] : v isa Tuple ? Float64[z === missing ? NaN : float(z) for z in v] : Float64[z === missing || z === nothing ? NaN : float(z) for z in vec(collect(v))]
same(g, w) = length(g) == length(w) && all(i -> (isnan(g[i]) && isnan(w[i])) || abs(g[i] - w[i]) <= 1e-10 + 1e-8 * abs(w[i]), eachindex(w))
const D = O["data"]; yi = Float64.(D["yi"]); vi = Float64.(D["vi"]); const bdat = (yi=yi, vi=vi, ablat=Float64.(D["ablat"]), year=Float64.(D["year"]), trial=Int.(D["trial"]))
function fit(name)
    m = match(r"^(ML|REML|FE|DL|V|LR|L)(\d)$", name); k = m[1]; j = parse(Int, m[2]); mods = ("", "~ ablat", "~ ablat + year")[j+1]
    k == "V" && return j == 0 ? MP.rma_mv(yi, vi; data=bdat, random=["~ 1 | trial"], method="ML") : MP.rma_mv(yi, vi; data=bdat, mods=mods, random=["~ 1 | trial"], method="ML")
    k == "L" && return MP.rma_uni(yi, vi; scale=("~ 1", "~ ablat", "~ ablat + year")[j+1], data=bdat, method="ML")
    k == "LR" && return j == 0 ? MP.rma_uni(yi, vi; scale="~ 1", data=bdat, method="REML") : MP.rma_uni(yi, vi; mods=mods, scale="~ 1", data=bdat, method="REML")
    j == 0 ? MP.rma_uni(yi, vi; method=k) : MP.rma_uni(yi, vi; mods=mods, data=bdat, method=k)
end
const MX = Dict{String,Any}(); M(n) = get!(() -> with_logger(() -> fit(n), NullLogger()), MX, n)
val(s) = !startswith(s, "#") ? M(s) : s == "#TRUE" ? true : s == "#FALSE" ? false : startswith(s, "#num:") ? parse(Float64, s[6:end]) : String(s[6:end])
function call(c)
    kw = Dict{Symbol,Any}(); ex = get(c, "extra", nothing)
    ex === nothing || for (k, v) in ex; kw[Symbol(k)] = v isa AbstractString && k != "test" ? val(v) : v; end
    MP.anova((val(n) for n in c["models"])...; kw...)
end
MP._RWIDTH[] = 200       # the oracle prints with options(width = 200)
@testset "anova of more than two models (live R: $(LIVE !== nothing))" begin
    @test length(O["cases"]) == 55
    for c in O["cases"]
        @testset "$(c["id"])" begin
            lg = Collect(String[])
            r = try (with_logger(() -> call(c), lg), nothing) catch ex; (nothing, errtxt(ex)) end
            if get(c, "error", nothing) !== nothing
                @test r[2] !== nothing && collapse(r[2]) == collapse(c["error"])
                continue
            end
            @test r[2] === nothing
            r[2] === nothing || continue
            @test sort(collapse.(lg.w)) == sort(collapse.(String.(c["warnings"])))
            a = r[1]
            if c["group"] == "J"
                got = String.(rstrip.(split(sprint(show, MIME("text/plain"), a), '\n'))); want = String.(c["lines"])
                while !isempty(got) && isempty(got[end]); pop!(got); end
                while !isempty(want) && isempty(want[end]); pop!(want); end
                @test got == want
                continue
            end
            res = c["res"]
            @test String(a.type) == res["type"]
            if res["type"] == "LRT"
                @test String(a.method) == res["method"]
                for k in ("fit.stats.f", "fit.stats.r", "parms.f", "parms.r", "LRT", "pval", "QE.f", "QE.r", "tau2.f", "tau2.r", "R2")
                    @test same(flat(getproperty(a, Symbol(replace(k, "." => "_")))), numv(res[k]))
                end
            else
                @test String(a.test) == res["test"]
                for k in ("QM", "QMdf", "QMp", "btt", "m"); @test same(flat(getproperty(a, Symbol(k))), numv(res[k])); end
            end
            haskey(c, "digits") && c["digits"] !== nothing && @test same(Float64[v for v in values(a.digits)], numv(c["digits"]))
        end
    end
end
MP._RWIDTH[] = 80
