# Cross-language misuse check: Julia port vs R metafor 5.3-4 errors and warnings.
#
# Each case is a common mistake (wrong measure, missing vi, negative variances, mismatched lengths,
# NA handling, non-positive-definite V, too few studies, invalid method/test, ...). R's condition was
# recorded by metafor-py tests/crosslang/errors_cases.R (oracle: errors_r_oracle.jl, generated). A case
# passes when the Julia call throws (R error) or emits an @warn (R warning) whose text matches the
# case's meaning keys (regexes; all must match, case-insensitive). Exact wording is not required.
#
# Simulated toy data only (the same vectors as in errors_cases.R). NA is NaN / `missing`.
#
# Run:  julia --project=. test/crosslang/runtests_errors.jl            (Test summary)
#       julia --project=. test/crosslang/runtests_errors.jl --dump F   (also write a TSV of results)

using Test, Logging, LinearAlgebra
using Metafor
const MF = Metafor

include(joinpath(@__DIR__, "errors_r_oracle.jl"))

ai = [5, 8, 3, 12, 7, 9.0]; bi = [45, 42, 47, 38, 43, 41.0]
ci = [10, 12, 6, 15, 11, 14.0]; di = [40, 38, 44, 35, 39, 36.0]
m1 = [10.2, 11.5, 9.8, 12.1, 10.9, 11.0]; m2 = [9.1, 10.2, 9.5, 10.8, 10.1, 9.9]
sd1 = [2.1, 2.5, 1.9, 2.8, 2.2, 2.4]; sd2 = [2.0, 2.3, 2.1, 2.6, 2.0, 2.2]
n1 = [20, 25, 18, 30, 22, 24.0]; n2 = [21, 24, 19, 28, 23, 25.0]
ri = [0.2, 0.35, 0.1, 0.45, 0.3, 0.25]; ni = [30, 45, 25, 60, 40, 35.0]
xi = [3, 5, 2, 8, 4, 6.0]
x1 = [3, 5, 2, 8, 4, 6.0]; t1 = [100, 120, 90, 150, 110, 130.0]
x2 = [5, 7, 4, 9, 6, 8.0]; t2 = [100, 110, 95, 140, 105, 125.0]
yi = [0.12, 0.35, -0.05, 0.41, 0.22, 0.18]; vi = [0.02, 0.03, 0.025, 0.04, 0.015, 0.035]
x = [1, 2, 3, 4, 5, 6.0]; study = [1, 1, 2, 2, 3, 3.0]; esid = [1, 2, 3, 4, 5, 6.0]
cl3 = [1, 1, 1, 2, 2, 2.0]

"R's c(new, v[-1])"
first_(v, new) = (w = collect(Float64, v); w[1] = new; w)

D = (yi = yi, vi = vi, x = x, study = study, esid = esid)
Dna = merge(D, (study = first_(study, NaN),))
Vbad = Matrix(Diagonal(vi)); Vbad[1, 2] = Vbad[2, 1] = 1.0
Vasym = Matrix(Diagonal(vi)); Vasym[1, 2] = 0.01
RS = ["~ 1 | study"]

const FITS = Dict{String,Any}()
function fit(name)
    get!(FITS, name) do
        with_logger(NullLogger()) do
            name == "fit0"  ? MF.rma(yi, vi) :
            name == "fit1"  ? MF.rma(yi, vi; mods = "~ x", data = D) :
            name == "fitEE" ? MF.rma(yi, vi; method = "EE") :
            name == "fitls" ? MF.rma(yi, vi; scale = "~ x", data = D) :
            name == "mv0"   ? MF.rma_mv(yi, vi; random = RS, data = D) :
            name == "mv1"   ? MF.rma_mv(yi, vi; mods = "~ x", random = RS, data = D) :
            name == "mvfix" ? MF.rma_mv(yi, vi; random = RS, data = D, sigma2 = 0.01) :
            name == "mvEE"  ? MF.rma_mv(yi, vi; data = D) : error("no fit $name")
        end
    end
end

E = MF.escalc
const CASES = Dict{String,Function}(
    # ---- escalc ----
    "E01" => () -> E("XYZ"; ai = ai, bi = bi, ci = ci, di = di),
    "E02" => () -> E(; ai = ai, bi = bi, ci = ci, di = di),
    "E03" => () -> E("OR"; ai = ai, bi = bi, ci = ci),
    "E04" => () -> E("OR"; ai = ai, bi = bi[2:end], ci = ci, di = di),
    "E05" => () -> E("OR"; ai = first_(ai, -1), bi = bi, ci = ci, di = di),
    "E06" => () -> E("SMD"; m1i = m1, m2i = m2, sd1i = first_(sd1, -1), sd2i = sd2, n1i = n1, n2i = n2),
    "E07" => () -> E("SMD"; m1i = m1, m2i = m2, sd1i = sd1, sd2i = sd2, n1i = first_(n1, -5), n2i = n2),
    "E08" => () -> E("COR"; ri = first_(ri, 1.2), ni = ni),
    "E09" => () -> E("COR"; ri = ri, ni = first_(ni, -3)),
    "E10" => () -> E("PR"; xi = first_(xi, 40), ni = ni),
    "E11" => () -> E("PR"; xi = xi),
    "E12" => () -> E("IRR"; x1i = x1, x2i = x2, t1i = first_(t1, -100), t2i = t2),
    "E13" => () -> E("OR"; ai = ai, bi = bi, ci = ci, di = di, to = "foo"),
    "E14" => () -> E("SMD"; m1i = m1, m2i = m2, sd1i = sd1, sd2i = sd2, n1i = n1, n2i = n2, vtype = "XYZ"),
    "E17" => () -> E("UCOR"; ri = ri, ni = first_(ni, 4)),
    "E18" => () -> E("OR"; ai = ai, bi = bi, ci = ci, di = di, n1i = fill(10.0, 6)),
    "E19" => () -> E("PR"; xi = xi, mi = ni .- xi, ni = ni .+ 1),
    "E20" => () -> E("MN"; mi = m1, sdi = sd1, ni = first_(ni, 0)),
    "E21" => () -> E("MN"; mi = m1, sdi = first_(sd1, -1), ni = ni),
    "E22" => () -> E(1; ai = ai, bi = bi, ci = ci, di = di),
    "E23" => () -> E("OR"; ai = ai, bi = bi, ci = ci, di = di, drop00 = "x"),
    "E24" => () -> E("OR"; ai = ai, bi = bi, ci = ci, di = di, var_names = ["a"]),
    "E25" => () -> E("ROM"; m1i = first_(m1, -10.2), m2i = m2, sd1i = sd1, sd2i = sd2, n1i = n1, n2i = n2),
    "E26" => () -> E("ZCOR"; ri = first_(ri, -1.5), ni = ni),
    "E27" => () -> E("SMD"; m1i = m1, m2i = m2, sd1i = sd1, sd2i = sd2, n1i = n1, n2i = n2, correct = "yes"),
    "E28" => () -> E("PR"; xi = first_(xi, -1), ni = ni),
    "E29" => () -> E("RR"; ai = ai, bi = bi, ci = ci, di = di, vtype = "UB"),
    "E30" => () -> E("MD"; m1i = m1, m2i = m2, sd1i = sd1, sd2i = sd2, n1i = n1),
    "E31" => () -> E(; yi = yi),
    "E32" => () -> E("COR"; ri = ri, ni = ni, vtype = "XYZ"),
    # ---- rma.uni ----
    "R01" => () -> MF.rma(yi),
    "R02" => () -> MF.rma(yi, vi[2:end]),
    "R03" => () -> MF.rma(yi, first_(vi, -0.01)),
    "R04" => () -> MF.rma(yi, vi; method = "XYZ"),
    "R05" => () -> MF.rma(yi, vi; test = "xyz"),
    "R07" => () -> MF.rma(first_(yi, NaN), vi),
    "R08" => () -> MF.rma(first_(yi, NaN), vi; na_action = "na.fail"),
    "R09" => () -> MF.rma(yi, vi; mods = hcat(x, 2 .* x)),
    "R10" => () -> MF.rma(yi[1:3], vi[1:3]; mods = hcat(x[1:3], [3, 1, 7.0], [2, 9, 4.0])),
    "R12" => () -> MF.rma(yi, vi; weights = [-1, 1, 1, 1, 1, 1.0]),
    "R13" => () -> MF.rma(yi, vi; weights = ones(5)),
    "R14" => () -> MF.rma(yi, vi; mods = "~ x", data = D, btt = 5),
    "R15" => () -> MF.rma(yi, vi; foo = 1),
    "R16" => () -> MF.rma(yi, vi; measure = "XYZ"),
    "R17" => () -> MF.rma(yi, vi; subset = [true, false]),
    "R18" => () -> MF.rma(fill(NaN, 6), vi),
    "R19" => () -> MF.rma(yi, vi; scale = "~ x", data = D, method = "DL"),
    "R20" => () -> MF.rma(yi, vi; slab = ["a", "b"]),
    "R21" => () -> MF.rma(yi, vi; slab = [missing, "b", "c", "d", "e", "f"]),
    "R22" => () -> MF.rma(["a", "b", "c", "d", "e", "f"], vi),
    "R23" => () -> MF.rma(yi, vi; mods = first_(x, NaN)),
    "R24" => () -> MF.rma(yi, first_(vi, 0); method = "DL"),
    "R25" => () -> MF.rma(yi, vi; tau2 = [0.1, 0.2]),
    "R26" => () -> MF.rma(yi, vi; att = 2),
    "R27" => () -> MF.rma(yi, vi; intercept = false),
    "R28" => () -> MF.rma(yi, vcat(1e-9, vi[2:end] .* 100)),
    "R29" => () -> MF.rma(vcat(yi[1:5], Inf), vi),
    "R30" => () -> MF.rma(yi, vi; method = "GENQ"),
    "R31" => () -> MF.rma(yi[1:2], vi[1:2]; method = "REML", test = "t", mods = reshape([1.0, 2.0], 2, 1)),
    "R33" => () -> MF.rma(yi[1:1], vi[1:1]; test = "t"),
    # ---- rma.mv ----
    "M01" => () -> MF.rma_mv(yi, nothing),
    "M02" => () -> MF.rma_mv(yi, Vbad),
    "M03" => () -> MF.rma_mv(yi, Matrix(Diagonal(vi))[1:5, 1:5]),
    "M04" => () -> MF.rma_mv(yi, vi; random = ["~ factor(esid) | study"], struct_ = "XYZ", data = D),
    "M05" => () -> MF.rma_mv(yi, vi; method = "DL"),
    "M06" => () -> MF.rma_mv(yi, vi; random = RS, test = "xyz", data = D),
    "M08" => () -> MF.rma_mv(first_(yi, NaN), vi; random = RS, data = D),
    "M09" => () -> MF.rma_mv(yi, Vasym),
    "M10" => () -> MF.rma_mv(yi, reshape(collect(1.0:12.0), 6, 2)),
    "M11" => () -> MF.rma_mv(yi, vi; mods = hcat(x, 2 .* x), random = RS, data = D),
    "M12" => () -> MF.rma_mv(yi, vi; random = RS, data = D, foo = 1),
    "M13" => () -> MF.rma_mv(yi, vi; random = RS, data = D, sigma2 = -1),
    "M14" => () -> MF.rma_mv(yi, vi; random = RS, data = D, sigma2 = [0.1, 0.2]),
    "M15" => () -> MF.rma_mv(yi, vi; random = RS, data = D, method = "EE"),
    "M16" => () -> MF.rma_mv(yi, first_(vi, -0.01); random = RS, data = D),
    "M17" => () -> MF.rma_mv(yi, vi; random = RS, data = Dna),
    "M18" => () -> MF.rma_mv(yi, vi; random = RS, data = D, test = "knha"),
    "M19" => () -> MF.rma_mv(yi, vi; random = RS, data = D, struct_ = "UN"),
    "M20" => () -> MF.rma_mv(yi, vi; random = RS, data = D, intercept = false),
    # ---- predict ----
    "P01" => () -> MF.predict(fit("fit0"); newmods = 1),
    "P03" => () -> MF.predict(fit("fit1"); newmods = "a"),
    "P04" => () -> MF.predict(fit("fit0"); adjust = "yes"),
    "P05" => () -> MF.predict(fit("fit0"); prob = 0.5, adjust = true),
    "P06" => () -> MF.predict(fit("mv0"); newmods = 1),
    "P08" => () -> MF.predict(fit("fit0"); transf = exp, targs = (a = 1,)),
    "P09" => () -> MF.predict(fit("fit0"); hetvar = "a"),
    # ---- confint ----
    "C01" => () -> MF.confint(fit("fitEE")),
    "C02" => () -> MF.confint(fit("fit0"); type = "xyz"),
    "C03" => () -> MF.confint(fit("fit0"); fixed = false, random = false),
    "C04" => () -> MF.confint(MF.rma(yi, first_(vi, 0))),
    "C05" => () -> MF.confint(fit("mv0"); sigma2 = 2),
    "C06" => () -> MF.confint(fit("mv0"); tau2 = 1),
    "C07" => () -> MF.confint(fit("mv0"); sigma2 = 1, tau2 = 1),
    "C08" => () -> MF.confint(fit("mvfix"); sigma2 = 1),
    "C09" => () -> MF.confint(fit("mvEE")),
    "C10" => () -> MF.confint(fit("fit0"); level = 150),
    # ---- influence ----
    "I01" => () -> MF.influence(MF.rma(yi[1:1], vi[1:1])),
    "I02" => () -> MF.influence(fit("fitls")),
    "I03" => () -> MF.influence(fit("mv0")),
    # ---- forest ----
    "F01" => () -> MF.forest(fit("fit0"); xlim = 1),
    "F02" => () -> MF.forest(fit("fit0"); alim = 1),
    "F03" => () -> MF.forest(fit("fit0"); ilab = [1, 2, 3.0]),
    "F04" => () -> MF.forest(fit("fit0"); slab = ["a", "b", "c"]),
    "F05" => () -> MF.forest(fit("fit0"); colout = ["red", "blue"]),
    "F06" => () -> MF.forest(fit("fit0"); shade = "xyz"),
    "F07" => () -> MF.forest(fit("fit0"); transf = exp, atransf = exp),
    "F08" => () -> MF.forest(fit("fit0"); annosym = ["[", ","]),
    "F09" => () -> MF.forest(fit("fit0"); showweights = "yes"),
    "F10" => () -> MF.forest(fit("fit1"); addpred = true, predstyle = "dist"),
    "F11" => () -> MF.forest(fit("fit0"); at = [NaN, 1.0]),
    "F12" => () -> MF.forest(fit("fit0"); textpos = 1),
    "F13" => () -> MF.forest(fit("fit0"); olim = 1),
    "F14" => () -> MF.forest(fit("fit0"); order = "xyz"),
    "F15" => () -> MF.forest(fit("fit0"); header = 1),
    # ---- vcalc ----
    "V01" => () -> MF.vcalc(vi, nothing),
    "V02" => () -> MF.vcalc(nothing, study),
    "V03" => () -> MF.vcalc(vi, study; obs = esid),
    "V04" => () -> MF.vcalc(vi, study; obs = esid, rho = 1.5),
    "V05" => () -> MF.vcalc(vi, study[2:end]; obs = esid, rho = 0.5),
    "V06" => () -> MF.vcalc(vi, first_(study, NaN); obs = esid, rho = 0.5),
    "V07" => () -> MF.vcalc(vi, study; time1 = x),
    "V08" => () -> MF.vcalc(vi, study; time1 = x, phi = 1.5),
    "V09" => () -> MF.vcalc(vi, study; time2 = x, phi = 0.5),
    "V10" => () -> MF.vcalc(vi, study; type = [1, 2, 1, 2, 1, 2.0]),
    "V11" => () -> MF.vcalc(vi, cl3; obs = esid, rho = -0.9),
    "V12" => () -> MF.vcalc(vi, study; grp2 = [1, 2, 1, 2, 1, 2.0]),
    "V13" => () -> MF.vcalc(vi, study; w2 = n1),
    "V14" => () -> MF.vcalc(vi, study; obs = first_(esid, NaN), rho = 0.5),
    "V15" => () -> MF.vcalc(vi, study; time1 = ["a", "b", "c", "d", "e", "f"], phi = 0.5),
)

@assert Set(keys(CASES)) == Set(keys(ORACLE)) symdiff(Set(keys(CASES)), Set(keys(ORACLE)))

errmsg(e) = hasfield(typeof(e), :msg) && getfield(e, :msg) isa AbstractString ? String(getfield(e, :msg)) : sprint(showerror, e)

"Run one case; returns (kind, etype, error, warnings)."
function run_case(cid)
    logger = Test.TestLogger(min_level = Logging.Warn)
    err = nothing
    with_logger(logger) do
        try
            CASES[cid]()
        catch e
            err = e
        end
    end
    warns = [string(r.message) for r in logger.logs if r.level >= Logging.Warn]
    kind = err !== nothing ? "error" : (isempty(warns) ? "none" : "warning")
    (kind = kind, etype = err === nothing ? "" : string(nameof(typeof(err))),
     error = err === nothing ? "" : errmsg(err), warnings = warns)
end

meaning_ok(txt, ks) = all(k -> occursin(Regex(k, "i"), txt), ks)

"status: MATCH, MSG_DIFF, WRONG_KIND, SILENT, NOT_PORTED"
function judge(cid, g)
    r = ORACLE[cid]
    g.etype == "NotImplementedInPort" && return ("NOT_PORTED", g.error)
    g.kind == "none" && return ("SILENT", "")
    if r.kind == "error"
        g.kind == "error" || return ("WRONG_KIND", join(g.warnings, " | "))
        txt = g.error
    else
        g.kind == "error" && return ("WRONG_KIND", g.etype * ": " * g.error)
        txt = join(g.warnings, " | ")
    end
    (meaning_ok(txt, r.keys) ? "MATCH" : "MSG_DIFF", txt)
end

results = Dict{String,Any}()
for cid in sort(collect(keys(CASES)))
    g = run_case(cid)
    st, _ = judge(cid, g)
    results[cid] = (status = st, g...)
end

i = findfirst(==("--dump"), ARGS)
if i !== nothing
    open(ARGS[i+1], "w") do io
        for cid in sort(collect(keys(results)))
            r = results[cid]
            msg = r.kind == "warning" ? join(r.warnings, " | ") : r.error
            println(io, join([cid, r.status, r.kind, r.etype, replace(msg, r"[\t\n]" => " ")], '\t'))
        end
    end
end

@testset "R-equivalent errors and warnings (metafor $(ORACLE_META.metafor))" begin
    for cid in sort(collect(keys(results)))
        r = results[cid]
        @testset "$cid" begin
            r.status == "MATCH" || @info "$cid [$(r.status)] R $(ORACLE[cid].kind): $(something(ORACLE[cid].error, join(ORACLE[cid].warnings, " | "))) ; Julia $(r.etype): $(r.kind == "warning" ? join(r.warnings, " | ") : r.error)"
            @test r.status == "MATCH"
        end
    end
end
