# SPDX-License-Identifier: GPL-2.0-or-later
# Shared by the W2 methods and print harnesses: model fitting from the oracle meta ($DATA, $MODELS must exist) and call dispatch.
const FITS = Dict{String,Any}()
const MHARGS = Dict("data" => "bcg", "args" => Dict("ai" => "@tpos", "bi" => "@tneg", "ci" => "@cpos", "di" => "@cneg"))

function get_fit(name)
    haskey(FITS, name) && return FITS[name]
    f = with_logger(NullLogger()) do
        if startswith(name, "mh_")
            _, kw = build_args(MHARGS, DATA)
            MP.rma_mh(; measure=name[4:end], kw...)
        elseif name == "peto"
            _, kw = build_args(MHARGS, DATA)
            MP.rma_peto(; kw...)
        else
            fit_uni(MP, MODELS[name], DATA)
        end
    end
    FITS[name] = f
    return f
end

const TRANSF = Dict("exp" => exp, "transf.ztor" => MP.transf_ztor, "transf.ilogit" => MP.transf_ilogit)
const FNMAP = Dict("predict" => :predict, "confint" => :confint, "anova" => :anova, "coef" => :coef, "vcov" => :vcov,
                   "fitted" => :fitted, "residuals" => :residuals, "weights" => :weights, "ranef" => :ranef, "blup" => :blup,
                   "rstandard" => :rstandard, "rstudent" => :rstudent, "hatvalues" => :hatvalues,
                   "cooks.distance" => :cooks_distance, "dfbetas" => :dfbetas, "influence" => :influence,
                   "leave1out" => :leave1out, "logLik" => :logLik, "deviance" => :deviance, "AIC" => :AIC, "BIC" => :BIC,
                   "fitstats" => :fitstats, "df.residual" => :df_residual, "nobs" => :nobs)

function port_args(args)
    kw = Dict{Symbol,Any}()
    for (k, v) in args
        k in (".other", ".others") && continue
        if v isa AbstractDict && haskey(v, ".mat")
            m = v[".mat"]
            v = m isa AbstractVector && !isempty(m) && m[1] isa AbstractVector ?
                Float64[r === nothing ? NaN : (r isa AbstractString ? (W2C.SPECIAL[r]) : float(r)) for r in vcat([collect(x) for x in m]...)] :
                Float64[z === nothing ? NaN : float(z) for z in m]
            if m isa AbstractVector && !isempty(m) && m[1] isa AbstractVector
                v = Float64[(m[i][j] === nothing ? NaN : float(m[i][j])) for i in 1:length(m), j in 1:length(m[1])]
            end
        elseif k == "transf" && v isa AbstractString
            v = TRANSF[v]
        elseif v isa AbstractVector && !isempty(v) && v[1] isa AbstractVector
            v = Float64[(v[i][j] === nothing ? NaN : float(v[i][j])) for i in 1:length(v), j in 1:length(v[1])]   # list of rows -> matrix
        elseif v isa AbstractVector
            v = (!isempty(v) && v[1] isa AbstractString) ? String[v...] : (!isempty(v) && v[1] isa Bool) ? Bool[v...] :
                Float64[z === nothing ? NaN : float(z) for z in v]
        end
        kw[Symbol(replace(k, "." => "_"))] = v
    end
    return kw
end

function run_call(c)
    args = c["args"] isa AbstractDict ? c["args"] : Dict{String,Any}()
    x = get_fit(c["fit"])
    fname = FNMAP[c["fn"]]
    isdefined(MP, fname) || throw(MP.NotImplementedInPort("Metafor.$fname does not exist"))
    fn = getfield(MP, fname)
    pos = Any[x]
    haskey(args, ".other") && push!(pos, get_fit(args[".other"]))
    for o in get(args, ".others", [])
        push!(pos, get_fit(o))
    end
    with_logger(NullLogger()) do
        fn(pos...; port_args(args)...)
    end
end

