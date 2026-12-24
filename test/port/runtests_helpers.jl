# SPDX-License-Identifier: GPL-2.0-only
# helpers: compare src/port/{transf,fmt,conv}.jl (all transf_*, conv_2x2, conv_delta, conv_fivenum,
# conv_wald, fmtp, fmtp2, fmtt, fmtx, replmiss, dfround) with the golden oracle generated from R metafor
# 5.3-4 (planning/w1/oracle-helpers.json, 1120 cases, 218 of them expected R errors).
# Run:  julia --project=test/port test/port/runtests_helpers.jl   (from the repository root)
#
# The oracle records each case as the R call text plus the objects it uses. A small R-expression
# interpreter (below) evaluates the call text with the port's functions standing in for the R ones.
# R's non-standard evaluation of data-masked arguments (`ni = N` with `data = dat`) is mirrored by
# passing a `Symbol` for a name that is a column of `data` (see src/port/conv.jl, `_getcv`).
# Every case is run: value cases are compared (rtol 1e-10 numerics, exact strings/NA positions,
# names, row names, attributes, factor levels); error cases must throw (message agreement is reported).

using Test, Logging
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
const MP = Metafor
for f in ("fmt.jl", "conv.jl")      # not yet in Metafor.jl: the lead merges them via EXPORTS-helpers.txt
    isdefined(MP, f == "fmt.jl" ? :fmtp : :conv_wald) ||
        Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w1/oracle-helpers.json")
const RTOL = 1e-10

const NumV = Vector{Union{Missing,Float64}}
const StrV = Vector{Union{Missing,String}}
const LglV = Vector{Union{Missing,Bool}}

# =============================================================================================
# decoding the oracle's argument encoding
# =============================================================================================

function special_value(val, sp)
    sp === nothing && return val === nothing ? missing : Float64(val)
    sp == "NA" && return missing
    sp == "NaN" && return NaN
    sp == "Inf" && return Inf
    sp == "-Inf" && return -Inf
    error("unknown special $sp")
end

function dec_tagged(v)
    ty = v["type"]
    vals = v["value"]; sps = get(v, "special", nothing)
    n = length(vals)
    sp(i) = sps === nothing ? nothing : sps[i]
    local out
    if ty in ("double", "integer")
        out = NumV(Union{Missing,Float64}[special_value(vals[i], sp(i)) for i in 1:n])
    elseif ty == "character"
        out = StrV(Union{Missing,String}[(vals[i] === nothing) ? missing : String(vals[i]) for i in 1:n])
    elseif ty == "logical"
        out = LglV(Union{Missing,Bool}[(vals[i] === nothing) ? missing : Bool(vals[i]) for i in 1:n])
    else
        error("unsupported tagged type $ty")
    end
    if get(v, "names", nothing) !== nothing
        return MP.NamedVec(String.(v["names"]), out)
    end
    out
end

function dec_array(a)
    nn = filter(!isnothing, a)
    any(x -> x isa AbstractDict, nn) && return Any[x === nothing ? missing : dec(x) for x in a]
    isempty(nn) && return NumV(Union{Missing,Float64}[missing for _ in a])
    if all(x -> x isa Bool, nn)
        return LglV(Union{Missing,Bool}[x === nothing ? missing : x for x in a])
    elseif all(x -> x isa AbstractString, nn)
        return StrV(Union{Missing,String}[x === nothing ? missing : String(x) for x in a])
    elseif all(x -> x isa Number && !(x isa Bool), nn)
        return NumV(Union{Missing,Float64}[x === nothing ? missing : Float64(x) for x in a])
    end
    Any[x === nothing ? missing : x for x in a]          # mixed (an R list)
end

function dec_attr(v)
    v isa AbstractDict && haskey(v, "type") ? dec_tagged(v) : dec(v)
end

function dec_col(c)
    if c isa AbstractDict && haskey(c, "type")
        if get(c, "class", nothing) == "factor"
            lv = String.(c["attributes"]["levels"]["value"])
            return (MP.HFactor(lv, Union{Missing,Int}[x === nothing ? missing : findfirst(==(x), lv) for x in c["value"]]),
                    Dict{String,Any}())
        end
        col = dec_tagged(c)
        at = Dict{String,Any}()
        if haskey(c, "attributes")
            for (k, a) in c["attributes"]
                at[String(k)] = dec_attr(a)
            end
        end
        return (col, at)
    end
    (dec(c), Dict{String,Any}())
end

function dec_df(v)
    cols = v["columns"]
    names = String[String(k) for k in keys(cols)]
    data = Any[]; attrs = Dict{String,Any}[]
    for k in keys(cols)
        c, at = dec_col(cols[k])
        push!(data, c); push!(attrs, at)
    end
    cls = v["class"] isa AbstractString ? [v["class"]] : String.(v["class"])
    rn = get(v, "row.names", nothing)
    rownames = (rn === nothing || get(v, "row.names.automatic", true) == true) ? nothing : String.(rn)
    fa = Dict{String,Any}()
    if haskey(v, "attributes")
        for (k, a) in v["attributes"]
            fa[String(k)] = dec_attr(a)
        end
    end
    df = MP.HelperFrame(names, data; rownames=rownames, attrs=fa, cls=cls)
    df.colattrs = attrs
    df
end

function dec_matrix(v)
    dim = Int.(v["dim"]); d = dec_tagged(v["data"])
    dn = v["dimnames"]
    rn = (dn === nothing || dn[1] === nothing) ? nothing : String.(dn[1])
    cn = (dn === nothing || dn[2] === nothing) ? nothing : String.(dn[2])
    MP.HMatrix(reshape(collect(d), dim[1], dim[2]), rn, cn)
end

function dec(v)
    v === nothing && return nothing
    v isa Bool && return v
    v isa Number && return Float64(v)
    v isa AbstractString && return String(v)
    v isa AbstractVector && return dec_array(v)
    if v isa AbstractDict
        haskey(v, "__data.frame") && return dec_df(v)
        haskey(v, "__matrix") && return dec_matrix(v)
        (haskey(v, "type") && haskey(v, "value")) && return dec_tagged(v)
        (get(v, "type", nothing) == "list" && haskey(v, "elements")) && return Any[dec(e) for e in v["elements"]]
        out = JSON.Object{String,Any}()
        for (k, x) in v
            out[String(k)] = dec(x)
        end
        return out
    end
    error("cannot decode $(typeof(v))")
end

# =============================================================================================
# R-expression interpreter (just what the oracle's call texts need)
# =============================================================================================

mutable struct Tok
    kind::Symbol
    text::String
end

function tokenize(s)
    toks = Tok[]; i = 1; n = lastindex(s)
    while i <= n
        c = s[i]
        if isspace(c)
            i = nextind(s, i)
        elseif c == '"'
            j = nextind(s, i); buf = IOBuffer()
            while s[j] != '"'
                if s[j] == '\\'
                    j = nextind(s, j)
                end
                write(buf, s[j]); j = nextind(s, j)
            end
            push!(toks, Tok(:str, String(take!(buf)))); i = nextind(s, j)
        elseif isdigit(c) || (c == '.' && i < n && isdigit(s[nextind(s, i)]))
            m = match(r"^(\d+\.?\d*([eE][+-]?\d+)?|\.\d+([eE][+-]?\d+)?)L?", s[i:end])
            push!(toks, Tok(:num, m.match)); i += length(m.match)
        elseif isletter(c) || c == '.'
            m = match(r"^[A-Za-z.][A-Za-z0-9._]*", s[i:end])
            push!(toks, Tok(:id, m.match)); i += length(m.match)
        else
            push!(toks, Tok(:punct, string(c))); i = nextind(s, i)
        end
    end
    toks
end

mutable struct Parser
    toks::Vector{Tok}
    pos::Int
    src::String
end
peek(p::Parser) = p.pos <= length(p.toks) ? p.toks[p.pos] : Tok(:eof, "")
function nexttok!(p::Parser)
    t = peek(p); p.pos += 1; t
end
function expect!(p::Parser, txt)
    t = nexttok!(p); t.text == txt || error("expected $txt, got $(t.text)"); t
end

# AST: (:num, Float64|Int32) (:str, s) (:lgl, b) (:null,) (:na,) (:id, name) (:call, fname, args)
#      (:dollar, lhs, name) (:bin, op, a, b) (:neg, a) (:fun, text)
function parse_expr(p::Parser)
    a = parse_term(p)
    while peek(p).kind == :punct && peek(p).text in ("+", "-")
        op = nexttok!(p).text; b = parse_term(p); a = (:bin, op, a, b)
    end
    a
end
function parse_term(p::Parser)
    a = parse_pow(p)
    while peek(p).kind == :punct && peek(p).text in ("*", "/")
        op = nexttok!(p).text; b = parse_pow(p); a = (:bin, op, a, b)
    end
    a
end
function parse_pow(p::Parser)
    a = parse_unary(p)
    while peek(p).kind == :punct && peek(p).text == "^"
        nexttok!(p); b = parse_unary(p); a = (:bin, "^", a, b)
    end
    a
end
function parse_unary(p::Parser)
    if peek(p).kind == :punct && peek(p).text == "-"
        nexttok!(p); return (:neg, parse_unary(p))
    end
    parse_postfix(p)
end
function parse_postfix(p::Parser)
    a = parse_atom(p)
    while peek(p).kind == :punct && peek(p).text == "\$"
        nexttok!(p); nm = nexttok!(p).text; a = (:dollar, a, nm)
    end
    a
end
function parse_args(p::Parser)
    args = Pair{Union{Nothing,String},Any}[]
    expect!(p, "(")
    if peek(p).text == ")"
        nexttok!(p); return args
    end
    while true
        nm = nothing
        t = peek(p)
        if (t.kind == :id || t.kind == :str) && p.pos + 1 <= length(p.toks) && p.toks[p.pos + 1].text == "=" &&
           !(p.pos + 2 <= length(p.toks) && p.toks[p.pos + 2].text == "=")
            nm = t.text; p.pos += 2
        end
        push!(args, nm => parse_expr(p))
        t = nexttok!(p)
        t.text == ")" && break
        t.text == "," || error("expected , or ) got $(t.text)")
    end
    args
end
function parse_atom(p::Parser)
    t = nexttok!(p)
    if t.kind == :num
        return endswith(t.text, "L") ? (:num, Int32(parse(Int, t.text[1:end-1]))) : (:num, parse(Float64, t.text))
    elseif t.kind == :str
        return (:str, t.text)
    elseif t.kind == :id
        t.text == "TRUE" && return (:lgl, true)
        t.text == "FALSE" && return (:lgl, false)
        t.text == "NULL" && return (:null,)
        t.text == "NA" && return (:na,)
        if t.text == "function"
            # raw text up to the end of the body: a ',' or ')' at depth 0
            start_tok = p.pos - 1
            depth = 0; j = p.pos
            while j <= length(p.toks)
                tx = p.toks[j]
                if tx.kind == :punct && tx.text == "("
                    depth += 1
                elseif tx.kind == :punct && tx.text == ")"
                    depth == 0 && break
                    depth -= 1
                elseif tx.kind == :punct && tx.text == "," && depth == 0
                    break
                end
                j += 1
            end
            txt = join([tk.kind == :str ? "\"" * tk.text * "\"" : tk.text for tk in p.toks[start_tok:j-1]], " ")
            p.pos = j
            return (:fun, normfun(txt))
        end
        if peek(p).kind == :punct && peek(p).text == "("
            return (:call, t.text, parse_args(p))
        end
        return (:id, t.text)
    elseif t.kind == :punct && t.text == "("
        e = parse_expr(p); expect!(p, ")"); return e
    end
    error("unexpected token $(t.text)")
end
normfun(s) = replace(replace(s, r"\s+" => ""), "\"" => "'")

const RFUNS = Dict(
    normfun("function ( x ) x ^ 2 + 1") => MP.RFun((x; kw...) -> x^2 + 1, Symbol[]),
    normfun("function ( x , k ) k * x ^ 2") => MP.RFun((x; k) -> k * x^2, [:k]),
    normfun("function ( x ) if ( x > 1 ) stop ( \"boom\" ) else x") => MP.RFun((x; kw...) -> x > 1 ? error("boom") : x, Symbol[]),
    normfun("function ( x ) x / 2") => MP.RFun((x; kw...) -> x / 2, Symbol[]),
    normfun("function ( x , me ) me * x") => MP.RFun((x; me) -> me * x, [:me]),
)

rlog(x) = x < 0 ? NaN : log(x)
const BASEFUNS = Dict("exp" => exp, "log" => rlog)

struct Ctx
    args::AbstractDict
    data::Union{Nothing,MP.HelperFrame}
end

kwname(n) = Symbol(n == "quote" ? "quote_" : replace(n, "." => "_"))

function ev(ast, ctx::Ctx; masked::Bool=true)
    k = ast[1]
    if k == :num
        return ast[2] isa Int32 ? ast[2] : Float64(ast[2])
    elseif k == :str
        return ast[2]
    elseif k == :lgl
        return ast[2]
    elseif k == :null
        return nothing
    elseif k == :na
        return missing
    elseif k == :fun
        return RFUNS[ast[2]]
    elseif k == :id
        nm = ast[2]
        if masked && ctx.data !== nothing && MP.hasname(ctx.data, nm)
            return Symbol(nm)
        elseif haskey(ctx.args, nm)
            return ctx.args[nm]
        elseif haskey(BASEFUNS, nm)
            return BASEFUNS[nm]
        elseif startswith(nm, "transf.")
            return getfield(MP, Symbol(replace(nm, "." => "_")))
        end
        return Symbol(nm)
    elseif k == :neg
        v = ev(ast[2], ctx; masked=masked)
        return v isa AbstractArray ? [ismissing(x) ? x : -x for x in v] : -v
    elseif k == :dollar
        lhs = ev(ast[2], ctx; masked=false)
        lhs isa MP.HelperFrame && return MP.getcol(lhs, ast[3])
        lhs isa AbstractDict && return lhs[ast[3]]
        error("cannot take \$ of $(typeof(lhs))")
    elseif k == :bin
        a = ev(ast[3], ctx; masked=masked); b = ev(ast[4], ctx; masked=masked)
        f = ast[2] == "*" ? (*) : ast[2] == "/" ? (/) : ast[2] == "+" ? (+) : ast[2] == "-" ? (-) : (^)
        if a isa AbstractArray
            return NumV(Union{Missing,Float64}[ismissing(x) ? missing : f(x, b) for x in a])
        end
        return f(a, b)
    elseif k == :call
        fname = ast[2]
        if fname == "c"
            vals = Any[]; nms = String[]; named = false
            for (n, e) in ast[3]
                push!(vals, ev(e, ctx; masked=masked)); push!(nms, n === nothing ? "" : n); n !== nothing && (named = true)
            end
            v = vals
            local out
            if all(x -> ismissing(x) || x isa Bool, v) && any(x -> x isa Bool, v)
                out = LglV(Union{Missing,Bool}[x for x in v])
            elseif all(x -> ismissing(x) || x isa AbstractString, v) && any(x -> x isa AbstractString, v)
                out = StrV(Union{Missing,String}[x for x in v])
            else
                out = NumV(Union{Missing,Float64}[ismissing(x) ? missing : Float64(x) for x in v])
            end
            return named ? MP.NamedVec(nms, out) : out
        end
        error("unsupported call $fname in expression")
    end
    error("bad ast $k")
end

# =============================================================================================
# case-specific repairs of what the oracle's argument encoding cannot distinguish
# =============================================================================================

function repair_args!(id, args)
    if id in ("replmiss-list-x", "replmiss-list-xy")
        args["x"] = Any[ismissing(v) ? missing : v for v in args["x"]]
    elseif id == "replmiss-factor-x"
        x = args["x"]
        lv = sort(unique(String[v for v in x if !ismissing(v)]))
        args["x"] = MP.HFactor(lv, Union{Missing,Int}[ismissing(v) ? missing : findfirst(==(v), lv) for v in x])
    elseif id == "dfround-factor-col"
        df = args["x"]
        i = MP.colindex(df, "f"); f = df.cols[i]
        lv = sort(unique(String[v for v in f if !ismissing(v)]))
        df.cols[i] = MP.HFactor(lv, Union{Missing,Int}[ismissing(v) ? missing : findfirst(==(v), lv) for v in f])
    elseif id == "dfround-rownames"
        args["x"].rownames = ["first", "second"]       # not serialised in the oracle's arguments
    elseif startswith(id, "conv.delta-escalc-")
        df = args["dat"]
        # the R object came from escalc(measure="OR", ...): its yi column carries ni = ai+bi+ci+di
        ai, bi, ci, di = (MP._tofloat(n, MP.getcol(df, n)) for n in ("ai", "bi", "ci", "di"))
        for nm in ("yi", "lor")
            if MP.hasname(df, nm)
                MP.colattr(df, nm)["ni"] = MP._vf2m(ai .+ bi .+ ci .+ di)
                MP.colattr(df, nm)["measure"] = "OR"
            end
        end
    end
end

# =============================================================================================
# comparison with the oracle's output encoding
# =============================================================================================

struct Mismatch
    msg::String
end
mm(args...) = Mismatch(join(string.(args), " "))

function numeq(g, w)
    if w isa Missing
        return g isa Missing
    end
    g isa Missing && return false
    w = Float64(w); g = Float64(g)
    isnan(w) && return isnan(g) && !(g isa Missing)
    isinf(w) && return g == w
    g == w && return true
    isfinite(g) && abs(g - w) <= RTOL * max(abs(g), abs(w))
end

function cmp_tagged(got, want, where_::String)
    errs = String[]
    ty = want["type"]
    wnames = get(want, "names", nothing)
    gnames = nothing
    if got isa MP.NamedVec
        gnames = got.names; got = got.values
    elseif got isa MP.FmtChar
        gnames = got.names; got = got.values
    elseif got isa MP.HFactor
        got = Any[got[i] for i in 1:length(got)]
    end
    if !(got isa AbstractArray)
        got = [got]
    end
    if (wnames === nothing) != (gnames === nothing) || (wnames !== nothing && String.(wnames) != gnames)
        push!(errs, "$where_: names differ (want $(wnames), got $(gnames))")
    end
    n = want["length"]
    length(got) == n || (push!(errs, "$where_: length $(length(got)) != $n"); return errs)
    vals = want["value"]; sps = get(want, "special", nothing)
    for i in 1:n
        sp = sps === nothing ? nothing : sps[i]
        if ty in ("double", "integer") && !(want["class"] == "factor")
            w = special_value(vals[i], sp)
            if !numeq(got[i], w)
                push!(errs, "$where_[$i]: want $(w) got $(got[i])")
            end
        elseif ty == "character" || want["class"] == "factor"
            w = vals[i] === nothing ? missing : String(vals[i])
            g = got[i]
            if !((ismissing(w) && ismissing(g)) || (!ismissing(g) && !ismissing(w) && String(g) == w))
                push!(errs, "$where_[$i]: want $(repr(w)) got $(repr(g))")
            end
        elseif ty == "logical"
            w = vals[i] === nothing ? missing : Bool(vals[i])
            g = got[i]
            if !((ismissing(w) && ismissing(g)) || (!ismissing(g) && !ismissing(w) && g == w))
                push!(errs, "$where_[$i]: want $(w) got $(g)")
            end
        else
            push!(errs, "$where_: unsupported type $ty")
        end
    end
    errs
end

function cmp_attr(got, want, where_)
    if got isa AbstractString
        got = [got]
    end
    if want["type"] == "double" && get(want, "names", nothing) !== nothing
        return cmp_tagged(got, want, where_)
    end
    cmp_tagged(got, want, where_)
end

function cmp_df(got, want, where_)
    errs = String[]
    got isa MP.HelperFrame || return ["$where_: got $(typeof(got)), want data.frame"]
    String.(want["names"]) == got.names || push!(errs, "$where_: names $(got.names) != $(want["names"])")
    wcls = want["class"] isa AbstractString ? [want["class"]] : String.(want["class"])
    wcls == got.cls || push!(errs, "$where_: class $(got.cls) != $wcls")
    MP.hnrow(got) == want["nrow"] || push!(errs, "$where_: nrow $(MP.hnrow(got)) != $(want["nrow"])")
    rn = String.(want["row.names"])
    autoequiv = got.rownames === nothing && rn == [string(i) for i in 1:length(rn)]   # row names "1".."n" == automatic
    if want["row.names.automatic"] == true
        got.rownames === nothing || push!(errs, "$where_: row names should be automatic, got $(got.rownames)")
    elseif autoequiv
        # R stored character "1".."n" (or a zero-row frame); the port's automatic row names are equivalent
    else
        got.rownames == rn || push!(errs, "$where_: row names $(got.rownames) != $rn")
    end
    for (j, nm) in enumerate(String.(want["names"]))
        j <= length(got.names) || break
        gi = MP.colindex(got, nm); gi === nothing && continue
        wc = want["columns"][nm]; gc = got.cols[gi]
        append!(errs, cmp_tagged(gc, wc, "$where_\$$nm"))
        wat = get(wc, "attributes", Dict())
        gat = got.colattrs[gi]
        wk = sort(String[String(k) for k in keys(wat) if String(k) != "levels"])
        gk = sort(collect(keys(gat)))
        wk == gk || push!(errs, "$where_\$$nm: attributes $gk != $wk")
        for k in wk
            haskey(gat, k) || continue
            append!(errs, cmp_attr(gat[k], wat[k], "$where_\$$nm@$k"))
        end
        if gc isa MP.HFactor
            gc.levels == String.(wc["attributes"]["levels"]["value"]) || push!(errs, "$where_\$$nm: factor levels differ")
        end
    end
    wfa = get(want, "attributes", Dict())
    wk = sort(String[String(k) for k in keys(wfa)]); gk = sort(collect(keys(got.attrs)))
    wk == gk || push!(errs, "$where_: frame attributes $gk != $wk")
    for k in wk
        haskey(got.attrs, k) || continue
        gv = got.attrs[k]
        append!(errs, cmp_attr(gv, wfa[k], "$where_@$k"))
    end
    errs
end

function compare(got, want)::Vector{String}
    errs = String[]
    ty = want["type"]
    if ty == "NULL"
        got === nothing || push!(errs, "want NULL got $(typeof(got))")
    elseif ty == "data.frame"
        append!(errs, cmp_df(got, want, "df"))
    elseif ty == "language"
        got isa MP.RCall || return ["want call, got $(typeof(got))"]
        got.text == want["value"] || push!(errs, "call text:\n  got  $(got.text)\n  want $(want["value"])")
    elseif haskey(want, "dim")
        gm = got isa MP.FmtChar ? (data=got.values, rn=got.rownames, cn=got.colnames, nq=got.noquote) :
             got isa MP.HMatrix ? (data=got.data, rn=got.rownames, cn=got.colnames, nq=false) : nothing
        gm === nothing && return ["want matrix, got $(typeof(got))"]
        collect(size(gm.data)) == Int.(want["dim"]) || push!(errs, "dim $(size(gm.data)) != $(want["dim"])")
        dn = want["dimnames"]
        wr = dn === nothing || dn[1] === nothing ? nothing : String.(dn[1])
        wc = dn === nothing || dn[2] === nothing ? nothing : String.(dn[2])
        wr == gm.rn || push!(errs, "rownames $(gm.rn) != $wr")
        wc == gm.cn || push!(errs, "colnames $(gm.cn) != $wc")
        if got isa MP.FmtChar
            (want["class"] == "noquote") == gm.nq || push!(errs, "noquote flag differs")
        end
        w2 = Dict{String,Any}("type" => ty, "length" => want["length"], "value" => want["value"], "class" => "x")
        haskey(want, "special") && (w2["special"] = want["special"])
        append!(errs, cmp_tagged(vec(gm.data), w2, "matrix"))
    elseif ty == "list"
        glen = got isa MP.FmtChar ? length(got.values) : got isa MP.RList && isempty(got) ? 0 : got isa AbstractArray ? length(got) : -1   # j19: fmtx(numeric(0)) is an empty RList, as R's list()
        glen == want["length"] || return ["list length $glen != $(want["length"])"]
        if got isa AbstractArray
            for (i, e) in enumerate(want["elements"])
                append!(errs, cmp_tagged([got[i]], e, "elt$i"))
            end
        end
    else
        wcls = want["class"]
        if got isa MP.FmtChar
            (wcls == "noquote") == got.noquote || push!(errs, "class: want $wcls, got noquote=$(got.noquote)")
        elseif ty == "character" && wcls == "noquote"
            push!(errs, "want noquote")
        end
        if wcls == "factor"
            got isa MP.HFactor || push!(errs, "want factor, got $(typeof(got))")
            if got isa MP.HFactor
                got.levels == String.(want["attributes"]["levels"]["value"]) || push!(errs, "factor levels $(got.levels)")
            end
        end
        append!(errs, cmp_tagged(got, want, "value"))
    end
    errs
end

# =============================================================================================
# running the cases
# =============================================================================================

function run_case(cs)
    id = cs["id"]; fn = cs["fn"]
    args = cs["args"] isa AbstractDict ? Dict{String,Any}(String(k) => dec(v) for (k, v) in cs["args"]) : Dict{String,Any}()
    repair_args!(id, args)
    toks = tokenize(cs["call"]); p = Parser(toks, 1, cs["call"])
    ast = parse_expr(p)
    ast[1] == :call || error("not a call: $(cs["call"])")
    # data frame for name masking
    ctx0 = Ctx(args, nothing)
    dataframe = nothing
    for (n, e) in ast[3]
        if n == "data"
            d = ev(e, ctx0; masked=false)
            d isa MP.HelperFrame || (d = MP._to_frame(d))
            dataframe = d
        end
    end
    ctx = Ctx(args, dataframe)
    pos = Any[]; kw = Pair{Symbol,Any}[]
    for (n, e) in ast[3]
        if n !== nothing && e[1] == :id && !haskey(args, e[2]) && !(dataframe !== nothing && MP.hasname(dataframe, e[2])) &&
           !haskey(BASEFUNS, e[2]) && !startswith(e[2], "transf.") && haskey(args, n) && startswith(cs["fn"], "fmt")
            v = args[n]          # the oracle stored the value under the argument name (e.g. `sep = sp`)
        else
            v = ev(e, ctx; masked=(n != "data"))
        end
        n === nothing ? push!(pos, v) : push!(kw, kwname(n) => v)
        (n == "vi" && e[1] == :id && startswith(cs["fn"], "conv.delta")) && push!(kw, :vi_expr => e[2])
    end
    f = getfield(MP, Symbol(replace(fn, "." => "_")))
    f(pos...; kw...)
end

function run_all()
    oracle = JSON.parsefile(ORACLE)
    cases = oracle["cases"]
    stats = Dict{String,Vector{Int}}()          # group => [n, ok, errcases, errok]
    failures = Tuple{String,String}[]
    msgmis = Tuple{String,String,String}[]
    warnmis = String[]
    for cs in cases
        id = cs["id"]; grp = split(cs["fn"], ".")[1]
        st = get!(stats, grp, [0, 0, 0, 0])
        st[1] += 1
        expect_err = haskey(cs, "error")
        local got = nothing; local exc = nothing
        logger = Test.TestLogger(min_level=Logging.Warn)
        try
            got = with_logger(logger) do
                run_case(cs)
            end
        catch e
            exc = e
        end
        nwarn = count(r -> r.level >= Logging.Warn, logger.logs)
        if expect_err
            st[3] += 1
            if exc === nothing
                push!(failures, (id, "expected an R error ($(cs["error"])), but the port returned a value"))
            else
                st[2] += 1; st[4] += 1
                m = sprint(showerror, exc)
                occursin(first(split(String(cs["error"]), "\n")), m) || push!(msgmis, (id, String(cs["error"]), m))
            end
        else
            if exc !== nothing
                push!(failures, (id, "unexpected error: " * first(split(sprint(showerror, exc), "\n"))))
            else
                errs = String[]
                try
                    errs = compare(got, cs["out"])
                catch e
                    errs = ["comparison failed: " * sprint(showerror, e)]
                end
                if isempty(errs)
                    st[2] += 1
                else
                    push!(failures, (id, join(first(errs, 4), "; ")))
                end
            end
            if haskey(cs, "warnings") && !isempty(cs["warnings"]) && nwarn == 0
                push!(warnmis, id)
            end
        end
    end
    (stats, failures, msgmis, warnmis, length(cases))
end

stats, failures, msgmis, warnmis, ncases = run_all()

println("helpers: $(ncases) oracle cases")
for g in sort(collect(keys(stats)))
    n, ok, ne, neok = stats[g]
    println(rpad(g, 8), " cases=", lpad(n, 4), "  passed=", lpad(ok, 4), "  (error cases ", neok, "/", ne, ")")
end
tot = sum(v[1] for v in values(stats)); okt = sum(v[2] for v in values(stats))
println("TOTAL cases=$tot passed=$okt failed=$(length(failures)); error-message mismatches (reported only): $(length(msgmis)); R warning not emitted by port (reported only): $(length(warnmis))")
for (id, m) in failures
    println("FAIL $id: $m")
end
if !isempty(get(ENV, "HELPERS_VERBOSE", ""))
    for (id, r, g) in msgmis
        println("MSG  $id\n   R:    $r\n   port: $g")
    end
    for id in warnmis
        println("WARN $id")
    end
end

include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
@testset "helpers oracle" begin
    @test tot == 1120
    # transf.ztor.mode with xi = 0: the density is symmetric, so optimize() ends on a rounding tie (1e-15 for 0) or on
    # either of two mirror modes (tau2 = 1). R itself differs between arm64 macOS and x86-64 Linux in these three values.
    unlisted = xf_split(xf_list(["transf.ztor.mode.tau2-0.01", "transf.ztor.mode.tau2-0.05", "transf.ztor.mode.tau2-1"]),
                        [String(f[1]) for f in failures])
    @test isempty(unlisted)
end
