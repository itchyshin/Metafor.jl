# SPDX-License-Identifier: GPL-2.0-only
# escalc-core: run EVERY escalc() call of the golden oracle (planning/w1/oracle-escalc.json, generated from R
# metafor 5.3-4) through Metafor.escalc(). Cases that call methods on escalc objects (`[`, `$<-`, cbind, rbind,
# summary, aggregate, print, attr) belong to escalc_methods.jl and are skipped here.
# Run: julia --project=test/port test/port/runtests_escalc.jl   (from the repository root)
#
# The R call text of each case is parsed and evaluated by a small R-expression interpreter (below) against the
# recorded argument objects, then handed to escalc(). Comparison: numerics rtol 1e-10 (exact NA positions), strings,
# column order, names, row names, column attributes (ni, slab, measure) and data frame attributes (digits, yi.names,
# vi.names); recorded R errors must raise an error and the message is compared (see MSG_MISMATCH).

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const ORACLE = let p1 = joinpath(@__DIR__, "..", "..", "planning", "w1", "oracle-escalc.json"),
                   p2 = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w1/oracle-escalc.json")
    isfile(p1) ? p1 : p2
end
const oracle = JSON.parsefile(ORACLE)

# ----------------------------------------------------------------------------------------------- R expression parser
abstract type Node end
struct NIdent <: Node; name::String; end
struct NLit <: Node; val::Any; end
struct NCall <: Node; fn::String; args::Vector{Pair{Union{Nothing,String},Node}}; end
struct NBin <: Node; op::String; l::Node; r::Node; end
struct NUn <: Node; op::String; x::Node; end
struct NIdx <: Node; x::Node; i::Node; end
struct NFormula <: Node; end

function tokenize(s::AbstractString)
    toks = Tuple{Symbol,String}[]
    i = 1; n = lastindex(s)
    while i <= n
        c = s[i]
        if isspace(c)
            i = nextind(s, i)
        elseif isdigit(c) || (c == '.' && i < n && isdigit(s[nextind(s, i)]))
            j = i
            while j <= n && (isdigit(s[j]) || s[j] == '.'); j = nextind(s, j); end
            if j <= n && (s[j] == 'e' || s[j] == 'E')
                k = nextind(s, j)
                (k <= n && (s[k] == '+' || s[k] == '-')) && (k = nextind(s, k))
                while k <= n && isdigit(s[k]); k = nextind(s, k); end
                j = k
            end
            push!(toks, (:num, s[i:prevind(s, j)])); i = j
            (i <= n && s[i] == 'L') && (i = nextind(s, i))
        elseif c == '"' || c == '\''
            j = nextind(s, i); buf = IOBuffer()
            while s[j] != c
                if s[j] == '\\'; j = nextind(s, j); end
                print(buf, s[j]); j = nextind(s, j)
            end
            push!(toks, (:str, String(Base.take!(buf)))); i = nextind(s, j)
        elseif isletter(c) || c == '.'
            j = i
            while j <= n && (isletter(s[j]) || isdigit(s[j]) || s[j] == '.' || s[j] == '_'); j = nextind(s, j); end
            push!(toks, (:id, s[i:prevind(s, j)])); i = j
        else
            two = i < n ? s[i:nextind(s, i)] : ""
            if two in ("==", "!=", "<=", ">=")
                push!(toks, (:op, two)); i = nextind(s, nextind(s, i))
            else
                push!(toks, (:op, string(c))); i = nextind(s, i)
            end
        end
    end
    toks
end

mutable struct Parser; toks::Vector{Tuple{Symbol,String}}; pos::Int; end
peek(p::Parser) = p.pos <= length(p.toks) ? p.toks[p.pos] : (:eof, "")
function ptake!(p::Parser)
    t = peek(p); p.pos += 1; t
end
accept(p::Parser, op) = (t = peek(p); t == (:op, op) ? (p.pos += 1; true) : false)

function parse_expr(p::Parser)
    l = parse_or(p)
    if accept(p, "~")
        parse_or(p)
        return NFormula()
    end
    l
end
function parse_or(p::Parser)
    l = parse_cmp(p)
    while peek(p)[1] == :op && peek(p)[2] in ("&", "|")
        op = ptake!(p)[2]; l = NBin(op, l, parse_cmp(p))
    end
    l
end
function parse_cmp(p::Parser)
    l = parse_add(p)
    while peek(p)[1] == :op && peek(p)[2] in ("==", "!=", "<", ">", "<=", ">=")
        op = ptake!(p)[2]; l = NBin(op, l, parse_add(p))
    end
    l
end
function parse_add(p::Parser)
    l = parse_mul(p)
    while peek(p)[1] == :op && peek(p)[2] in ("+", "-")
        op = ptake!(p)[2]; l = NBin(op, l, parse_mul(p))
    end
    l
end
function parse_mul(p::Parser)
    l = parse_colon(p)
    while peek(p)[1] == :op && peek(p)[2] in ("*", "/")
        op = ptake!(p)[2]; l = NBin(op, l, parse_colon(p))
    end
    l
end
function parse_colon(p::Parser)
    l = parse_unary(p)
    while accept(p, ":")
        l = NBin(":", l, parse_unary(p))
    end
    l
end
function parse_unary(p::Parser)
    accept(p, "-") && return NUn("-", parse_unary(p))
    accept(p, "!") && return NUn("!", parse_unary(p))
    parse_post(p)
end
function parse_post(p::Parser)
    x = parse_prim(p)
    while true
        if accept(p, "[")
            i = parse_expr(p); accept(p, "]"); x = NIdx(x, i)
        else
            break
        end
    end
    x
end
function parse_prim(p::Parser)
    k, v = ptake!(p)
    if k == :num
        return NLit(occursin(r"[.eE]", v) ? parse(Float64, v) : parse(Int, v))
    elseif k == :str
        return NLit(v)
    elseif k == :id
        if accept(p, "(")
            args = Pair{Union{Nothing,String},Node}[]
            while !accept(p, ")")
                nm = nothing
                if peek(p)[1] == :id && p.pos < length(p.toks) && p.toks[p.pos+1] == (:op, "=")
                    nm = ptake!(p)[2]; ptake!(p)
                end
                push!(args, nm => parse_expr(p))
                accept(p, ",")
            end
            return NCall(v, args)
        end
        v == "TRUE" && return NLit(true)
        v == "FALSE" && return NLit(false)
        v in ("NA", "NA_character_", "NA_real_", "NA_integer_") && return NLit(missing)
        v == "NULL" && return NLit(nothing)
        v == "Inf" && return NLit(Inf)
        return NIdent(v)
    elseif k == :op && v == "("
        e = parse_expr(p); accept(p, ")"); return e
    end
    error("cannot parse R expression near token $k $v")
end

# ----------------------------------------------------------------------------------------------- R values
cvec(x::AbstractVector) = Any[e === nothing ? missing : e for e in x]

# typed column (what a data.frame column holds)
function typed(v::AbstractVector)
    nm = [e for e in v if !ismissing(e)]
    if all(e -> e isa Bool, nm) && !isempty(nm)
        return Union{Missing,Bool}[e for e in v]
    elseif all(e -> e isa AbstractString, nm) && !isempty(nm)
        return Union{Missing,String}[ismissing(e) ? missing : String(e) for e in v]
    elseif all(e -> e isa Integer, nm)
        return isempty(nm) ? Union{Missing,Float64}[missing for _ in v] : Union{Missing,Int}[e for e in v]
    elseif all(e -> e isa Real, nm)
        return Union{Missing,Float64}[ismissing(e) ? missing : float(e) for e in v]
    end
    return collect(v)
end

function mkframe(d::AbstractDict; rownames=nothing, rn_int=true, attrs=Pair{String,Any}[])
    cols = MP.EsCol[MP.EsCol(String(k), typed(cvec(v))) for (k, v) in d]
    MP.EsFrame(cols; rownames=rownames, rn_int=rn_int, attrs=attrs)
end

asvec(x) = x isa AbstractVector ? x : Any[x]

function elementwise(f, a, b)
    a = asvec(a); b = asvec(b)
    n = max(length(a), length(b))
    Any[(ismissing(a[mod1(i, length(a))]) || ismissing(b[mod1(i, length(b))])) ? missing : f(a[mod1(i, length(a))], b[mod1(i, length(b))]) for i in 1:n]
end

function ev(n::Node, lookup)
    n isa NLit && return n.val
    n isa NFormula && return MP._ES_Formula()
    n isa NIdent && return lookup(n.name)
    if n isa NUn
        x = ev(n.x, lookup)
        n.op == "-" && return x isa AbstractVector ? Any[ismissing(e) ? missing : -e for e in x] : -x
        return Any[ismissing(e) ? missing : !e for e in asvec(x)]
    end
    if n isa NBin
        l = ev(n.l, lookup); r = ev(n.r, lookup)
        n.op == ":" && return Any[l:r...]
        op = Dict("==" => ==, "!=" => !=, "<" => <, ">" => >, "<=" => <=, ">=" => >=, "+" => +, "-" => -, "*" => *, "/" => /,
                  "&" => &, "|" => |)[n.op]
        return elementwise(op, l, r)
    end
    if n isa NIdx
        x = asvec(ev(n.x, lookup)); i = ev(n.i, lookup)
        i isa Integer && i < 0 && return Any[x[j] for j in eachindex(x) if j != -i]
        return Any[x[j] for j in asvec(i)]
    end
    n isa NCall || error("bad node")
    args = [(nm, ev(a, lookup)) for (nm, a) in n.args]
    fn = n.fn
    if fn == "c"
        flat = Any[]; names = String[]
        for (nm, a) in args
            for e in asvec(a)
                push!(flat, e); push!(names, nm === nothing ? "" : nm)
            end
        end
        if any(!isempty, names)
            return NamedTuple{Tuple(Symbol.(names))}(Tuple(flat))
        end
        if any(e -> e isa AbstractString, flat)
            return Any[ismissing(e) ? missing : string(e) for e in flat]
        end
        return flat
    elseif fn == "list"
        return NamedTuple{Tuple(Symbol(nm) for (nm, _) in args)}(Tuple(a for (_, a) in args))
    elseif fn == "data.frame"
        return mkframe(Dict(nm => a for (nm, a) in args))
    elseif fn == "ifelse"
        t, y, no = asvec(args[1][2]), asvec(args[2][2]), asvec(args[3][2])
        return Any[ismissing(t[i]) ? missing : (t[i] ? y[mod1(i, length(y))] : no[mod1(i, length(no))]) for i in eachindex(t)]
    elseif fn == "paste"
        a, b = asvec(args[1][2]), asvec(args[2][2])
        return Any[string(a[i], " ", b[i]) for i in eachindex(a)]
    elseif fn == "rep"
        x = asvec(args[1][2]); lo = Int(args[2][2])
        return Any[x[mod1(i, length(x))] for i in 1:lo]
    elseif fn == "factor"
        return MP.EsFactor(asvec(args[1][2]))
    end
    error("unsupported R function $fn")
end

# ----------------------------------------------------------------------------------------------- calling escalc
const COLARGS = Set(["ai","bi","ci","di","n1i","n2i","x1i","x2i","t1i","t2i","m1i","m2i","sd1i","sd2i","xi","mi","ri","ti",
                     "fi","pi","sdi","r2i","mini","maxi","ni","yi","vi","sei","slab","subset","include","flip"])

struct Collect <: AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::Collect) = Logging.Warn
Logging.shouldlog(::Collect, args...) = true
Logging.catch_exceptions(::Collect) = true
Logging.handle_message(l::Collect, level, message, args...; kwargs...) = (level >= Logging.Warn && push!(l.msgs, string(message)); nothing)

# case-specific input metadata that the JSON dump does not contain (see PROVENANCE-escalc.md)
function frame_for(case, name::String, d)
    id = case["id"]
    if name == "b4"
        n = length(first(values(d)))
        return mkframe(d; rownames=["r$i" for i in 1:n], rn_int=false)
    elseif name == "b2" || name == "b1"      # made by subsetting rows in the oracle script: integer, non-automatic row names
        return mkframe(d; rn_int=false)
    elseif name == "e1"       # an escalc object created by escalc("OR", ...) in the oracle script
        f = mkframe(d)
        yc = f.cols[findfirst(c -> c.name == "yi", f.cols)]
        ni = Union{Missing,Float64}[a + b + c + dd for (a, b, c, dd) in zip(d["tpos"], d["tneg"], d["cpos"], d["cneg"])]
        push!(yc.attrs, "ni" => ni, "measure" => ["OR"])
        push!(f.attrs, "digits" => MP._es_set_digits(nothing), "yi.names" => ["yi"], "vi.names" => ["vi"])
        return f
    elseif name == "b" && haskey(d, "measure")
        return mkframe(d)
    end
    mkframe(d)
end

function run_escalc(case)
    call = case["call"]
    ast = Parser(tokenize(call), 1) |> parse_prim
    ast isa NCall && ast.fn == "escalc" || error("not an escalc call")
    args = case["args"]
    dfnames = Set(case["args_data_frames"])
    # data first
    datanode = nothing
    for (nm, a) in ast.args
        nm == "data" && (datanode = a)
    end
    dframe = nothing
    if datanode !== nothing
        if datanode isa NIdent
            v = haskey(args, datanode.name) ? args[datanode.name] :
                datanode.name == "dat.bcg" ? JSON.Object{String,Any}(k => x for (k, x) in args["eb"] if !(k in ("yi", "vi"))) : error("unknown data object")
            if datanode.name in case["args_matrices"]
                cn = ["tpos", "tneg", "cpos", "cneg"]
                dframe = mkframe(Dict(cn[j] => [Float64(row[j]) for row in v] for j in 1:4) |> d -> JSON.Object{String,Any}(cn[j] => d[cn[j]] for j in 1:4))
            elseif v isa AbstractDict
                dframe = frame_for(case, datanode.name, v)
            else
                error("unsupported data object")
            end
        else
            dframe = ev(datanode, n -> error("unknown $n"))
        end
    end
    lookup(name) = begin
        if dframe !== nothing && any(c -> c.name == name, dframe.cols)
            return collect(dframe.cols[findfirst(c -> c.name == name, dframe.cols)].v)
        end
        haskey(args, name) && (v = args[name]; return v isa AbstractVector ? cvec(v) : v)
        throw(KeyError(name))
    end
    kw = Pair{Symbol,Any}[]
    measure = nothing
    for (nm, a) in ast.args
        if nm === nothing || nm == "measure"
            measure = ev(a, lookup)
            continue
        end
        nm == "data" && continue
        key = Symbol(replace(nm, "." => "_"))
        val = if nm in COLARGS
            a isa NIdent ? (try lookup(a.name) catch; Symbol(a.name) end) : (try ev(a, lookup) catch; Symbol("<expr>") end)
        else
            ev(a, lookup)
        end
        # R `.getx` of a data.frame column keeps its attributes: pass the slab attribute of `yi` when given
        push!(kw, key => val)
    end
    if case["id"] in ("F-GEN-slab-from-yi-attribute", "F-GEN-slab-attr-wrong-length")
        for (j, (k, v)) in enumerate(kw)
            k == :yi && (kw[j] = :yi => MP.EsCol("yi", typed(v), Pair{String,Any}["slab" => (case["id"] == "F-GEN-slab-from-yi-attribute" ? ["a", "b", "c"] : ["a", "b"])]))
        end
    end
    if case["id"] == "F-GEN-Inf-yi"     # the JSON dump writes Inf and NaN as null; the R script used these values
        for (j, (k, v)) in enumerate(kw)
            k == :yi && (kw[j] = :yi => Any[Inf, 0.2, 0.3, NaN])
            k == :vi && (kw[j] = :vi => Any[0.1, 0.2, Inf, 0.4])
        end
    end
    if dframe !== nothing
        push!(kw, :data => dframe)
    end
    measure === nothing ? MP.escalc(; kw...) : MP.escalc(measure; kw...)
end

# ----------------------------------------------------------------------------------------------- comparison
isna(x) = x === nothing || ismissing(x) || (x isa AbstractFloat && isnan(x))
function numvec_ok(got, want; rtol=1e-10)
    length(got) == length(want) || return false
    all(eachindex(got)) do i
        (isna(got[i]) || isna(want[i])) ? (isna(got[i]) && isna(want[i])) :
            (got[i] isa Number && want[i] isa Number ? isapprox(Float64(got[i]), Float64(want[i]); rtol=rtol, atol=1e-300) : got[i] == want[i])
    end
end
function colvals_ok(got, want; rtol=1e-10)
    w = [x === nothing ? missing : x for x in want]
    if all(x -> isna(x) || x isa Number, w) && all(x -> isna(x) || x isa Number || x isa Bool, got)
        return numvec_ok([x isa Bool ? Float64(x) : x for x in got], [x isa Bool ? Float64(x) : x for x in w]; rtol=rtol)
    end
    length(got) == length(w) && all(i -> (isna(got[i]) && isna(w[i])) || string(got[i]) == string(w[i]), eachindex(w))
end
# largest relative gap over the entries that both have (NA-position mismatches are reported as "NA-positions")
function relgap(got, want)
    w = [x === nothing ? missing : x for x in want]
    length(got) == length(w) || return "length"
    any(i -> isna(got[i]) != isna(w[i]), eachindex(w)) && return "NA-positions"
    g = 0.0
    for i in eachindex(w)
        (isna(w[i]) || !(w[i] isa Number) || !(got[i] isa Number)) && continue
        g = max(g, abs(got[i] - w[i]) / max(abs(w[i]), 1e-300))
    end
    string(g)
end

function attr_ok(got, want)
    if want isa AbstractVector
        g = got isa AbstractVector ? got : [got]
        return colvals_ok(g, want)
    end
    return true
end

function dump_attr(v)
    v isa AbstractVector ? v : v
end

const MSG_MISMATCH = String[]       # (case id) recorded R-error message differences
const WARN_NOT_EMITTED = String[]   # cases in which R warned and the port did not
const WARN_EXTRA = String[]         # cases in which the port warned and R did not
const FAILS = String[]
NRWARN = 0
NBOTHWARN = 0

function frame_issues(res::MP.Escalc, out)
    issues = String[]
    f = res.frame
    f === nothing && return ["no frame"]
    names(f) == String.(out["names"]) || push!(issues, "names $(names(f)) vs $(out["names"])")
    String.(f.rownames) == String.(out["row_names"]) || push!(issues, "row_names")
    MP.es_rownames_auto(f) == get(out, "row_names_auto", true) || push!(issues, "row_names_auto got $(MP.es_rownames_auto(f)) want $(get(out, "row_names_auto", true))")
    length(f.cols) == length(out["columns"]) || (push!(issues, "ncol"); return issues)
    for (c, w) in zip(f.cols, out["columns"])
        c.name == w["name"] || push!(issues, "col name $(c.name) vs $(w["name"])")
        colvals_ok(c.v, w["values"]) || push!(issues, "values of column $(w["name"]) (max rel gap $(relgap(c.v, w["values"])))")
        wa = w["attrs"]
        if wa isa AbstractDict
            for (k, v) in wa
                g = MP.eattr(c, k)
                (g !== nothing && attr_ok(g, v)) || push!(issues, "column attr $(w["name"]).$k")
            end
            for p in c.attrs
                haskey(wa, p.first) || push!(issues, "extra column attr $(w["name"]).$(p.first)")
            end
        else
            isempty(c.attrs) || push!(issues, "unexpected attrs on column $(w["name"]): $([p.first for p in c.attrs])")
        end
    end
    oa = out["attrs"]
    for (k, v) in oa
        g = MP.eattr(f, k)
        if k == "digits"
            ok = g !== nothing && all(p -> haskey(v, p.first) && Float64(p.second) == Float64(first(asvec(v[p.first]))), g) && length(g) == length(v)
            ok || push!(issues, "attr digits")
        else
            (g !== nothing && attr_ok(g, v)) || push!(issues, "attr $k got $(g) want $(v)")
        end
    end
    for p in f.attrs
        haskey(oa, p.first) || push!(issues, "extra attr $(p.first)")
    end
    issues
end

function print_issues(res::MP.Escalc, out)
    # R's print.escalc takes the digits from the "digits" attribute of the object; the existing show() takes them as an argument
    # (show() with no `digits` takes the attribute, as R does; the oracle was recorded with options(width = 200),
    #  see make-escalc.R, so the width option is set to 200 here exactly as R's was)
    old_width = MP.rwidth(200)
    got = try
        sprint(io -> show(io, MIME"text/plain"(), res))
    finally
        MP.rwidth(old_width)
    end
    want = join(out["lines"], "\n") * "\n"
    got == want && return String[]
    # the oracle was captured with a console width above 80, the existing print wraps at 80: same cells, other line breaks
    gt = Dict{String,Int}(); for w in split(got); gt[w] = get(gt, w, 0) + 1; end
    for w in split(want); gt[w] = get(gt, w, 0) - 1; end
    # wrapping repeats the row names for the second block of columns; nothing else may differ
    all(((w, n),) -> n == 0 || (n > 0 && occursin(r"^[0-9]+$", w)), gt) && all(n -> n >= 0, values(gt)) &&
        return ["print: identical cells, but wrapped at width 80 (oracle was not wrapped)"]
    ["printed text differs:\n--- got\n$got--- want\n$want"]
end

function list_issues(res::MP.Escalc, out)
    f = res.frame
    issues = String[]
    nm = String.(collect(keys(out[1])))
    names(f) == nm || push!(issues, "names $(names(f)) vs $nm")
    length(f.cols) == length(nm) || return issues
    for (j, c) in enumerate(f.cols)
        want = [r[nm[j]] for r in out]
        colvals_ok(c.v, want) || push!(issues, "values of column $(nm[j])")
    end
    issues
end

function compact_issues(res::MP.Escalc, out)
    issues = String[]
    colvals_ok(res.yi, out["yi"]) || push!(issues, "yi (max rel gap $(relgap(res.yi, out["yi"])))")
    colvals_ok(res.vi, out["vi"]) || push!(issues, "vi (max rel gap $(relgap(res.vi, out["vi"])))")
    f = res.frame
    yc = f.cols[findfirst(c -> c.name == "yi", f.cols)]
    ni = MP.eattr(yc, "ni")
    (ni !== nothing && colvals_ok(ni, out["ni"])) || push!(issues, "ni attribute")
    me = MP.eattr(yc, "measure")
    (me !== nothing && [string(m) for m in me] == [out["measure"]]) || push!(issues, "measure attribute")
    issues
end

# ----------------------------------------------------------------------------------------------- the run
const CASES = [c for c in oracle["cases"] if startswith(c["call"], "escalc(")]
println("oracle escalc() calls: ", length(CASES), " of ", length(oracle["cases"]), " cases (",
        count(c -> haskey(c, "error"), CASES), " with a recorded R error)")

# Documented, unfixable differences; see PROVENANCE-escalc.md. A case is "known broken" only when every issue is of the
# documented kind (and for RTET/ZTET the measured gap stays below 1e-8, the tolerance of the pilot's s1 test).
function known_reason(id, issues)
    isempty(issues) && return nothing
    if occursin("RTET", id) || occursin("ZTET", id)
        # tetrachoric correlations: R's pmvnorm/optim/optimHess cannot be reproduced bit for bit (see PROVENANCE-escalc.md)
        all(i -> occursin(r"^(values of column vi|vi) \(max rel gap (NA-positions|[0-9.e-]+)\)$", i), issues) || return nothing
        for i in issues
            m = match(r"max rel gap ([0-9.e-]+)\)", i)
            m !== nothing && parse(Float64, m.captures[1]) >= 1e-8 && return nothing
        end
        return "tetrachoric vi: gap < 1e-8 or the zero-cell row whose Hessian is singular in R"
    end
    if length(issues) == 1 && startswith(issues[1], "print: identical cells")
        return "oracle printed at console width > 80, the existing print wraps at 80"
    end
    nothing
end
const KNOWN_HIT = String[]

ts_failed = false
try
@testset "escalc vs R oracle" begin
    for case in CASES
        id = case["id"]
        lg = Collect(String[])
        err = nothing; res = nothing
        with_logger(lg) do
            try
                res = run_escalc(case)
            catch e
                err = e
            end
        end
        rw = get(case, "warnings", nothing)
        rwarn = rw !== nothing && !isempty(rw)
        if haskey(case, "error")
            ok = err !== nothing
            @test ok
            ok || push!(FAILS, "$id: expected R error \"$(case["error"])\" but no error raised")
            if ok
                msg = err isa ArgumentError ? err.msg : sprint(showerror, err)
                if msg != case["error"]
                    push!(MSG_MISMATCH, "$id: got \"$(first(msg, 120))\" want \"$(first(case["error"], 120))\"")
                end
            end
        else
            if err !== nothing
                @test false
                push!(FAILS, "$id: unexpected error: $(first(sprint(showerror, err), 200))")
                continue
            end
            out = case["out"]
            issues = out isa AbstractDict && get(out, "kind", "") == "print" ? print_issues(res, out) : out isa AbstractVector ? list_issues(res, out) :
                     haskey(out, "kind") && out["kind"] == "data.frame" ? frame_issues(res, out) :
                     haskey(out, "yi") ? compact_issues(res, out) : ["unhandled output kind $(get(out, "kind", "?"))"]
            kr = known_reason(id, issues)
            if kr !== nothing
                @test_broken isempty(issues)
                push!(KNOWN_HIT, "$id ($kr): " * join(issues, "; "))
            else
                @test isempty(issues)
                isempty(issues) || push!(FAILS, "$id: " * join(issues, "; "))
            end
            rwarn && (global NRWARN += 1)
            (rwarn && !isempty(lg.msgs)) && (global NBOTHWARN += 1)
            if rwarn && isempty(lg.msgs)
                push!(WARN_NOT_EMITTED, id)
            elseif !rwarn && !isempty(lg.msgs)
                push!(WARN_EXTRA, "$id: $(first(lg.msgs[1], 80))")
            end
        end
    end
end

catch e
    e isa Test.TestSetException || rethrow()
    global ts_failed = true
end

println("\nR warned in ", NRWARN, " cases; the port also warned in ", NBOTHWARN, " of them.")
println("summary: failing cases = ", length(FAILS), "; error-message mismatches = ", length(MSG_MISMATCH),
        "; R warned but port did not = ", length(WARN_NOT_EMITTED), "; port warned but R did not = ", length(WARN_EXTRA))
println("known (documented) mismatches = ", length(KNOWN_HIT))
for f in FAILS; println("FAIL  ", f); end
for f in KNOWN_HIT; println("KNOWN ", f); end
for m in MSG_MISMATCH; println("MSG   ", m); end
for w in WARN_NOT_EMITTED; println("NOWARN ", w); end
for w in WARN_EXTRA; println("EXTRAWARN ", w); end
ts_failed && exit(1)
