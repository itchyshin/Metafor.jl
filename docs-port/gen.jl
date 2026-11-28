# SPDX-License-Identifier: GPL-2.0-or-later
#
# Static documentation generator for the Metafor (Julia) port of R metafor.
# Run:  julia --project=docs-port docs-port/gen.jl      (from the Metafor.jl-m2 worktree root)
# Output: docs-port/_build/html
#
# Reads the real exports of Metafor, writes one page per exported name, plus Home, Getting started,
# Reference index (R metafor's 12 sections), Verification, Plots, Limitations and News.
# Warnings are collected and the process exits 1 if there are any (warnings are errors).
# Documenter.jl is installed, but a custom generator is used so that both language sites share one stylesheet.
# Nothing here installs packages, publishes, or contacts a network.

using Markdown, Dates, DelimitedFiles, Logging

const ROOT  = @__DIR__
const REPO  = dirname(ROOT)
const BUILD = joinpath(ROOT, "_build", "html")
const PLAN  = get(ENV, "METAFOR_PLAN", "/Users/z3437171/Dropbox/Github Local/metafor-py/planning")
const PYCSS = get(ENV, "METAFOR_PY_CSS", "/Users/z3437171/metafor-work/metafor-py-m2/docs-port/assets/site.css")
const RNEWS = get(ENV, "METAFOR_RNEWS", "/private/tmp/claude-503/-Users-z3437171--claude-spares-spare-wRsNKE/890d0f3e-7962-4f8a-92c7-e3a9b7d4511d/scratchpad/pinned/x/metafor-0031b3ea9d76a38fde69961af957a3fe16f40c1a/NEWS.md")
const BUILD_DATE = string(Dates.today())

const WARNINGS = String[]
warn!(msg) = (push!(WARNINGS, msg); @warn msg)

include(joinpath(ROOT, "evidence.jl"))
include(joinpath(ROOT, "explain.jl"))
include(joinpath(ROOT, "extra_pages.jl"))
include(joinpath(REPO, "src", "Metafor.jl"))
using .Metafor
const M = Metafor

# ---------------------------------------------------------------- helpers
esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
slug(s) = replace(lowercase(string(s)), r"[^a-z0-9]+" => "-")

function fname(name::String, istype::Bool)
    base = replace(name, "!" => "_bang")
    istype ? "$(base)-class.html" : "$(base).html"
end

const PAGES = Dict{String,String}()          # relative path => html
const PAGE_TITLES = Dict{String,String}()

function write_page!(path, title, body; root="", verbatim=false)
    PAGE_TITLES[path] = title
    verbatim || (body = plain(body))   # example pages carry spec text verbatim
    check_port_word!(path, body)
    PAGES[path] = layout(title, body, root)
end

const NAV = [("index.html", "Home"), ("getting-started.html", "Getting started"), ("examples/index.html", "Examples"), ("reference/index.html", "Reference"),
             ("verification.html", "Verification"), ("plots.html", "Plots"), ("limitations.html", "Limitations"), ("base-functions.html", "Base functions"), ("compared-with-r.html", "Compared with R"), ("news.html", "News")]


# ---------------------------------------------------------------- wording filter (no "port" in page text)
# Data-derived text (evidence, cross.json, docstrings) is passed through these rules when a page is laid out.
const PLAIN_RULES = [
    "Compared with the other port" => "Compared with Python",
    "in the two ports" => "in Python and Julia",
    "The two ports' reports" => "The Python and Julia reports",
    "The two ports&#39; reports" => "The Python and Julia reports",
    "Both ports" => "Both Python and Julia",
    "the ports agree" => "Python and Julia agree",
    "ports mirror" => "versions mirror",
    "Matched by the port" => "Matched by metafor for Julia",
    "Matched by this port" => "Matched by metafor for Julia",
    "the PORT Fortran library" => "a Fortran library",
    "136 of 336 within 1e-4" => "136 of the 334 scored cases within 1e-4 (2 of the 336 were not run)",
    "The other 198 are above 1e-4" => "The other 198 scored cases are above 1e-4",
    "Port of " => "Julia version of ",
    "Ported with" => "Implemented with",
    "(W2 rma.ls port)" => "(W2 rma.ls)",
    "in either port" => "in either Python or Julia",
    "the Python port" => "metafor for Python",
    ", port gets" => ", metafor for Julia gets",
    "; ports agree" => "; Python and Julia agree",
    "the Julia port" => "metafor for Julia",
    "Julia port" => "metafor for Julia",
    "the other port" => "Python",
    "the port&#39;s" => "metafor for Julia's",
    "the port's" => "metafor for Julia's",
    "this port" => "metafor for Julia",
    "the port" => "metafor for Julia",
    "NOT ported" => "NOT implemented",
    "Not ported" => "Not implemented",
    "not ported" => "not implemented",
    "are ported" => "are implemented",
    "is ported" => "is implemented",
    "porting it" => "implementing it",
    "This port translates it to Julia" => "metafor for Julia translates it to Julia",
    "now ported" => "now implemented",
    "Port changelog" => "Changelog",
    "port changelog" => "changelog",
    "src/port/" => "src/",
    "exact pmvnorm port" => "exact pmvnorm implementation",
]
const JARGON_RULES = [
    "oracle cases" => "reference cases", "Not covered by any oracle" => "Not covered by any R reference case",
    "oracle suites" => "reference test suites",
]
const FILEREF = r"\s*\((?:[^()]*?(?:[WS]\d-REPORT\.md|MORNING\.md|PROVENANCE[-\w]*\.md|COVERAGE\.md)[^()]*?)\)"
function plain(s::AbstractString)
    for (a, b) in PLAIN_RULES; s = replace(s, a => b); end
    for (a, b) in JARGON_RULES; s = replace(s, a => b); end
    s = replace(s, "NOT PORTED" => "NOT implemented")
    # the internal error class name reads as "not-implemented error" in running text (the type page itself keeps its name)
    s = replace(s, r"(\b(?:raises?|throws?) )(?:<a href=\"NotImplementedInPort-class\.html\">)?<code>NotImplementedInPort</code>(?:</a>)?" => s"\1a not-implemented error")
    s = replace(s, r"\ba (?:<a href=\"NotImplementedInPort-class\.html\">)?<code>NotImplementedInPort</code>(?:</a>)?" => "a not-implemented error")
    s = replace(s, FILEREF => "")
    s = replace(s, r"planning/overnight/[\w./*-]+\.md:?" => "project report:")
    s = replace(s, r"\b[WS]\d-REPORT\.md" => "project report")
    s = replace(s, r"\b[wW]\d/[\w*-]*COVERAGE\.md" => "project report")
    s = replace(s, r"PROVENANCE-[\w-]+\.md( \([^)]*\))?" => "provenance notes")
    s = replace(s, r"MORNING(?:\.md)?" => "the summary report")
    s = replace(s, r"\b[Ll]ead's own re-run" => "re-run", r"\b[Ll]ead's re-run" => "re-run")
    s = replace(s, r"[Tt]he lead re-ran" => "the suite was re-run for", r"\b[Ll]ead\b" => "project")
    s = replace(s, r"\boracle" => "reference", r"\bOracle" => "Reference")
    s = replace(s, r"\b[Ll]ane report" => "project report", r"\b[Ll]anes?\b" => "development stream")
    s = replace(s, r",? see TRACE-SPEC\.md" => "")
    s = replace(s, "the summary report" => "the project notes", "project report" => "project notes")
    s = replace(s, r" ?\(reported as '\(me\)'\)" => "", r" ?\(me\)(?=[ ,';)|]|$)" => "", "'(me)'" => "")
    s = replace(s, " in S1." => ".", r" ?\(development stream\)" => " (own suite run)", "development stream" => "own suite")
    s = replace(s, r"\bW\d(?= (?:helpers|escalc methods|reshape|rma|influence family|follow-up|gaps|provenance))" => "")
    for (k, nm) in (("1", "effect-size suite"), ("2", "univariate-model suite"), ("3", "plot suite"), ("4", "diagnostics suite"), ("5", "multivariate-model suite"), ("6", "glmm and utilities suite"))
        s = replace(s, Regex("\\bW$(k)\\b") => nm)
    end
    s = replace(s, "suite own suite" => "suite")
    s = replace(s, "row ' " => "row '")
    s = replace(s, "in my run" => "in the report's own run", "in my re-run" => "in the report's own re-run")
    s = replace(s, r"\bthe the\b" => "the", r"\bthe project notes the project notes\b" => "the project notes")
    # sentence starts that the substitutions above can leave in lower case
    for w in ("the project summary notes", "the project notes", "the suite was re-run", "the reports", "diagnostics suite", "effect-size suite", "univariate-model suite", "plot suite",
              "multivariate-model suite", "glmm and utilities suite", "own suite", "re-run", "metafor for Julia", "metafor for Python")
        W = uppercase(first(w)) * w[2:end]
        s = replace(s, Regex("(?<=[.!?] )" * replace(w, "-" => "\\-")) => W)
        s = replace(s, Regex("(?<=<p>)" * replace(w, "-" => "\\-")) => W)
        s = replace(s, Regex("(?<=<li>)" * replace(w, "-" => "\\-")) => W)
        s = replace(s, Regex("(?<=<td>)" * replace(w, "-" => "\\-")) => W)
        s = replace(s, Regex("(?<=<code>)" * replace(w, "-" => "\\-")) => W)
    end
    s
end
function check_port_word!(path, html)
    txt = replace(html, r"<[^>]+>" => " ")
    for m in eachmatch(r"\bport(?:s|ed|ing)?\b"i, txt)
        ctx = txt[max(1, prevind(txt, m.offset, 30)):min(lastindex(txt), nextind(txt, m.offset, 30))]
        warn!("the word 'port' remains on $path: ...$(replace(ctx, r"\s+" => " "))...")
        break
    end
end

function add_heading_ids(body)
    used = Dict{String,Int}(); toc = String[]
    out = replace(body, r"<h2>(.*?)</h2>"s => function (m)
        txt = replace(match(r"<h2>(.*?)</h2>"s, m).captures[1], r"<[^>]+>" => "")
        id = slug(replace(txt, "&amp;" => "and"))
        isempty(id) && (id = "section")
        n = get(used, id, 0); used[id] = n + 1
        n > 0 && (id = "$(id)-$(n + 1)")
        push!(toc, "<li><a href=\"#$(id)\">$(txt)</a></li>")
        "<h2 id=\"$(id)\">$(txt)</h2>"
    end)
    out, toc
end

const THEME_JS = """<script>
(function () {
  try { var t = localStorage.getItem("mf-theme"); if (t === "light" || t === "dark") { document.documentElement.setAttribute("data-theme", t); } } catch (e) {}
})();
</script>"""
const TOGGLE = """<button class="theme-toggle" type="button" aria-label="Toggle light and dark mode"
      onclick="(function(){var r=document.documentElement,c=r.getAttribute('data-theme');if(!c){c=window.matchMedia&&window.matchMedia('(prefers-color-scheme: dark)').matches?'dark':'light';}var n=c==='dark'?'light':'dark';r.setAttribute('data-theme',n);try{localStorage.setItem('mf-theme',n);}catch(e){}})()">Light / dark</button>"""

function layout(title, body, root)
    nav = join(["<a href=\"$(root)$(h)\">$(esc(t))</a>" for (h, t) in NAV], "\n      ")
    body, toc = add_heading_ids(body)
    tocaside = length(toc) < 2 ? "" : """  <aside class="toc" aria-label="On this page">
    <p class="toc-title">On this page</p>
    <ul>
    $(join(toc, "\n    "))
    </ul>
  </aside>
"""
    """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>$(esc(title)) - Metafor (Julia)</title>
$(THEME_JS)
<link rel="stylesheet" type="text/css" href="$(root)assets/site.css" />
<link rel="stylesheet" type="text/css" href="$(root)assets/extra.css" />
</head>
<body>
<a class="skip-link" href="#main">Skip to content</a>
<header class="navbar">
  <div class="navbar-inner">
    <a class="brand" href="$(root)index.html">Metafor (Julia)</a>
    <nav class="nav" aria-label="Main">
      $nav
    </nav>
    $(TOGGLE)
  </div>
</header>
<div class="page">
  <main id="main" class="content">
<p class="notice">Early preview built $(BUILD_DATE). Not published. <strong>NOT VERIFIED</strong> means "not yet compared with R"; <a href="$(root)verification.html">see Verification</a> for what was compared.</p>
$body
  </main>
$tocaside</div>
<footer class="site-footer">
<p>Metafor.jl (metafor for Julia) is translated from the R package <strong>metafor</strong> by <strong>Wolfgang Viechtbauer</strong> (metafor 5.3-4, pinned commit 0031b3e), licensed under <strong>GPL-2.0-or-later</strong>. The code is derived from metafor, Copyright (C) Wolfgang Viechtbauer, and modified here (translated to Julia, 2026); see the provenance notes in the repository. No dataset is bundled. Built $(BUILD_DATE). Early preview only.</p>
</footer>
</body>
</html>
"""
end

# ---------------------------------------------------------------- exports
struct Export
    name::String
    istype::Bool
    isfun::Bool
    sigs::Vector{String}
    typeinfo::String
    doc::Union{Nothing,String}   # html
    rawdoc::Union{Nothing,String}
end

function method_sigs(f)
    out = String[]
    for m in methods(f)
        occursin("Metafor", string(parentmodule(m))) || continue
        s = first(split(sprint(show, m), " @ "))
        s = replace(s, "Main.Metafor." => "", "Metafor." => "")
        occursin(r"^\S+\(; \.\.\.\)$", s) && continue
        push!(out, s)
    end
    sort!(unique!(out))
end

function type_info(T::DataType)
    io = IOBuffer()
    if isabstracttype(T)
        print(io, "abstract type ", nameof(T), " end")
    else
        print(io, ismutabletype(T) ? "mutable struct " : "struct ", nameof(T))
        fns = fieldnames(T)
        if isempty(fns)
            print(io, " (no fields)")
        else
            ts = fieldtypes(T)
            for (i, f) in enumerate(fns)
                print(io, "\n    ", f, "::", replace(string(ts[i]), "Main.Metafor." => "", "Metafor." => ""))
            end
            print(io, "\nend")
        end
    end
    String(take!(io))
end

function fix_refs(h, known)
    replace(h, r"<a href=\"@ref[^\"]*\">(.*?)</a>"s => function (m)
        inner = match(r"<a href=\"@ref[^\"]*\">(.*?)</a>"s, m).captures[1]
        nm = replace(inner, r"<[^>]+>" => "")
        haskey(known, nm) ? "<a href=\"$(fname(nm, known[nm]))\">$(inner)</a>" : inner
    end)
end

# Julia prints method types as Tuple{RmaMv}; show them as a plain description instead
function sig_label(sig)
    s = string(sig)
    tups = [m.captures[1] for m in eachmatch(r"Tuple\{([^{}]*)\}", s)]
    isempty(tups) && return "Help text for <code>$(esc(s))</code>"
    firsts = unique([strip(split(t, ",")[1]) for t in tups])
    nice = Dict("Rma" => "any other fitted model", "RmaMv" => "<code>rma_mv</code> fits", "RmaUni" => "<code>rma_uni</code> fits", "SummaryGlmm" => "<code>rma_glmm</code> summaries")
    all(f -> haskey(nice, f), firsts) ? "Used for " * join([nice[f] for f in firsts], " and ") : "Used when the first argument is of type " * join(["<code>$(esc(f))</code>" for f in firsts], " or ")
end

function doc_for(n::Symbol, known)
    b = Docs.Binding(M, n)
    meta = Docs.meta(M)
    haskey(meta, b) || return (nothing, nothing)
    parts = String[]; raws = String[]
    docs = collect(meta[b].docs)
    sort!(docs; by = p -> string(p[1]))
    for (sig, ds) in docs
        md = try Markdown.parse(join(string.(ds.text), "")) catch e; warn!("cannot parse docstring of $n: $(sprint(showerror, e))"); continue end
        h = fix_refs(sprint(Markdown.html, md), known)
        push!(raws, sprint(show, MIME("text/plain"), md))
        length(docs) > 1 && (h = "<h4 class=\"docsig\">$(sig_label(sig))</h4>\n" * h)
        push!(parts, h)
    end
    (join(parts, "\n"), join(raws, "\n"))
end

function collect_exports()
    ns = sort!(filter(n -> n !== :Metafor, names(M)); by = n -> lowercase(String(n)))
    out = Export[]
    known = Dict{String,Bool}(String(n) => (isdefined(M, n) && getfield(M, n) isa Type) for n in ns)
    for n in ns
        if !isdefined(M, n)
            warn!("exported name $n is not defined"); continue
        end
        v = getfield(M, n)
        h, raw = doc_for(n, known)
        if v isa Type
            push!(out, Export(String(n), true, false, String[], v isa DataType ? type_info(v) : string(v), h, raw))
        elseif v isa Function
            push!(out, Export(String(n), false, true, method_sigs(v), "", h, raw))
        else
            push!(out, Export(String(n), false, false, String[], string(typeof(v)), h, raw))
        end
    end
    out
end

# ---------------------------------------------------------------- R side: sections and name mapping
# One mapping for both sites: shared/pkgdown-0031b3e.json (sections, from the pinned R metafor _pkgdown.yml) and
# shared/name-map.json (name -> R names, Rd page, section). Built by shared/build_shared.py; byte-identical in the Python worktree.
using JSON
const SHARED = joinpath(ROOT, "shared")
const PKG = JSON.parsefile(joinpath(SHARED, "pkgdown-0031b3e.json"))
const NAMEMAP = JSON.parsefile(joinpath(SHARED, "name-map.json"))["names"]
const SECTIONS = [(s["title"], s["desc"], String[]) for s in PKG["sections"]]
const JULIA_SECTION = ("Julia-side types and helpers", "Names with no R function of the same name: result containers (the objects that functions return), plot-layout functions and data-frame helpers. For example, the not-implemented error is raised when an R option is not available in Julia yet.", String[])
# Data containers that hold your data table or its columns. They are plain building blocks, so they are listed last, apart from the functions you call.
const DATA_TYPES = Set(["Escalc", "EscalcFrame", "EsFrame", "EsCol", "EsFactor", "ECol", "EFactor", "HelperFrame", "HFactor", "HMatrix", "MatrixColumn", "NamedVec", "RArray", "RFactor", "RFrame", "RList", "FmtChar"])
const DATA_SECTION = ("Data types", "These types hold your data table and its columns (for example, the table that escalc returns, and the columns inside it). You rarely type their names yourself: functions that return a data table, such as escalc, create them for you. Each has its own page, listed here.", String[])

struct RRef; rname::String; rd::String; end

function load_contract()
    path = joinpath(PLAN, "m2", "api-contract.csv")
    isfile(path) || (warn!("api-contract.csv not found at $path"); return Dict{String,Vector{RRef}}(), Tuple{String,String}[])
    raw = readdlm(path, ','; quotes = true, skipstart = 1)
    fun_rows = Tuple{String,String}[]
    for i in 1:size(raw, 1)
        rname = string(raw[i, 2]); kind = string(raw[i, 3]); jl = string(raw[i, 6])
        m = match(r"^([A-Za-z_][A-Za-z0-9_!]*)", jl)
        m === nothing && continue
        kind == "function" && push!(fun_rows, (rname, m.captures[1]))
    end
    Dict{String,Vector{RRef}}(), fun_rows
end

function r_refs(name)
    nm = get(NAMEMAP, name, nothing)
    nm === nothing && (warn!("name '$name' is not in shared/name-map.json; run shared/build_shared.py"); return RRef[])
    rd = nm["rd"] === nothing ? "" : string(nm["rd"])
    [RRef(string(r), rd) for r in nm["r_names"]]
end

function primary(name, refs)
    isempty(refs) && return nothing
    nm = NAMEMAP[name]
    RRef(string(nm["primary_r"]), string(nm["rd"]))
end

# ---------------------------------------------------------------- evidence lookup
const FUNC_INTRO = Dict(
    "rma_uni" => "Fits a meta-analysis with one effect size per study. By default it is a random-effects model (the true effect may differ between studies); you can also fit a fixed-effect model or add moderators (study-level predictors). <code>yi</code> is the effect size of each study and <code>vi</code> its sampling variance. Quick start: <code>rma_uni(yi, vi)</code>, or <code>rma_uni(yi, vi; mods = \"~ ablat\", data = dat)</code> to test a moderator. <code>method</code> sets how the between-study variance tau^2 (the spread of true effects across studies) is estimated; the default, \"REML\", is a good general choice, and others include \"DL\" (DerSimonian-Laird) and \"ML\". <code>slab</code> gives study labels, <code>data</code> says where the columns are, and <code>level</code> sets the confidence level. <code>rma</code> is a shorter name for the same function. A few R options are not available here yet and raise an error that says so.",
    "rma" => "A shorter name for <a href=\"rma_uni.html\"><code>rma_uni</code></a>: it fits a meta-analysis with one effect size per study.",
    "escalc" => "Turns raw study data into an effect size (<code>yi</code>) and its sampling variance (<code>vi</code>) for each study. Choose the effect size with <code>measure</code>, for example \"SMD\" (standardized mean difference) or \"RR\" (log risk ratio), and give the matching columns: for a 2x2 table, <code>ai</code> and <code>bi</code> are the counts with and without the event in group 1, and <code>ci</code> and <code>di</code> the same for group 2. Example: <code>escalc(\"RR\"; ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat)</code>. R's metafor help lists all the measure codes. The <code>add</code> option is a continuity correction: a small number added to zero cells so that ratios can be computed; <code>nothing</code> is Julia's word for \"not set\", which means R's default is used.",
    "forest" => "Draws a forest plot: one line per study showing its effect size and confidence interval, with the pooled estimate at the bottom. To draw it you need the separate plotting package CairoMakie (load it with <code>using CairoMakie</code>); without it you only get the numbers that position the plot, plus a warning. Common options: <code>slab</code> (study labels), <code>transf</code> (for example <code>exp</code> to show ratios) and <code>xlim</code> (axis range). Forest plots of multilevel (<code>rma_mv</code>) and selection-model objects are listed as not implemented in the notes below.",
    "predict" => "Gives the model's predicted effect. <code>pred</code> is the predicted effect and <code>se</code> its standard error; <code>ci_lb</code> and <code>ci_ub</code> are the confidence interval for the mean effect; <code>pi_lb</code> and <code>pi_ub</code> are the prediction interval, the range in which the true effect of a new study would be expected to fall (it is wider than the confidence interval because it also includes the variation between studies). <code>transf = exp</code> turns results from the log scale back to a ratio.",
    "confint" => "By default <code>confint(model)</code> gives confidence intervals for how much true effects vary between studies: tau^2 (the between-study variance), tau (its square root), I^2 (the estimated share of the total variability that is due to between-study heterogeneity rather than sampling error) and H^2 (total variability divided by sampling variability). The default method, \"qp\", is a Q-profile interval. To get the interval for the pooled mean instead, use <code>fixed = true</code>.",
    "leave1out" => "Refits your meta-analysis once for each study, leaving that study out, and reports the pooled effect, its interval and the heterogeneity (Q, tau^2, I^2, H^2) each time. Use it to see whether one study drives your result. It works for models without moderators. In Julia, <code>leave1out(...)</code> and <code>Metafor.leave1out(...)</code> are the same exported function. The test figures below are for a group of functions tested together, not for this function alone.",
)

# ---------------------------------------------------------------- ONE status policy
# Every status label on this site (Reference index and pages, Compared with R, Verification, Plots, Python-and-Julia block)
# is computed here from the same record, so one function never gets two labels.
#   Measured        only when the record has a tolerance AND an R case count AND matched <= cases AND no listed gaps
#   Measured with gaps   a count is recorded, but gaps are listed, some cases did not match, or a caution names a missing feature or a case outside the stated agreement (with or without a tolerance)
#   Recorded as matching R   the record says every case matched, but it has no tolerance or no usable count, and no gaps are listed
#   Counts not reconciled    matched > cases, or unmatched cases are not explained, or other counts conflict
#   Group result only        the group was compared, but not shown to be this function's own code, or its own record says NOT VERIFIED
#   Group member, not itemised / NOT VERIFIED against R   as before
const STATUS_LABEL = Dict(:measured => "Measured", :gaps => "Measured with gaps", :recorded => "Recorded as matching R (details below)",
    :unrec => "Recorded comparison, counts not reconciled", :scope => "Group result only; this function itself NOT VERIFIED against R",
    :loose => "Group member, not itemised", :none => "NOT VERIFIED against R")
# weakest first; the weaker of two labels is the one shown when two records speak about the same name
const KIND_RANK = Dict(:none => 0, :loose => 1, :scope => 2, :unrec => 3, :gaps => 4, :recorded => 5, :measured => 6)
weaker(a::Symbol, b::Symbol) = KIND_RANK[a] <= KIND_RANK[b] ? a : b
const KIND = Dict{String,Symbol}()
const NEXPORTS = Ref(0)
const TEXTKIND = Dict{String,Symbol}()   # weakest wording-based label per Julia name, from the Compared with R entries

function statusbox(status, inner)
    cls = status == :measured ? "status-ok" : status in (:loose, :unrec, :gaps, :recorded) ? "notice" : "status-nv"
    "<div class=\"$cls\">$inner</div>"
end

function badge(status)
    cls = status == :measured ? "ok" : status in (:loose, :unrec, :gaps, :recorded) ? "partial" : "nv"
    "<span class=\"badge $cls\">$(esc(STATUS_LABEL[status]))</span>"
end

function evidence_for(exports)
    measured = Dict{String,Ev}(); loose = Dict{String,Ev}()
    known = Set(e.name for e in exports)
    for ev in EVIDENCE
        for n in ev.names
            n in known || warn!("evidence group '$(ev.id)' names '$n', which is not an export")
            haskey(measured, n) && warn!("'$n' is in two evidence groups ($(measured[n].id), $(ev.id))")
            measured[n] = ev
        end
        for n in ev.loose
            n in known || warn!("evidence group '$(ev.id)' loosely names '$n', which is not an export")
            loose[n] = ev
        end
    end
    measured, loose
end


const INFLUENCE_NAMES = Set(["leave1out", "hatvalues", "rstandard", "rstudent", "influence", "cooks_distance", "dfbetas"])
const INFLUENCE_NOTE = "The influence functions exported under these names (leave1out, hatvalues, rstandard, rstudent, cooks_distance, dfbetas) are the earlier versions. A newer set, kept in a module that is not exported, matches R on 446 of 446 reference cases, but it is a different set of functions (switching to it was tried and rolled back). The exported ones are still being changed."

# ---------------------------------------------------------------- cautions added to recorded evidence (wording only; no number is changed)
firstint(x) = (m = match(r"\d+", string(x)); m === nothing ? nothing : parse(Int, m.match))
# A group whose recorded matched count is larger than, or unexplained against, its recorded number of R cases.
function count_caveat(rcases, result, gaps = "")
    r = firstint(rcases); m = startswith(strip(string(result)), r"\d") ? firstint(result) : nothing
    (r === nothing || m === nothing) && return ""
    if m > r
        return "The matched count ($m) is larger than the number of R cases ($r)."
    elseif m < r && (isempty(strip(string(gaps))) || strip(string(gaps)) in ("none", "none recorded"))
        return "$m matched of $r R cases, but no unmatched cases are listed, so the difference of $(r - m) is not explained."
    end
    ""
end
# One standard sentence for every count conflict (the details of each conflict are computed below it, never typed).
const UNBACKED = ["because R's nlminb stops", "exact Hessian vs lme4", "closer to the exact value", "mpmath", "R's own fit is ill-conditioned"]
const NOT_RECONCILED = "Counts not reconciled: the recorded figures do not add up, so they are shown as recorded and are not a match count."
# cases the record names as unmatched gaps (read from the gaps text of the record: bias = the vif reestimate cases; methods = one confint case)
const GAP_CASES = Dict("bias" => 5, "methods" => 1)
# Python's pass count for the same group, read from the shared Python-and-Julia table (shared/cross.json)
function py_pass(ev::Ev)
    CROSS === nothing && return nothing
    for p in CROSS["pairs"]
        p["jl_group"] == ev.title && startswith(strip(string(p["py_result"])), r"\d") && return firstint(p["py_result"])
    end
    nothing
end
function ev_counts(ev::Ev)
    m = match(r"(\d+) of (\d+)", ev.julia)
    m !== nothing && return (parse(Int, m[2]), parse(Int, m[1]))
    c = firstint(ev.rcases); p = startswith(strip(ev.julia), r"\d") ? firstint(ev.julia) : nothing
    (c, p)
end
has_gaps(ev::Ev) = !(lowercase(strip(ev.gaps)) in ("", "none", "none recorded"))
has_tolerance(ev::Ev) = occursin(r"\d(?:\.\d+)?e-\d+|\brtol\b|tolerance", ev.rcases * " " * ev.julia) && !occursin("tolerance not recorded", ev.julia)
# the details of a count conflict, computed from the record; "" when there is none
function count_conflict(ev::Ev)
    cases, passes = ev_counts(ev)
    pp = py_pass(ev)
    if ev.id == "glmm"
        m = match(r"(\d+) match, (\d+) unmatched, (\d+) R errors", ev.julia)
        nr = CROSS === nothing ? nothing : (mm = match(r"(\d+) not run", join(string(p["py_rcases"]) for p in CROSS["pairs"] if p["jl_group"] == ev.title)); mm === nothing ? nothing : parse(Int, mm[1]))
        (m === nothing || cases === nothing || nr === nothing) && return "The recorded counts for this group do not add up."
        sm = sum(parse.(Int, m.captures))
        return "$cases R cases are listed in the record ($(ev.rcases)), of which $nr were not run, so $(cases - nr) were scored; the recorded outcomes ($(m[1]) match, $(m[2]) unmatched, $(m[3]) R errors) add up to $sm. These figures cannot all be right."
    elseif ev.id == "escalc"
        return "$passes passes are recorded against $cases R cases, so $(cases - passes) cases are not explained. The record says test assertions and R cases are counted differently, so this is not a per-case ratio." * (pp === nothing ? "" : " A Python record gives $pp passes for the same cases.")
    elseif ev.id == "reshape"
        return "The Julia record gives $passes passes for $cases R cases." * (pp !== nothing && pp != passes ? " The Python record gives $pp passes for the same $cases cases." : "") * " A count above the number of cases means the counts are not reconciled."
    elseif ev.id == "helpers"
        return "The record gives $cases R cases and no per-case pass count, only the word 'all'." * (pp === nothing ? "" : " The Python record gives $pp passes for the same cases, which is more than the number of cases.") * " No tolerance is recorded."
    elseif haskey(GAP_CASES, ev.id) && cases !== nothing && passes !== nothing && cases - passes > GAP_CASES[ev.id]
        return "$cases R cases are recorded and $passes matched, so $(cases - passes) are unmatched, but the gaps listed cover only $(GAP_CASES[ev.id]) case(s). $(cases - passes - GAP_CASES[ev.id]) unmatched case(s) are not accounted for." * (ev.id == "bias" ? " The record also says some of the cases are R errors and does not say whether they are inside the matched count." : "")
    end
    cases === nothing || passes === nothing ? "" : count_caveat(ev.rcases, ev.julia, ev.gaps)
end
# group-level label from the record alone (see the policy above)
const LIMITED_GROUPS = Set(["profile_ls", "permutest_ls", "llplot", "funnel", "forest", "qqnorm", "plot_rma", "radial", "plot_infl", "gosh", "plot_profile", "cumul_plots"])  # their cautions name a feature that is not implemented, or a case outside the stated agreement
function group_kind(ev::Ev)
    isempty(count_conflict(ev)) || return :unrec
    cases, passes = ev_counts(ev)
    (cases === nothing || passes === nothing) && return :recorded
    # a listed gap, a named limit or unmatched cases always show as gaps, with or without a tolerance
    (has_gaps(ev) || ev.id in LIMITED_GROUPS || passes < cases) && return :gaps
    has_tolerance(ev) ? :measured : :recorded
end
const SCOPE_NAMES = Set(["vif", "cumul"])   # the group record is not shown to be this function's own code, or its own cases are NOT VERIFIED
function ev_kind(name::AbstractString, ev::Ev)
    k = group_kind(ev)
    name in SCOPE_NAMES && (k = weaker(k, :scope))
    haskey(TEXTKIND, name) && (k = weaker(k, TEXTKIND[name] in (:none, :loose) ? :scope : TEXTKIND[name]))
    k
end
const DOC_NOTES = Dict(
    "read_metadat" => "The help text above writes the file name as <code>dat.&lt;name&gt;.csv</code>. In practice the file must be called <code>dat.bcg.csv</code> for the name <code>\"dat.bcg\"</code> or <code>\"bcg\"</code> (the prefix <code>dat.</code> is added once if it is missing; it is not doubled), as in the examples. This was read from the source code, not tested on this site.",
    "qqnorm" => "Called with only a fit, qqnorm uses R's default <code>envelope = true</code>, which Julia does not implement, so the call ends in a not-implemented error. Use <code>qqnorm(fit; envelope = false)</code>.",
)
glmm_notimpl() = (m = match(r"(\d+) not implemented", evx("glmm_methods").ev.julia); m === nothing ? "some" : m[1])
selmodel_notported() = (m = match(r"(\d+) not ported", evx("selmodel").ev.gaps); m === nothing ? "some" : m[1])
evx(id) = (ev = EVIDENCE[findfirst(e -> e.id == id, EVIDENCE)]; (c, p) = ev_counts(ev); (cases = c, passes = p, ev = ev))
const GROUP_CAUTION = Dict(
    "rma_uni" => "Of the $(evx("rma_uni").cases) R cases, $(evx("rma_uni").passes) matched, so $(evx("rma_uni").cases - evx("rma_uni").passes) are unmatched. The gaps listed name several causes (a flat likelihood, measure GEN, three unavailable options, GENQM) but do not say how many of the unmatched cases each one covers.",
    "profile_ls" => "Only $(evx("profile_ls").passes) of the $(evx("profile_ls").cases) cases matched. Julia's best fit is much worse than R's at extreme settings of the scale coefficient (see the gap text), so do not rely on this function; see Limitations.",
    "permutest_ls" => "Only $(evx("permutest_ls").passes) of the $(evx("permutest_ls").cases) cases matched, and the gap text gives how far the permutation p-values are off in the others; see Limitations.",
    "llplot" => "llplot with odds ratios differs from R by 1.3e-10 (relative). The records give no tolerance for the plot comparisons, so it cannot be said whether this case is counted among the matched cases. 'Matched' here therefore does not mean every case was within any stated tolerance. The record also lists some R cases as R errors and does not say whether reproducing an R error counts as a match.",
    "funnel" => "funnel for a multilevel model (funnel.mv) matches R only when R's sigma2 (not the REML optimum) is held fixed. With a free fit the difference is 2.5e-8. The records give no tolerance for the plot comparisons.",
    "forest" => "forest.mods2 differs from R by 3.7e-11 (absolute) because R's own fit is ill-conditioned, and it is the one case counted as unmatched ($(evx("forest").passes) of $(evx("forest").cases) matched). The records give no tolerance for the plot comparisons, so it is not clear why a difference this small counts as unmatched. Drawing a forest plot also needs the CairoMakie package (see Plots).",
    "qqnorm" => "In Julia the default call on a plain rma_uni fit (envelope=true, as in R) ends in a not-implemented error. The record says the envelope needs R's random draws. Use envelope=false. The recorded matches ($(evx("qqnorm").passes) of $(evx("qqnorm").cases)) do not say whether they used envelope=false, so they do not show that the default call works.",
    "plot_rma" => "qqplot=true is not implemented in Julia, although the record lists no unmatched case. Also, the records disagree on whether the multi-panel renderer is ready (see Plots).",
    "radial" => "The records disagree on whether the radial plot is ready to ship (see Plots), so the match of the recorded drawing steps does not show that the figure is usable.",
    "plot_infl" => "The records disagree on whether the multi-panel renderer is ready (see Plots), so the match of the recorded drawing steps does not show that the figure is usable.",
    "gosh" => "The records disagree on whether the multi-panel renderer is ready (see Plots). The random-subset option is not implemented. The match is recorded for an internal helper of gosh and plot.gosh, not for a function you can call by the R name.",
    "glmm" => "The gap sizes in this record are relative differences written as fractions of R's value: 0.73 means 73%, 1.02 means 102% and 35 means 3500%. Julia's match counts have no recorded tolerance. A Python record of the same cases counts far fewer within 1e-4 (see the comparison table), so 'match' here may use a looser rule; the record does not say.",
    "plot_profile" => "The recorded cases ($(evx("plot_profile").cases)) compare the data and shapes of the plot with R (the plot is re-drawn, not a pixel copy). They do not by themselves verify the profile computation behind it. The profile computation is recorded as matching R under profile.rma.uni and profile.rma.mv ($(evx("profile").passes) of $(evx("profile").cases) cases), but that record does not say these cases are the ones used for the plot. So the profile computation for plot.profile is not separately verified.",
    "profile" => "These $(evx("profile").cases) cases cover the profile computation. The plot made from a profile (plot.profile) is a separate record of $(evx("plot_profile").cases) cases; see that entry.",
)
const NAME_CAUTION = Dict(
    "vif" => "The only gap recorded for this group is the vif reestimate=TRUE cases on rma.mv. They belong to vif itself and are NOT VERIFIED, and no other vif case is itemised, so vif has no verified result of its own. The help text shown above covers only one of its methods (the one for rma.glmm fits).",
    "hatvalues" => "Caveat for rma.mv: the records disagree. The influence-family record lists rma.mv among its 446 cases, while the Limitations page says hatvalues and ranef for rma.mv are missing. A match with R for rma.mv hatvalues is not established.",
    "ranef" => "Caveat for rma.mv: the records disagree. One record lists ranef among the tested result methods, while the Limitations page says hatvalues and ranef for rma.mv are missing. A match with R for rma.mv ranef is not established.",
    "logLik" => "logLik was compared with R in one worked example only (Examples: pooling the BCG trials), not in the recorded test reports, where it is a group member that is not itemised.",
    "AIC" => "AIC was compared with R in one worked example only (Examples: pooling the BCG trials), not in the recorded test reports, where it is a group member that is not itemised.",
    "BIC" => "BIC is printed in one worked example (Examples: pooling the BCG trials) but was not compared with R there or in the recorded test reports, where it is a group member that is not itemised.",
    "deviance" => "deviance is printed in one worked example but was not itemised in the recorded test reports.",
    "fitstats" => "fitstats is listed in the recorded group. Its logLik and AIC values were compared with R in one worked example only (Examples: pooling the BCG trials), not in the recorded test reports.",
)
# wording fixes for recorded text (no number is changed)
function rw(s)
    s = string(s)
    s = replace(s, "match R on arm64 only" => "were compared with R on one arm64 machine only (other machines were not measured)")
    s = replace(s, "on the same arm64 machine only" => "on one arm64 machine only (other machines were not measured)")
    s
end
# plain meaning of relative gaps
function rel_units(s)
    s = string(s)
    s = replace(s, "IRR hart cor pval 35 (relative)" => "IRR hart cor pval 35 (relative difference of 35, meaning 3500%)")
    s = replace(s, "scaleX FALSE CM.AL vb 1.02" => "scaleX FALSE CM.AL vb 1.02 (relative difference of 102%)")
    s = replace(s, "UM.FS pval gap 0.73" => "UM.FS pval gap 0.73 (relative difference of 73%)")
    s = replace(s, "CM.EL QE.Wld 0.39, and 1.6e14 on" => "CM.EL QE.Wld 0.39 (39%), and 1.6e14 (a relative difference of 1.6e16%; the values are not comparable) on")
    s = replace(s, "se up to 0.10 relative" => "se up to 0.10 relative (10%)")
    rw(s)
end

kind_counts_html() = join(["<strong>$(count(==(k), values(KIND)))</strong> $(esc(STATUS_LABEL[k]))" for k in (:measured, :recorded, :gaps, :unrec, :scope, :loose, :none)], "; ")
# looser tolerances named in the records (group id, token that must appear in that group's record text)
const LOOSER = [("influence_w4", "rtol 1e-4"), ("profile", "rtol 1e-5"), ("print", "5e-3"), ("rma_mv", "9e-4")]
function looser_tolerance_list()
    items = String[]
    for (id, tok) in LOOSER
        ev = EVIDENCE[findfirst(e -> e.id == id, EVIDENCE)]
        occursin(tok, ev.julia * " " * ev.gaps) || warn!("looser tolerance '$tok' is not in the record of group $id")
        push!(items, "<strong>$(esc(ev.title))</strong> ($(esc(tok)))")
    end
    join(items, "; ") * "."
end

function ev_block(ev::Ev, name::AbstractString = "")
    gaps = isempty(ev.gaps) ? "none recorded in the report" : esc(rw(ev.gaps))
    s = """<dl class="ev">
<dt>Group</dt><dd>$(esc(ev.title))</dd>
<dt>R reference cases</dt><dd>$(esc(ev.rcases))</dd>
<dt>Matched by Julia</dt><dd>$(esc(ev.julia))</dd>
<dt>Unmatched, measured gap</dt><dd>$(gaps)</dd>
<dt>Source</dt><dd><code>$(esc(ev.source))</code></dd>
</dl>"""
    cc = count_conflict(ev)
    isempty(cc) || (s *= "\n<p class=\"notice\"><strong>$(esc(NOT_RECONCILED))</strong> $(esc(cc))</p>")
    any(p -> occursin(p, ev.gaps), UNBACKED) && (s *= "\n<p class=\"notice\">The causes named in the gap text above (for example an optimiser stopping early, an exact Hessian, or Julia being closer to the exact value) are the report's own explanations. This site shows no check of them, so read them as unconfirmed.</p>")
    haskey(GROUP_CAUTION, ev.id) && (s *= "\n<p class=\"notice\">$(esc(GROUP_CAUTION[ev.id]))</p>")
    haskey(NAME_CAUTION, name) && (s *= "\n<p class=\"notice\">$(esc(NAME_CAUTION[name]))</p>")
    if !isempty(ev.note)
        if occursin("W4Influence", ev.note)
            name in INFLUENCE_NAMES && (s *= "\n<p class=\"note\">$(esc(INFLUENCE_NOTE))</p>")
        else
            s *= "\n<p class=\"note\">$(esc(ev.note))</p>"
        end
    end
    s
end

# ---------------------------------------------------------------- cross-port block (data: shared/cross.json, built by shared/build_cross.py)
const CROSS = let f = joinpath(SHARED, "cross.json"); isfile(f) ? JSON.parsefile(f) : nothing; end

# The Julia status words in the shared table's detail line come from an older rule; recompute them from the one policy here.
jl_group_label(title) = (i = findfirst(e -> e.title == title, EVIDENCE); i === nothing ? nothing : STATUS_LABEL[group_kind(EVIDENCE[i])])
relabel_detail(detail, jl) = jl === nothing ? string(detail) : replace(string(detail), r"Julia is [^.]*\." => "Julia is $(jl).")

function rec_cells(r)
    r === nothing && return ("(no export)", "", "", "", "")
    (r["status_label"], r["group"], r["rcases"], r["result"], r["gaps"])
end

function cross_table_html()
    io = IOBuffer()
    println(io, "<h2>Python and Julia compared</h2>")
    CROSS === nothing && (println(io, "<p class=\"note\">shared/cross.json is not built yet.</p>"); return String(take!(io)))
    npairs = length(CROSS["pairs"]); nd = count(p -> p["flag"] == "DIFFER", CROSS["pairs"]); nn = count(p -> p["flag"] == "NOT COMPARABLE", CROSS["pairs"]); nsm = count(p -> p["flag"] == "SAME", CROSS["pairs"])
    println(io, "<p>One row per pair of test groups that describe the same R function(s) in the Python and Julia packages. Both are compared with the same R metafor 5.3-4 (pinned commit 0031b3e). Rows are marked DIFFER wherever the two reports give different numbers; nothing is averaged or smoothed. The same table is on the Python site. Pairs: $npairs. Of these, $nd are marked DIFFER, $nn are NOT COMPARABLE (the two reports cannot be compared by number) and $nsm are marked SAME. These counts are computed from the table below.</p>")
    println(io, "<p class=\"notice\"><strong>What DIFFER and SAME mean.</strong> DIFFER means the two reports give different counts or figures. Often the two test suites simply count cases differently (a difference of one or two is of this kind); that alone is not evidence that the two packages return different answers. SAME means only that the two recorded counts are equal. It does not mean the two reports describe the same set of functions, the same tolerance, or the same test environment, and it does not mean the match is good: read the status, the group and the detail line in the same row. Where the two reports divide the functions into different groups, a DIFFER can come from the different groupings alone. Also, a count of R cases that includes cases counted under other groups (as in the utilities row) cannot be compared with a narrower count. $(esc(NOT_RECONCILED)) Every row that is not SAME is marked this way, and none of these counts is a match count.</p>")
    println(io, "<table class=\"ref\"><thead><tr><th>Python group</th><th>Julia group</th><th>R cases (Py / Jl)</th><th>Matched (Py / Jl)</th><th>Numbers</th></tr></thead><tbody>")
    for p in CROSS["pairs"]
        println(io, "<tr><td>", esc(p["py_group"]), "<br><span class=\"small\">", esc(p["names"]), "</span></td><td>", esc(p["jl_group"]), "</td><td>", esc(p["py_rcases"]), "<br>", esc(p["jl_rcases"]), "</td><td>", esc(p["py_result"]), "<br>", esc(p["jl_result"]), "</td><td><strong>", esc(p["flag"]), "</strong><br><span class=\"small\">", esc(relabel_detail(p["flag_detail"], jl_group_label(p["jl_group"]))), "</span>", (p["flag"] != "SAME" ? "<br><span class=\"small\"><strong>Counts not reconciled.</strong></span>" : ""), (occursin(r"[1-9]\d* fail", string(p["py_result"])) ? "<br><span class=\"small\">The Python record lists failing assertions; read it before taking SAME as agreement.</span>" : ""), "</td></tr>")
    end
    println(io, "</tbody></table>")
    String(take!(io))
end

function cross_block(lang::String, name::String)
    io = IOBuffer()
    println(io, "<h2>Compared with Python</h2>")
    println(io, "<p class=\"small\">Python: <code>import metafor</code>. Julia: <code>using Metafor</code> (start Julia with <code>julia --project=.</code> in the project folder; see <a href=\"../getting-started.html\">Getting started</a>).</p>")
    CROSS === nothing && (println(io, "<p class=\"note\">shared/cross.json is not built yet.</p>"); return String(take!(io)))
    ent = get(CROSS["by_name"], lang * ":" * name, nothing)
    if ent === nothing || isempty(ent["counterparts"])
        println(io, "<p>There is no function for the same R function in the ", lang == "jl" ? "Python" : "Julia", " package at build time.</p>")
        return String(take!(io))
    end
    println(io, "<table class=\"ref\"><thead><tr><th></th><th>Python (<code>", esc(join(ent["py_names"], ", ")), "</code>)</th><th>Julia (<code>", esc(join(ent["jl_names"], ", ")), "</code>)</th></tr></thead><tbody>")
    for (lab, key) in (("Status", "status_label"), ("Group", "group"), ("R reference cases", "rcases"), ("Matched by Julia", "result"), ("Unmatched, measured gap", "gaps"))
        println(io, "<tr><th>", lab, "</th><td>", esc(ent["py"] === nothing ? "" : (key == "status_label" ? "As labelled on the Python site: " : "") * rel_units(ent["py"][key])), "</td><td>", esc(ent["jl"] === nothing ? "" : (key == "status_label" && haskey(KIND, name) ? STATUS_LABEL[KIND[name]] : rel_units(ent["jl"][key]))), "</td></tr>")
    end
    println(io, "</tbody></table>")
    println(io, "<p class=\"", ent["flag"] == "SAME" ? "note" : "notice", "\"><strong>Numbers: ", esc(ent["flag"]), ".</strong> ", esc(relabel_detail(ent["flag_detail"], haskey(KIND, name) ? STATUS_LABEL[KIND[name]] : nothing)), "</p>")
    for (sd, lbl) in (("py", "Python"), ("jl", "Julia"))
        ent[sd] === nothing && continue
        gid = string(get(ent[sd], "group_id", ""))
        c = sd == "jl" ? (let evs = filter(x -> x.id == gid, EVIDENCE); isempty(evs) ? "" : count_conflict(evs[1]) end) : count_caveat(ent[sd]["rcases"], ent[sd]["result"], ent[sd]["gaps"])
        isempty(c) || println(io, "<p class=\"notice\"><strong>", esc(NOT_RECONCILED), "</strong> ", esc(c), "</p>")
        sd == "jl" && haskey(GROUP_CAUTION, gid) && println(io, "<p class=\"notice\">", esc(GROUP_CAUTION[gid]), "</p>")
    end
    println(io, "<p>R-comparison source (the same lines are shown on both sites):</p><pre class=\"out\">", esc(join(ent["source"], "\n\n")), "</pre>")
    String(take!(io))
end

# ---------------------------------------------------------------- function pages
function function_page!(e::Export, refs, prim, status, ev, section)
    io = IOBuffer()
    kindlabel = e.istype ? "Type" : "Function"
    println(io, "<p class=\"crumb\"><a href=\"index.html\">Reference</a> / $(kindlabel)</p>")
    println(io, "<h1><code>", esc(e.name), "</code></h1>")
    haskey(FUNC_INTRO, e.name) && println(io, "<div class=\"plainbox\"><p><strong>In plain words.</strong> ", FUNC_INTRO[e.name], "</p></div>")
    println(io, "<h2>Signature</h2>")
    if e.istype
        println(io, "<pre class=\"sig\">", esc(e.typeinfo), "</pre>")
    elseif e.isfun
        if isempty(e.sigs)
            println(io, "<p>No method signature other than the keyword-only stub was found in the module.</p>")
        else
            println(io, "<pre class=\"sig\">", join(esc.(e.sigs), "\n"), "</pre>")
        end
    else
        println(io, "<pre class=\"sig\">", esc(e.typeinfo), "</pre>")
    end
    println(io, "<h2>Documentation</h2>")
    if e.doc === nothing
        println(io, "<p class=\"note\">This name has no built-in help text (docstring) yet.</p>")
    else
        println(io, "<div class=\"docstring\">", e.doc, "</div>")
    end
    haskey(DOC_NOTES, e.name) && println(io, "<p class=\"note\"><strong>Note.</strong> ", DOC_NOTES[e.name], "</p>")
    println(io, "<h2>R metafor</h2>")
    if isempty(refs)
        if NAMEMAP[e.name]["r_class"] !== nothing
            println(io, "<p>Julia type for the R class <code>", esc(NAMEMAP[e.name]["r_class"]), "</code>. There is no R function of this name.</p>")
        else
            println(io, "<p>No R function of this name. This is a name that exists only on the Julia side (a result container, a plot-layout function or a helper). You rarely call it directly.</p>")
        end
    else
        rn = unique([r.rname for r in refs])
        shown = join(["<code>$(esc(x))</code>" for x in first(rn, 12)], ", ") * (length(rn) > 12 ? " and $(length(rn) - 12) more" : "")
        println(io, "<p>R name(s): ", shown, ".</p>")
        println(io, "<p>For what each argument means, see R's own help page for <code>", esc(prim.rd), "</code>: <a href=\"https://wviechtb.github.io/metafor/reference/", esc(prim.rd), ".html\">wviechtb.github.io/metafor</a>. This site does not copy R's help text yet, and that link points to an outside website that was not checked automatically.</p>")
        println(io, "<p>pkgdown section: <a href=\"index.html#$(slug(section))\">$(esc(section))</a> (R metafor <code>_pkgdown.yml</code>, pinned commit 0031b3e; the same assignment is used on the Python site).</p>")
        println(io, "<p>R metafor is by Wolfgang Viechtbauer, GPL (>= 2). The Julia version translates it and may differ in defaults and options; see Limitations.</p>")
    end
    println(io, "<h2>Measured against R</h2>")
    if status == :measured
        kind = KIND[e.name]
        expl = Dict(
            :measured => "The group's record has a tolerance, an R case count at or above the matched count, and no listed gaps.",
            :gaps => "The group's record has an R case count and matched cases, but it lists gaps, or the cautions below name something that is not available.",
            :recorded => "The group's record says the cases matched R metafor 5.3-4, but it gives no tolerance or no usable case count, so it does not say how close the agreement is.",
            :unrec => NOT_RECONCILED * " The details are below.",
            :scope => "The group has a recorded comparison against R metafor 5.3-4, but the record is not shown to describe this function's own code, or this function's own cases are NOT VERIFIED (see below).")
        println(io, statusbox(kind, "<p><strong>Status: $(esc(STATUS_LABEL[kind]))</strong>. $(esc(expl[kind])) This is the same label as on the Reference index, the Compared with R page and the Verification page.</p>"))
        println(io, ev_block(ev, e.name))
        println(io, "<p class=\"note\">These figures are for the whole group of $(length(ev.names) + length(ev.loose)) names tested together (the Group line above); they are not a count for this function alone. See <a href=\"../verification.html#$(ev.id)\">this group on the Verification page</a>.</p>")
    elseif status == :loose
        println(io, statusbox(status, "<p><strong>Status: $(esc(STATUS_LABEL[:loose]))</strong>.</p>"))
        println(io, ev_block(ev, e.name))
        println(io, "<p class=\"note\">This name is listed as a member of the group above (the group has $(length(ev.names) + length(ev.loose)) names), but the report gives it no figures of its own. Read the group figures as context, not as a claim about this function.</p>")
    else
        println(io, statusbox(status, "<p><strong>Status: $(esc(STATUS_LABEL[:none]))</strong> (not yet compared with R). No comparison with R is on record for this name. It does not mean the function is wrong; it means nobody has checked.</p>" * (haskey(NV_NOTES, e.name) ? "<p>" * esc(NV_NOTES[e.name]) * "</p>" : "")))
    end
    print(io, cross_block("jl", e.name))
    io |> take! |> String
end

# ---------------------------------------------------------------- Getting started: real calls, run at build time
const READING = Dict{String,String}()
const SNIPPETS = [
    ("Load the package", "This loads the package from your own copy of the project folder. The dot in <code>using .Metafor</code> means \"use the module I just loaded from my own files\", not one installed from Julia's package list.",
     raw"""include("src/Metafor.jl")
using .Metafor"""),
    ("Effect sizes with escalc", "Six invented two-by-two tables, typed here for the example (not a published dataset).",
     raw"""ai = [6, 18, 3, 14, 25, 9];  bi = [94, 102, 87, 96, 175, 86]
ci = [14, 15, 12, 10, 18, 20];  di = [86, 105, 78, 100, 182, 75]
dat = escalc("RR"; ai=ai, bi=bi, ci=ci, di=di)
dat"""),
    ("Random-effects model", "rma_uni with the REML estimator. The printed text follows R's layout.",
     raw"""fit = rma_uni(dat.yi, dat.vi; method="REML")
fit"""),
    ("Confidence intervals and predictions", "confint gives confidence intervals for the heterogeneity measures tau^2, tau, I^2 and H^2; predict gives the predicted average effect, and transf=exp turns the log risk ratio back into a plain risk ratio.",
     raw"""print(rtext(confint(fit)))
print(rtext(predict(fit; transf=exp)))"""),
    ("A meta-regression", "A meta-regression adds a moderator (a study-level variable that might explain differences between studies). One invented moderator, x, is passed as a one-column matrix.",
     raw"""x = [10.0, 20, 30, 40, 50, 60]
fm = rma_uni(dat.yi, dat.vi; mods=reshape(x, :, 1))
fm"""),
    ("Publication-bias and sensitivity helpers", "regtest is a regression test for funnel-plot asymmetry. Its result comes back as a lookup table (a Julia Dict) in which each value is read by the name R uses, such as \"pval\". The numbers are rounded to four decimals here for readability.",
     raw"""rt = regtest(fit)
(zval = round(rt["zval"]; digits=4), pval = round(rt["pval"]; digits=4))"""),
    ("A forest plot layout", "forest(fit) is meant to draw a forest plot. Drawing needs the separate plotting package CairoMakie (run using CairoMakie first; install it once with Pkg.add(\"CairoMakie\") in the same project). CairoMakie was not available when this page was built, so the call returned only the numbers that position the plot (axis limits, row positions, labels), and printed the warning shown below. The warning is expected here; it is not an error.",
     raw"""layout = forest(fit)
keys(layout)"""),
]

function run_snippets()
    sandbox = Module(:GettingStarted)
    Core.eval(sandbox, :(const Metafor = Main.Metafor))
    cd(REPO)
    results = []
    for (title, text, code) in SNIPPETS
        if startswith(code, "include(")
            # already loaded by this generator; show the call but do not load twice
            push!(results, (title, text, code, "(No output. If loading worked you see no message.)"))
            Core.eval(sandbox, :(using ..Metafor))
            continue
        end
        out = IOBuffer(); logbuf = IOBuffer()
        ok = true
        try
            val = nothing
            logger = SimpleLogger(logbuf, Logging.Warn)
            pipe = Pipe(); Base.link_pipe!(pipe; reader_supports_async = true, writer_supports_async = true)
            reader = @async read(pipe.out, String)
            with_logger(logger) do
                redirect_stdout(pipe) do
                    for ex in Meta.parseall(code).args
                        ex isa LineNumberNode && continue
                        val = Core.eval(sandbox, ex)
                    end
                end
            end
            close(pipe.in)
            printed = fetch(reader)
            print(out, printed)
            lastex = last(filter(x -> !(x isa LineNumberNode), Meta.parseall(code).args))
            if val !== nothing && !(lastex isa Expr && lastex.head == :(=))
                ioshow = IOBuffer(); show(ioshow, MIME("text/plain"), val)
                print(out, String(take!(ioshow)))
            end
        catch e
            ok = false
            warn!("Getting started snippet '$title' failed: $(sprint(showerror, e))")
            print(out, "ERROR: ", sprint(showerror, e))
        end
        text_out = rstrip(String(take!(out)))
        lg = strip(String(take!(logbuf)))
        isempty(lg) || (text_out *= "\n\n[logged warning]\n" * replace(lg, REPO * "/" => ""))
        push!(results, (title, text, code, text_out))
        rd = getting_started_reading(title, sandbox)
        isempty(rd) || (READING[title] = rd)
    end
    results
end

# ---------------------------------------------------------------- plot status
const PLOT_NAMES = ["forest", "forest_trace", "forest_default_trace", "forest_cumul_trace", "funnel", "funnel_trace", "funnel_default_trace",
    "radial", "labbe", "baujat", "llplot", "qqnorm", "regplot", "addpoly_default", "addpoly_rma", "addpoly_predict",
    "plot_rma", "plot_infl", "plot_gosh", "plot_cumul", "plot_profile"]

# cut at a word boundary, never mid-word
function clip_words(s::AbstractString, n::Int)
    length(s) <= n && return String(s)
    cut = s[1:prevind(s, n + 1)]
    m = findlast(' ', cut)
    String(m === nothing ? cut : cut[1:prevind(cut, m)]) * " ..."
end
# Julia type dumps such as @NamedTuple{xlim::Vector{Float64}, ...} become a plain description
function smoke_type(v)
    t = replace(string(typeof(v)), "Main.Metafor." => "")
    if startswith(t, "@NamedTuple")
        fields = [m.captures[1] for m in eachmatch(r"(\w+)::", t)]
        return "a plot layout (a set of named values: " * join(first(fields, 4), ", ") * (length(fields) > 4 ? ", and $(length(fields) - 4) more" : "") * ")"
    end
    "<code>" * esc(clip_words(t, 70)) * "</code>"
end

function smoke(fn, fit)
    try
        buf = IOBuffer()
        v = with_logger(SimpleLogger(buf, Logging.Warn)) do
            redirect_stdout(devnull) do
                getfield(M, Symbol(fn))(fit)
            end
        end
        lg = strip(String(take!(buf)))
        lg = isempty(lg) ? "" : " Logged: " * replace(first(split(lg, "\n"), 1)[1], r"@ .*" => "")
        "Called with one rma_uni fit: returned " * smoke_type(v) * "." * esc(plain(lg))
    catch e
        msg = replace(first(split(sprint(showerror, e), "\n")), "NotImplementedInPort" => "not-implemented error")
        "Called with one rma_uni fit: error, <code>$(esc(clip_words(plain(msg), 160)))</code> $(occursin("not-implemented", msg) ? "(this form of the call is not implemented in Julia)" : "(needs other arguments or input not built here)")."
    end
end


# ---------------------------------------------------------------- worked examples (data: examples/*.json)
const EXDIR = joinpath(ROOT, "examples")
const EXORDER = ["escalc-rr-bcg", "rma-reml-confint-predict-bcg", "rma-moderators-bcg", "escalc-smd-normand", "leave1out-bcg", "regtest-ranktest-bcg"]

function load_examples()
    out = Dict{String,Any}[]
    for id in EXORDER
        f = joinpath(EXDIR, id * ".json")
        if !isfile(f); warn!("example spec missing: $f"); continue; end
        d = JSON.parsefile(f)
        d["id"] == id || warn!("example $f has id $(d["id"])")
        push!(out, d)
    end
    for f in sort(readdir(EXDIR)); endswith(f, ".json") && !(f[1:end-5] in EXORDER) && warn!("example spec $f is not in EXORDER"); end
    out
end

# What the record says about running R code for this page: decided from the record's own words, never typed per page.
function r_run_state(d)
    txt = string(d["r_source"], " ", join(d["not_verified"], " "), " ", get(d, "notes", ""))
    notrun = occursin("No R call was made", string(d["r_source"])) && !occursin(r"live (run|fit|R)|run as written|reproduced with a local R", txt)
    notrun ? :notrun : (occursin("5.0-1", txt) ? :ran501 : :unknown)
end
function r_run_sentence(d)
    st = r_run_state(d)
    st == :notrun ? "R was not run for this page: no R call was made, and the R output block is stored metafor 5.3-4 reference output (the installed R has metafor 5.0-1, so it could not reproduce it); the R column is not a re-run" :
    st == :ran501 ? "the R code on this page was run only on metafor 5.0-1 (the version installed on the build machine, used as a cross-check), not on the reference version 5.3-4; the R numbers are stored 5.3-4 reference output" :
    "the record does not say which version of R metafor ran the R code on this page (see the R source below)"
end
exnum(x) = x isa Real
prov_of(r) = string(get(r, "r_provenance", ""))
# The example status policy, computed from the example record itself (the spec's "status" field must agree; check.jl compares them).
# "measured" only if every row has a numeric difference against a full-precision 5.3-4 value, R code was not run only on an older version, and nothing is listed NOT VERIFIED.
function example_policy(d)
    rows = d["comparison"]; n = length(rows); reasons = String[]
    nnum = count(r -> get(r, "abs_diff_julia", nothing) isa Real, rows)
    nnum < n && push!(reasons, "$(n - nnum) of $n row(s) have no numeric difference")
    nround = count(r -> occursin("rounded", prov_of(r)), rows)
    nround > 0 && push!(reasons, "$nround of $n rows compare only with the values R printed (rounded), so agreement beyond that rounding is not checked")
    nother = count(r -> !startswith(prov_of(r), "5.3-4"), rows)
    nother > 0 && push!(reasons, "$nother of $n rows have no R 5.3-4 value")
    occursin("5.0-1", d["r_source"] * join(d["not_verified"], " ")) && push!(reasons, r_run_sentence(d))
    nv = [x for x in d["not_verified"] if !skip_nv(x)]
    isempty(nv) || push!(reasons, "$(length(nv)) item(s) are listed below as NOT VERIFIED")
    (isempty(reasons) ? :measured : :partly, reasons)
end
exbadge(d) = example_policy(d)[1] == :measured ? "<span class=\"badge ok\">measured</span>" : "<span class=\"badge partial\">partly measured</span>"
function exfmt(x)
    x === nothing && return "NOT VERIFIED"
    x isa AbstractVector && return length(x) <= 3 ? "[" * join(string.(x), ", ") * "]" : "[" * join(string.(x[1:3]), ", ") * ", ... (" * string(length(x)) * " values)]"
    string(x)
end
const EXCOLS = Dict("quantity" => "Quantity", "r" => "R", "python" => "Python", "julia" => "Julia", "r_provenance" => "R provenance", "r_precision" => "R precision", "r_5_0_1_live" => "R 5.0-1 live cross-check (not 5.3-4)",
                    "abs_diff_python" => "abs diff, Python", "abs_diff_julia" => "abs diff, Julia")
excol(k) = get(EXCOLS, k, replace(replace(replace(k, "_" => " "), "python" => "Python"), "julia" => "Julia"))

# true only when every comparison row is backed by an R 5.3-4 value
all534(d) = all(r -> startswith(string(get(r, "r_provenance", "")), "5.3-4"), d["comparison"])

function example_page!(d)
    io = IOBuffer()
    meas = example_policy(d)[1] == :measured
    id = d["id"]
    plain_title, what, glkeys = get(EXPLAIN, id, (d["title"], "", String[]))
    println(io, "<p class=\"crumb\"><a href=\"index.html\">Examples</a></p>")
    println(io, "<h1>", esc(plain_title), "</h1>")
    println(io, "<p class=\"small\">Technical title: ", esc(d["title"]), "</p>")
    println(io, "<p>", exbadge(d), "</p>")
    isempty(what) || println(io, "<div class=\"plainbox\"><p><strong>In plain words.</strong> ", esc(what), "</p><p><strong>Terms used on this page.</strong></p>", glossary(glkeys), "</div>")
    println(io, "<p class=\"lead\">", esc(d["intro"]), "</p>")
    println(io, "<p>R functions: <code>", esc(d["r_functions"]), "</code></p>")
    println(io, "<h2>Data</h2><p>", esc(d["data_access"]), "</p>")
    println(io, "<p class=\"note\">No dataset rows are shown or bundled on this site. The code loads the data the way you would, and only results are shown. The export steps are explained once under <a href=\"index.html#getting-the-data\">Getting the data</a> on the Examples page.</p>")
    println(io, "<h2>R code</h2><pre class=\"code\">", esc(d["r_code"]), "</pre>")
    println(io, "<h2>Julia code</h2><pre class=\"code\">", esc(d["julia_code"]), "</pre>")
    haskey(CODENOTE, id) && println(io, "<p class=\"gloss\">", CODENOTE[id], "</p>")
    println(io, "<h2>Output</h2>")
    println(io, "<h3>R</h3><p class=\"small\">", esc(get(d, "r_output_label", "R text as recorded in the example file; read the Status section for what version produced it")), "</p><pre class=\"out\">", esc(d["r_output"]), "</pre>")
    println(io, "<h3>Python</h3><pre class=\"out\">", esc(d["python_output"]), "</pre>")
    println(io, "<h3>Julia</h3><pre class=\"out\">", esc(d["julia_output"]), "</pre>")
    rd = reading(d)
    isempty(rd) || println(io, "<h2>Reading this</h2><p class=\"reading\">", esc(rd), "</p>")
    println(io, "<h2>Comparison with R</h2>")
    cols = ["quantity", "r", "r_provenance", "python", "abs_diff_python", "julia", "abs_diff_julia"]
    extra = String[]
    for r in d["comparison"], k in keys(r); (k in cols || k in extra) || push!(extra, k); end
    sort!(extra); cols = vcat(cols, extra)
    println(io, "<p>The provenance column says where each R value comes from. Absolute differences are |value - R value|: a very small number means the two agree to nearly every digit, while a larger one is explained in the largest-difference line below when R printed its value rounded. Where a quantity is a vector, the first values are shown and the difference is the maximum over all of them. $(esc(diff_sentence(d)))</p>")
    println(io, "<table class=\"ref\"><thead><tr>", join(["<th>$(esc(excol(c)))</th>" for c in cols]), "</tr></thead><tbody>")
    for r in d["comparison"]
        println(io, "<tr>", join(["<td>$(c == "quantity" ? "<code>" * esc(r[c]) * "</code>" : esc(exfmt(get(r, c, "")))) </td>" for c in cols]), "</tr>")
    end
    println(io, "</tbody></table>")
    println(io, "<h2>Status</h2>")
    why = example_policy(d)[2]
    rsrc = "<details><summary>Source of the R values, as recorded</summary><p>" * esc(d["r_source"]) * "</p></details>"
    if meas
        println(io, statusbox(:measured, "<p><strong>Measured.</strong> Every value in the table was compared with R metafor 5.3-4 reference output at full precision, and nothing is listed as NOT VERIFIED.</p>" * rsrc))
    else
        println(io, statusbox(:loose, "<p><strong>Partly measured.</strong> The values in the table were compared with R metafor 5.3-4 reference output (stored output of that version). It is not marked measured because: " * join(["<br>- " * esc(r) for r in why], "") * "</p>" * rsrc))
    end
    nvitems = [x for x in d["not_verified"] if !skip_nv(x)]
    if !isempty(nvitems)
        println(io, "<div class=\"status-nv\"><p><strong>NOT VERIFIED</strong> (not yet compared with R):</p><p class=\"small\">", esc(NV_DEF), "</p><ul>", join(["<li>$(esc(x))$(nvgloss(x))</li>" for x in nvitems]), "</ul></div>")
    end
    println(io, "<h2>Notes</h2><details><summary>Technical notes, as recorded</summary><p>", esc(d["notes"]), "</p></details>")
    println(io, "<p class=\"small\">metafor is by Wolfgang Viechtbauer (GPL-2.0-or-later); see the notice at the foot of the page.</p>")
    write_page!("examples/$(d["id"]).html", plain_title, String(take!(io)); root = "../", verbatim = true)
end

function examples_pages!()
    exs = load_examples()
    io = IOBuffer()
    println(io, "<h1>Examples</h1>")
    println(io, "<p class=\"lead\">Worked examples for metafor for Julia. Each page shows the same analysis in R, Python and Julia, so you can see how closely the answers agree (the table on each page gives the differences). If you only use Julia, read the Julia code and the Julia output, then the \"Reading this\" paragraph.</p>")
    println(io, "<p>Each page compares Julia's answers with the original R package. The table at the bottom of each page lists how far Julia and Python are from R (the absolute difference). A very small number means they agree to nearly every digit. Where R printed a value to only 2 or 4 decimals (the table's provenance column says \"printed text (rounded)\"), a larger difference is R's rounding and not a difference in the computation. A page is marked <strong>measured</strong> only when every row has a full-precision R metafor 5.3-4 value, the R code was run on 5.3-4 itself, and nothing is listed as NOT VERIFIED; otherwise it is marked <strong>partly measured</strong>, and its Status section lists the reasons. The R output shown on each page is stored reference output of 5.3-4 or, where the page says so, a run of an older R (5.0-1) that was installed on the build machine; it is not a fresh run of 5.3-4. $(esc(NV_DEF))</p>")
    println(io, "<h2 id=\"getting-the-data\">Getting the data</h2>")
    println(io, "<div class=\"notice\"><p><strong>Before you can run an example you need R once.</strong> No dataset is bundled with this package, and Julia cannot fetch the datasets by itself, so each example needs a CSV file exported from R's metadat package (R is free, from r-project.org; then <code>install.packages(\"metadat\")</code> in R). If you do not use R at all, the <a href=\"../getting-started.html\">Getting started</a> page runs from start to finish with numbers typed into the code and needs no data file; the examples can still be read for their output and their comparison with R.</p></div><p>Only Getting started uses numbers typed on the page itself. The examples below use datasets from R's metadat package. The pages show outputs recorded earlier; to regenerate an example yourself you need R with the metadat package installed (to export the data file) as well as Julia.</p>")
    println(io, "<p>No dataset is bundled. The pages use datasets from R's metadat package (for example <code>dat.bcg</code>). Export a dataset once from R, then load the CSV file in Julia:</p><pre class=\"code\">write.csv(metadat::dat.bcg, \"export/dat.bcg.csv\", row.names = FALSE)   # in R, once\nbcg = read_metadat(\"dat.bcg\"; dir = \"export\")                            # in Julia</pre><p class=\"small\">The Julia code on every page starts with <code>using Metafor</code>; that works when Julia was started with <code>julia --project=.</code> inside the project folder (see <a href=\"../getting-started.html\">Getting started</a>), and not from other folders. Some pages use a different folder name (for example metadat-csv); any folder works as long as the code and the CSV file agree. read_metadat is this package's function for reading such a CSV file; metadat is R's package of datasets.</p>")
    println(io, "<table class=\"ref\"><thead><tr><th>Example</th><th>R functions</th><th>Status</th></tr></thead><tbody>")
    for d in exs
        pt = get(EXPLAIN, d["id"], (d["title"], "", String[]))[1]
        println(io, "<tr><td><a href=\"$(d["id"]).html\">$(esc(pt))</a><br><span class=\"small\">$(esc(d["title"]))</span></td><td><code>$(esc(d["r_functions"]))</code></td><td>$(exbadge(d))</td></tr>")
    end
    println(io, "</tbody></table>")
    write_page!("examples/index.html", "Examples", String(take!(io)); root = "../")
    for d in exs; example_page!(d); end
    length(exs)
end

# ---------------------------------------------------------------- main
function main()
    rm(BUILD; recursive = true, force = true)
    mkpath(joinpath(BUILD, "assets")); mkpath(joinpath(BUILD, "reference")); mkpath(joinpath(BUILD, "news")); mkpath(joinpath(BUILD, "examples"))

    exports = collect_exports()
    nfun = count(e -> e.isfun, exports); ntype = count(e -> e.istype, exports); ndoc = count(e -> e.doc !== nothing, exports)
    _unused, fun_rows = load_contract()
    measured, loose = evidence_for(exports)
    NEXPORTS[] = length(exports)

    # name collisions on case-insensitive file systems
    seen = Dict{String,String}()
    for e in exports
        f = lowercase(fname(e.name, e.istype))
        haskey(seen, f) && warn!("file name collision on a case-insensitive file system: $(e.name) vs $(seen[f])")
        seen[f] = e.name
    end

    # sections: from the shared name map
    chk = sort(String.(split(read(joinpath(SHARED, "exports-jl.txt"), String))))
    chk == sort([e.name for e in exports]) || warn!("shared/exports-jl.txt differs from the exports of this build; refresh shared/exports-jl.txt and run shared/build_shared.py")
    sec_of = Dict{String,String}()
    prim_of = Dict{String,Any}(); refs_of = Dict{String,Vector{RRef}}()
    for e in exports
        refs = r_refs(e.name); refs_of[e.name] = refs
        prim_of[e.name] = primary(e.name, refs)
        s = get(NAMEMAP, e.name, nothing)
        sec_of[e.name] = e.name in DATA_TYPES ? DATA_SECTION[1] : (s === nothing || s["section"] === nothing) ? JULIA_SECTION[1] : string(s["section"])
    end

    # function pages
    nmeas = 0; nloose = 0; nnv = 0
    status_of = Dict{String,Symbol}()
    # wording-based label of each Compared with R entry, folded into the one label per Julia name (extra_pages.jl)
    for ce in _xp_load_comparison()
        ce["native_name"] === nothing && continue
        k = _xp_text_kind(string(ce["match_with_R"]))
        for c in _xp_natives(string(ce["native_name"]))
            TEXTKIND[c] = haskey(TEXTKIND, c) ? weaker(TEXTKIND[c], k) : k
        end
    end
    for e in exports
        st = haskey(measured, e.name) ? :measured : haskey(loose, e.name) ? :loose : :none
        status_of[e.name] = st
        st == :measured ? (nmeas += 1) : st == :loose ? (nloose += 1) : (nnv += 1)
        ev = st == :measured ? measured[e.name] : st == :loose ? loose[e.name] : nothing
        KIND[e.name] = st == :measured ? ev_kind(e.name, ev) : st
        body = function_page!(e, refs_of[e.name], prim_of[e.name], st, ev, sec_of[e.name])
        write_page!("reference/" * fname(e.name, e.istype), e.name, body; root = "../")
    end

    # reference index
    io = IOBuffer()
    println(io, "<h1>Reference</h1>")
    println(io, "<p>Every function and result type in the package ($(length(exports)) in all: $(nfun) functions and $(ntype) types, of which $(count(e -> e.name in DATA_TYPES, exports)) are data types listed last), grouped as in R's metafor documentation. Click a name to see how to call it. Each name is listed once, in the section of its main R topic; a section near the end holds names that have no R counterpart, and the last section, Data types, holds the building blocks that hold your data.</p>")
    println(io, "<div class=\"notice\"><p><strong>Key to the Status column.</strong> The colour is always backed by words.</p><ul>",
        "<li>$(badge(:measured)): the group's record has a tolerance, an R case count at or above the matched count, and no listed gaps. The figures are for the whole group, not for this function alone.</li>",
        "<li>$(badge(:recorded)): the record says every case matched, but gives no tolerance or no usable case count, and lists no gaps. It does not say how close the agreement is.</li>",
        "<li>$(badge(:gaps)): the record has a count, but some cases did not match, or it lists gaps, or a caution names a feature that is not available in Julia or a case outside the stated agreement. The gaps can be unmatched cases or missing features; read the details to see which.</li>",
        "<li>$(badge(:unrec)): $(esc(NOT_RECONCILED))</li>",
        "<li>$(badge(:scope)): the group was compared, but the record is not shown to describe this function's own code, or this function's own cases are NOT VERIFIED.</li>",
        "<li>$(badge(:loose)): the function is named as a member of a tested group, but the report gives it no figures of its own.</li>",
        "<li>$(badge(:none)): not yet compared with R. This does not mean it is wrong.</li></ul>",
        "<p>The labels are listed from strongest to weakest. Where two records speak about the same function, the lower of the two in this key is shown. The same label is used on the Compared with R and Verification pages; a checker run at build time compares them.</p>",
        "<p>The section counts below can differ from those on the <a href=\"../compared-with-r.html\">Compared with R</a> page because the two pages count different things: this page counts Julia names, once each, in the section of their main R topic; that page has one entry per R function, and methods for one result type, such as <code>forest.rma</code>, are separate entries.</p>",
        "<p>Details are on the <a href=\"../verification.html\">Verification</a> page.</p></div>")
    toc = String[]
    for (title, desc, _) in vcat(SECTIONS, [JULIA_SECTION, DATA_SECTION])
        items = [e for e in exports if sec_of[e.name] == title]
        push!(toc, "<li><a href=\"#$(slug(title))\">$(esc(title))</a> ($(length(items)))</li>")
    end
    println(io, "<ul class=\"toc-list\">", join(toc, "\n"), "</ul>")
    for (title, desc, _) in vcat(SECTIONS, [JULIA_SECTION, DATA_SECTION])
        items = [e for e in exports if sec_of[e.name] == title]
        println(io, "<h2 id=\"$(slug(title))\">$(esc(title))</h2><p>$(esc(desc))</p>")
        if isempty(items)
            println(io, "<p class=\"note\">No exported Julia name falls in this section.</p>")
            continue
        end
        isjl = title == JULIA_SECTION[1] || title == DATA_SECTION[1]
        isjl && println(io, "<details><summary>Show the $(length(items)) $(title == DATA_SECTION[1] ? "data types" : "helpers and result types") (you rarely call these directly)</summary>")
        println(io, "<table class=\"ref\"><thead><tr><th>Name</th><th>R name</th><th>Status</th></tr></thead><tbody>")
        for e in items
            refs = refs_of[e.name]
            rn = isempty(refs) ? (NAMEMAP[e.name]["r_class"] !== nothing ? "class " * NAMEMAP[e.name]["r_class"] : "no R equivalent") : first(unique([r.rname for r in refs]), 3) |> x -> join(x, ", ") * (length(unique([r.rname for r in refs])) > 3 ? ", ..." : "")
            println(io, "<tr><td><a href=\"$(fname(e.name, e.istype))\"><code>$(esc(e.name))</code></a>$(e.istype ? " <span class=\"tag\">type</span>" : "")</td><td>$(esc(rn))</td><td>$(badge(KIND[e.name]))</td></tr>")
        end
        println(io, "</tbody></table>")
        isjl && println(io, "</details>")
    end
    println(io, "<h2>How this page was built</h2>")
    println(io, "<p class=\"note\">Section mapping source: $(esc(PKG["source"])); <code>_pkgdown.yml</code> sha256 <code>$(esc(first(PKG["yml_sha256"], 12)))</code>, topics resolved to Rd files through the <code>\\alias{}</code> entries of the pinned <code>man/*.Rd</code>. The same mapping file is used by the Python site. Not independently checked against GitHub (no network use).</p>")
    write_page!("reference/index.html", "Reference", String(take!(io)); root = "../")

    # verification page
    io = IOBuffer()
    println(io, "<h1>Verification against R</h1>")
    println(io, "<p>We ran the same inputs through R's metafor (version 5.3-4, pinned commit 0031b3e) and through this package, and compared the answers. Each row below is one group of functions tested together, taken from the project's verification reports of 2026-11-27. Read each row on its own: its figures are for that group, not for every function in the package. Nothing was re-measured when this site was built.</p>")
    println(io, "<div class=\"notice\"><p><strong>How to read the table.</strong></p><ul>",
        "<li><strong>R test cases</strong> are the inputs run through R. <strong>Matched</strong> means the report records Julia's answer as agreeing with R's. A tolerance is stated for some groups only; where none is recorded, the row says nothing about how close the agreement is (tolerance not recorded).</li>",
        "<li><strong>Tolerance</strong> (written rtol) is the largest relative difference from R that we accept: 1e-4 means 0.01%. Different groups use different tolerances, so \"matched\" does not mean one common tolerance. Some groups also count cases as matched under looser tolerances than the group's own, as the records show: $(looser_tolerance_list())</li>",
        "<li><strong>Status</strong> is the label from the one rule used on every page of this site (see the key on the <a href=\"reference/index.html\">Reference</a> index). It is computed from the row's own columns: a row is <strong>Measured</strong> only if it records a tolerance and an R case count, matched is not above cases, and no gaps are listed. $(esc(NOT_RECONCILED)) Where a name in the row has a weaker label of its own, the row says so.</li>",
        "<li><strong>Unmatched, measured gap</strong> lists the cases that did not match, with the size of the difference.</li>",
        "<li><strong>Re-run</strong> means the test suite was run again when the report was written; <strong>report only</strong> means the figure is as reported and was not re-run.</li>",
        "<li>$(esc(NV_DEF)) Several of the names marked NOT VERIFIED are internal helper types and functions that you will rarely call.</li></ul></div>")
    println(io, "<p>This package has $(length(exports)) named items you can call. Labels across all of them: $(kind_counts_html()). A name that belongs to a compared group is not thereby shown to agree with R; read its label.</p>")
    println(io, "<table class=\"ref\"><thead><tr><th>Group</th><th>Status</th><th>R test cases</th><th>Result for Julia</th><th>Unmatched, measured gap</th><th>Where the figure comes from</th></tr></thead><tbody>")
    for ev in EVIDENCE
        allnames = filter(n -> !(n in DATA_TYPES), vcat(ev.names, ev.loose))   # data types are listed under Reference > Data types
        names = join(first(allnames, 8), ", ")
        more = length(allnames) > 8 ? ", ..." : ""
        gk = group_kind(ev)
        weakernames = sort([n for n in allnames if haskey(KIND, n) && KIND[n] != gk && KIND_RANK[KIND[n]] < KIND_RANK[gk]])
        wn = isempty(weakernames) ? "" : "<br><span class=\"small\">Weaker label of their own ($(length(weakernames))): " * join(["<a href=\"reference/$(fname(n, any(e -> e.name == n && e.istype, exports)))\"><code>$(esc(n))</code></a> ($(esc(STATUS_LABEL[KIND[n]])))" for n in first(weakernames, 12)], ", ") * (length(weakernames) > 12 ? ", and $(length(weakernames) - 12) more (see each name's page)" : "") * ".</span>"
        cc = count_conflict(ev)
        println(io, "<tr id=\"$(esc(ev.id))\"><td><strong>$(esc(ev.title))</strong><br><span class=\"small\">$(esc(names * more))</span></td><td>$(badge(gk))$(wn)</td><td>$(esc(ev.rcases))</td><td>$(esc(ev.julia))$(isempty(cc) ? "" : "<br><strong>" * esc(NOT_RECONCILED) * "</strong> " * esc(cc))$(haskey(GROUP_CAUTION, ev.id) ? "<br><span class=\"small\">" * esc(GROUP_CAUTION[ev.id]) * "</span>" : "")</td><td>$(isempty(ev.gaps) ? "none recorded" : esc(rw(ev.gaps)))</td><td><code>$(esc(ev.source))</code></td></tr>")
    end
    println(io, "</tbody></table>")
    println(io, cross_table_html())
    nnv_types = count(e -> e.name in DATA_TYPES && status_of[e.name] == :none, exports)
    println(io, "<h2>Names not yet compared with R</h2><p>These are <strong>NOT VERIFIED against R</strong>: ", esc(NV_DEF), nnv_types > 0 ? " The $(nnv_types) data types that are also not yet compared are not repeated here; their status badges are in the Data types section of the <a href=\"reference/index.html#data-types\">Reference</a>." : "", "</p><ul class=\"cols\">")
    for e in exports
        (status_of[e.name] == :none && !(e.name in DATA_TYPES)) && println(io, "<li><a href=\"reference/$(fname(e.name, e.istype))\"><code>$(esc(e.name))</code></a></li>")
    end
    println(io, "</ul>")
    write_page!("verification.html", "Verification", String(take!(io)))

    # plots
    io = IOBuffer()
    println(io, "<h1>Plot pages: current status</h1>")
    haveMakie = Base.find_package("CairoMakie") !== nothing
    println(io, "<p>Two separate questions apply to every plot function. (1) Does the recorded graphics-call trace (the list of drawing steps) match R's? The records give no tolerance for the plot comparisons shown below (some plot notes mention one, but the group rows do not state it), so 'matched' here means the record says the traces matched, not that they matched within a stated tolerance. Cases that the cautions in the status column name as differing from R (for example llplot with odds ratios, 1.3e-10, and a free funnel.mv fit, 2.5e-8) are not shown to be inside any tolerance. The record also does not say whether reproducing an R error counts as a match. (2) Does the function draw a figure here? That depends on the renderer. CairoMakie is <strong>", haveMakie ? "available" : "not available", "</strong> to Julia in this build environment", haveMakie ? "." : ", so forest() returns the plot layout only (a warning says so; see Getting started).", " The plot notes state that rendering is a re-draw and not a pixel copy of R. No figure was viewed or compared for this site, so nothing here says the plots look like R's.</p>")
    println(io, "<p>Renderer notes from the reports, quoted as reported: the plot notes say the Julia renderer was changed on 2026-11-27 so plot_rma, plot_infl and plot_gosh lay out one panel each, and that the radial plot was fixed except for stacked fractions and an x axis that runs past the last tick. The project summary notes (section 6, written afterwards) still list the Julia multi-panel figures and the radial plot as not shippable. These two statements conflict, and this page cannot settle which is right. What to do: treat plot_rma, plot_infl, plot_gosh and radial as unconfirmed for real use. The match of drawing steps recorded below applies to them, but it does not show that the picture is usable.</p>")
    println(io, "<table class=\"ref\"><thead><tr><th>Function</th><th>R counterpart</th><th>Trace comparison with R</th><th>Smoke call in this build</th></tr></thead><tbody>")
    # a fit for the smoke calls
    smokefit = rma_uni([-0.5, -0.9, -1.2, -0.3, -0.7, -0.4], [0.05, 0.08, 0.1, 0.06, 0.04, 0.07]; method = "REML")
    for n in PLOT_NAMES
        e = findfirst(x -> x.name == n, exports)
        if e === nothing
            warn!("plot name $n is not exported"); continue
        end
        st = status_of[n]
        res = if st == :measured
            ev = measured[n]; badge(KIND[n]) * "<br><a href=\"verification.html#$(ev.id)\">$(esc(ev.julia))</a> (R cases: $(esc(ev.rcases)))" * (haskey(GROUP_CAUTION, ev.id) ? "<br><span class=\"small\"><strong>Limits.</strong> $(esc(GROUP_CAUTION[ev.id]))</span>" : "")
        else
            "NOT VERIFIED against R"
        end
        sm = n in ("forest", "forest_trace", "funnel", "funnel_trace", "radial", "baujat", "qqnorm", "plot_rma") ? smoke(n, smokefit) : "Not called here (needs inputs this page does not build)."
        println(io, "<tr><td><a href=\"reference/$(fname(n, false))\"><code>$(esc(n))</code></a></td><td>$(esc(join(NAMEMAP[n]["r_names"], ", ")))</td><td>$(res)</td><td>$(sm)</td></tr>")
    end
    println(io, "</tbody></table>")
    println(io, "<p class=\"notice\"><strong>qqnorm.</strong> In the smoke call above, qqnorm on a plain fit ends in a not-implemented error, because R's default (envelope=true) draws random simulations, and the Julia version does not implement them. Use <code>envelope=false</code>. The recorded matches in the table do not show that the default call works.</p>")
    println(io, "<p>Not covered (from the plot notes): qqnorm envelope=TRUE and gosh random subsets (R RNG); funnel of trimfill, selmodel and rma.ls objects; forest of rma.mv, ls, glmm and selmodel objects; preddist; forest showweights=\"rowsum\"; plot.permutest, plot.vif, plot.rma.mv and plot.rma.glmm.</p>")
    write_page!("plots.html", "Plots", String(take!(io)))

    # limitations
    write_page!("limitations.html", "Limitations", limitations_body(exports, _unused, fun_rows))
    extra_pages!(write_page!, NAMEMAP, SECTIONS, exports, fname; kinds = KIND)   # base-functions.html, compared-with-r.html

    # getting started
    results = run_snippets()
    io = IOBuffer()
    println(io, "<h1>Getting started</h1>")
    println(io, """<div class="notice"><p><strong>This is an early local preview.</strong> The package is not on Julia's package registry yet, so <code>Pkg.add("Metafor")</code> does not work, and there is no one-line install. You run it from a copy of the project folder, cloned from <a href="https://github.com/itchyshin/Metafor.jl">github.com/itchyshin/Metafor.jl</a> (the folder that contains <code>Project.toml</code> and <code>src/</code>). The page was built with Julia $(VERSION).</p></div>""")
    println(io, "<h2>Before you start: run it from a terminal</h2>")
    println(io, """<ol>
<li>Install Julia (from julialang.org) so that the command <code>julia</code> works in your terminal.</li>
<li>Get a copy of the project folder. The code is public on GitHub, so you can clone it: <code>git clone https://github.com/itchyshin/Metafor.jl.git</code>, then <code>cd Metafor.jl</code> (or download the repository as a zip file from that page and open a terminal in the unzipped folder).</li>
<li>One-time set-up: download the packages that Metafor depends on.
<pre class="code">julia --project=. -e 'using Pkg; Pkg.instantiate()'</pre></li>
<li>Run a first model. This loads the package from your folder, fits a random-effects model to six invented studies and prints it in R's layout:
<pre class="code">julia --project=. -e 'include("src/Metafor.jl"); using .Metafor; display(rma_uni([-0.5, -0.9, -1.2, -0.3, -0.7, -0.4], [0.05, 0.08, 0.1, 0.06, 0.04, 0.07]; method="REML"))'</pre></li>
</ol>
<p class="small">To work interactively, start <code>julia --project=.</code> and type the lines of the sections below one after another. In these pages <code>include("src/Metafor.jl")</code> reads the package source from your folder, and <code>using .Metafor</code> (with the dot in front of Metafor) makes its functions available. The Examples and Reference pages write <code>using Metafor</code> (no dot) instead. That works only when Julia was started with <code>julia --project=.</code> inside the project folder (Metafor loaded that way on the build machine); from any other folder it fails, because the package is not installed. Both forms load the same code.</p>""")
    println(io, "<p>Every block below, apart from loading the package, was run when this page was built, so the output is the package's real output on the day of the build. These are invented numbers, so there is no R comparison for them; the R comparisons are on the <a href=\"verification.html\">Verification</a> page and in the <a href=\"examples/index.html\">Examples</a>.</p>")
    for (title, text, code, output) in results
        println(io, "<h2>$(esc(title))</h2><p>$(startswith(text, "This loads") || occursin("<code>", text) ? text : esc(text))</p><pre class=\"code\">$(esc(code))</pre>")
        println(io, "<p class=\"small\">Output:</p><pre class=\"out\">$(esc(output))</pre>")
        haskey(READING, title) && println(io, "<p class=\"reading\"><strong>Reading this.</strong> ", READING[title], "</p>")
    end
    write_page!("getting-started.html", "Getting started", String(take!(io)))

    # examples
    nex = examples_pages!()

    # news
    news_pages!()

    # home
    home!(exports, nfun, ntype, ndoc, nmeas, nloose, nnv)

    # assets
    isfile(PYCSS) && cp(PYCSS, joinpath(ROOT, "assets", "site.css"); force = true)
    isfile(joinpath(ROOT, "assets", "site.css")) || warn!("assets/site.css missing and the Python builder's file does not exist: $PYCSS")
    cp(joinpath(ROOT, "assets", "site.css"), joinpath(BUILD, "assets", "site.css"); force = true)
    cp(joinpath(ROOT, "assets", "extra.css"), joinpath(BUILD, "assets", "extra.css"); force = true)
    stylesource = isfile(PYCSS) ? "copied from the Python builder ($PYCSS)" : "vendored copy docs-port/assets/site.css (Python builder file not found at build time)"

    for (p, h) in PAGES
        out = joinpath(BUILD, p); mkpath(dirname(out)); write(out, h)
    end
    ebn = Dict{String,Any}()
    for e in exports
        st = status_of[e.name]
        ev = st == :measured ? measured[e.name] : st == :loose ? loose[e.name] : nothing
        ebn[e.name] = ev === nothing ? Dict("status" => string(st), "status_label" => STATUS_LABEL[st], "group" => "", "group_id" => "", "rcases" => "", "result" => "", "gaps" => "", "who" => "", "source_tag" => "", "lines" => String[]) :
            Dict("status" => string(st), "status_label" => STATUS_LABEL[KIND[e.name]], "group" => ev.title, "group_id" => ev.id, "rcases" => ev.rcases, "result" => ev.julia, "gaps" => ev.gaps, "who" => "", "source_tag" => ev.source, "lines" => String[])
    end
    open(joinpath(ROOT, "_build", "evidence-by-name.json"), "w") do f; JSON.print(f, ebn, 1); end
    open(joinpath(ROOT, "_build", "exports.tsv"), "w") do f
        for e in exports; println(f, e.name, "\t", "reference/", fname(e.name, e.istype)); end
    end
    println("pages written: ", length(PAGES), " (examples: ", nex, ")")
    println("exports: ", length(exports), " (functions ", nfun, ", types ", ntype, "); with docstring: ", ndoc, "; without: ", length(exports) - ndoc)
    println("evidence: measured ", nmeas, ", group member not itemised ", nloose, ", NOT VERIFIED ", nnv)
    println("stylesheet: ", stylesource)
    open(joinpath(ROOT, "_build", "gen-summary.txt"), "w") do f
        println(f, "pages ", length(PAGES)); println(f, "exports ", length(exports)); println(f, "functions ", nfun); println(f, "types ", ntype)
        println(f, "docstrings ", ndoc); println(f, "measured ", nmeas); println(f, "loose ", nloose); println(f, "notverified ", nnv)
        println(f, "stylesheet ", stylesource); println(f, "warnings ", length(WARNINGS))
        for w in WARNINGS; println(f, "WARN ", w); end
    end
    if !isempty(WARNINGS)
        println(stderr, "\n", length(WARNINGS), " warning(s); failing because warnings are errors.")
        exit(1)
    end
end

# ---------------------------------------------------------------- limitations
function limitations_body(exports, _unused, fun_rows)
    exported = Set(e.name for e in exports)
    # an R generic that Julia splits into several exported names (addpoly -> addpoly_default, ...) is not "missing"
    split_into(r) = sort([n for n in exported if startswith(n, replace(r, "." => "_") * "_")])
    missing_all = sort(unique([r for (r, j) in fun_rows if !(j in exported)]))
    missing_fun = [r for r in missing_all if isempty(split_into(r))]
    split_fun = [r for r in missing_all if !isempty(split_into(r))]
    io = IOBuffer()
    println(io, "<h1>Limitations and documented gaps</h1>")
    println(io, "<p>Each item below says what is different or missing, then what that means for you. The measured sizes come from the project's verification reports; the original wording is kept under <em>Details</em>.</p>")
    println(io, "<div class=\"notice\"><p><strong>What NOT VERIFIED means.</strong> ", esc(NV_DEF), " \"Not available\" is a different thing: it means the feature does not exist in Julia yet.</p></div>")
    # each item: (what is different, what this means for you, original wording)
    sections = [
        ("Location-scale models (rma.ls) and R's optimiser", "Location-scale models let the heterogeneity, and not only the average effect, depend on moderators. R fits them with an optimiser called nlminb.", [
            ("For location-scale models, one scale coefficient in a test case differs a lot from R: -37.2 in Julia against -24.2 in R.",
             "In that case R's optimiser stops on a flat likelihood (the data hardly distinguish between nearby settings), so the two answers differ; the report does not say which is closer to the truth. Until this is resolved, check any rma.ls result against R. Three options (the identity link, optbeta and randhet) are not available.",
             "rma.ls: alpha2 -37.2 vs R -24.2 (relative 0.54); R's nlminb stops on a flat likelihood. Link identity, optbeta and randhet are not ported (W2-REPORT.md)."),
            ("For location-scale models, the upper confidence limit of one scale coefficient is 2.3535 in Julia and 2.3114 in R (about 1.8% apart).",
             "The difference is small, but intervals from rma.ls may not match R exactly.",
             "confint for rma.ls ML/REML: upper bound 2.3535 vs R 2.3114 (relative 1.8e-2)."),
            ("Permutation tests and likelihood profiles for location-scale models match R less closely: permutation p-values are up to 14% off ($(evx("permutest_ls").passes) of $(evx("permutest_ls").cases) test cases matched), and for profiles $(evx("profile_ls").passes) of $(evx("profile_ls").cases) cases matched, with one log-likelihood of -70.2 against R's -22.5 at an extreme setting.",
             "Do not rely on permutest or profile for rma.ls without checking against R.",
             "permutest.rma.ls: p-values up to 14% off. profile.rma.ls: log-likelihood -70.2 vs R -22.5 at extreme alpha."),
            ("R's optimiser nlminb is a Fortran routine that has not been rewritten in Julia, so results can differ slightly from R.",
             "The project owners decided on 2026-11-27 to accept these gaps for now; rewriting nlminb would take days.",
             "R's nlminb is the PORT Fortran library and is not ported. The decision to accept the gaps for now is recorded by the user on 2026-11-27 (W2-REPORT.md, W5-REPORT.md); porting it would take days (W5-REPORT.md)."),
            ("Confidence intervals of type GENQ (and GENQM) are not available.",
             "They need an algorithm from an R package (CompQuadForm, the farebrother method) that has not been rewritten in Julia. Use another confint type, or R, if you need them.",
             "confint type GENQ (and GENQM) needs CompQuadForm's farebrother algorithm, which is not ported.")]),
        ("Multilevel and multivariate models (rma.mv)", "", [
            ("Multilevel model fits agree with R in most full-fit test cases ($(evx("rma_mv").passes) of $(evx("rma_mv").cases) matched). The report gives relative differences (fractions of R's value) in p-values and tau^2 (the between-study variance) where R's optimiser stops short; the sizes are in the details below. The tolerances used for rma_mv are on the Verification page.",
             "A relative difference of 9e-4 in a p-value of 0.05 is about 0.00005 in absolute terms. That only matters if the p-value sits right at a cut-off such as 0.05, but it does mean results are not guaranteed to match R digit for digit.",
             "Full fits agree with R to 1e-6 to 1e-4 in p-values and tau2 where R's nlminb stops short; berkey and kon optimizer cases up to 9e-4 in p-values."),
            ("Some spatial and unstructured-covariance multilevel models either fail to converge or reach a different answer than R.",
             "If you use rma_mv with spatial structures or some unstructured covariance structures, compare with R and expect a convergence error in some cases. The optimiser names listed in the rma_mv help (including ucminf) are accepted, but apart from R's own optim methods they are run through a BFGS substitute, as the help text says for nlminb, so results can differ from R's optimiser.",
             "sp-SPGAU and two-UN-HCS differ because R stops at a worse optimum; the Julia port raises a convergence error on two-UN-HCS. sp-SPLIN: R's nlminb fails and Julia errors like R. ucminf is not ported."),
            ("The printed summary of an rma_mv result (print and summary text) is not available in the package, so it has never been compared with R. Phylogenetic structures, great-circle distances, predictions for two of the structures and hatvalues and ranef for rma_mv are also missing.",
             "You can fit multilevel models, but you cannot print a readable summary as in R; read results from the fitted object's fields (see the type page in the Reference) instead. If your model needs a phylogenetic structure, use R for now. The records disagree on hatvalues for rma_mv (one lists it among tested cases, this page lists it as missing), so a match with R for it is not established.",
             "Not done: print and summary text for rma.mv, vccon, optbeta, UNR, PHY*, dist=\"gcd\", real sparse algebra, predict for GEN/GDIAG, hatvalues and ranef for rma.mv in the W5 lane (W5-REPORT.md)."),
            ("vif() with reestimate = TRUE is not available for rma_mv models, and it has not been compared with R either ($(GAP_CASES["bias"]) reference cases, NOT VERIFIED).",
             "These are two separate gaps: the feature does not exist yet, and nobody has checked it against R.",
             "vif with reestimate=TRUE on rma.mv is not ported in Julia (oracle cases exist, NOT VERIFIED).")]),
        ("Binomial and Poisson mixed models (rma.glmm)", "", [
            ("For binomial mixed models (rma.glmm, model UM.RS), standard errors differ from R by 0.4% to 3.7%, and by 21% in one case.",
             "The report's explanation is that Julia computes the curvature of the likelihood (the Hessian) exactly while R's lme4 approximates it by finite differences. This site shows no check of that explanation, so read it as unconfirmed. A 21% gap in one case is large enough to change a confidence interval visibly, so check important results against R.",
             "UM.RS standard errors differ from R by 0.4 to 3.7% (one cor case 21%): the port uses an exact Hessian, lme4 uses finite differences."),
            ("For the CM.EL model the optimiser sweeps differ from R, and 3 CM.EL test cases do not converge in Julia.",
             "If you use CM.EL, check that the fit converged.",
             "CM.EL optimizer sweeps differ; 3 CM.EL cases do not converge in Julia."),
            ("The record lists four names, RR, RD, PR and PLN, as not implemented in this area, and $(glmm_notimpl()) test cases for the methods are not implemented (update(), study labels and support for the emmeans package, called emmprep).",
             "You cannot yet call update() or use emmeans on a Julia rma_glmm fit. About RR, RD, PR and PLN the record gives no explanation. R's rma.glmm documents the measures OR, IRR, PLO and IRLN, which are the ones the Julia rma_glmm page lists as available, so these four are probably not measures R's rma.glmm offers; whether this is a real gap is unclear.",
             "RR, RD, PR and PLN are not ported. For the methods, 36 cases are not implemented (update, labels, the emmprep class).")]),
        ("Selection models, permutation tests, robust standard errors and bias tests", "", [
            ("Selection-model fits (selmodel) cannot use the Nelder-Mead, nlminb or stepcon optimisers ($(selmodel_notported()) of $(evx("selmodel").cases) test cases).",
             "Those cases are not available; the report records the other cases as matched.",
             "selmodel: Nelder-Mead, nlminb and stepcon optimizers are not ported."),
            ("In one robust-variance test case the matrix is almost singular (it cannot be reliably inverted). R reports an error there, and Julia's check lands on a slightly different value.",
             "This is one unusual test case, and the two behave slightly differently there.",
             "robust: one rcond tie on a singular matrix (CR3 case) is reproduced as a different error threshold."),
            ("as.data.frame for vif results has no Julia version.",
             "Use vif(table = true) to get the table.",
             "as.data.frame.vif.rma has no Julia port; vif(table=true) gives the table (W4 export notes)."),
            ("These have no comparison with R yet (NOT VERIFIED): the printed text of robust, selmodel and trimfill results; confint for selection-model fits; and the profile options pred, blup and time. (The printed text of rma.mv and matreg results is not available at all, so there is nothing to compare; see above and the Effect sizes section.)",
             "Where the feature exists, it may well be right, but nobody has checked it against R.",
             "Not covered by any oracle: print and summary text for rma.mv, matreg, robust, selmodel and trimfill; confint.rma.uni.selmodel; profile options pred, blup and time (W4-REPORT.md).")]),
        ("Effect sizes and helpers", "", [
            ("The tetrachoric correlation (RTET) agrees with R to about 0.000000002 on an Apple-silicon (arm64) Mac, and the comparison was only made on that kind of machine.",
             "R on that hardware uses a combined multiply-and-add instruction, and the Julia code copies it. On other computers (Intel, Windows) the answers may differ in the last digits; that was not measured. On the machine tested the difference is far below anything that would change a conclusion.",
             "RTET agrees with R to 2e-9, on the same arm64 machine only. R on arm64 uses fused multiply-adds and the tetrachoric and conv_2x2 ports mirror them."),
            ("conv.fivenum could not be compared with R because the R packages it needs were not available.",
             "It is not yet compared with R (NOT VERIFIED).",
             "conv.fivenum needs packages that were not available, so it is not verified."),
            ("The reference checks for escalc cover only some of its effect-size measures (the report gives an approximate share, quoted under Details), plus slab, subset, flip and append.",
             "The other measures have no comparison with R yet.",
             "MORNING.md describes escalc coverage as 'about 40 of 90 measures'."),
            ("For matreg (regression from a correlation matrix), print, summary, confint and predict are not available.",
             "Fit the model, then read the results from the fitted object.",
             "matreg: print, summary, confint and predict are not ported.")]),
        ("Plots", "", [
            ("The reports record that Julia's plot code makes the same sequence of drawing steps as R. No finished figure was compared with R's on this site, and nothing here was re-measured.",
             "Do not assume a Julia plot looks like R's. The picture is re-drawn, not copied pixel by pixel, and no figure has been compared by eye or by pixels.",
             "The comparison with R is of recorded graphics-call traces, not of pixels. Rendering is a re-draw."),
            ("Two plot calculations differ from R by about 1e-10 (1.3e-10 for llplot with odds ratios and 3.7e-11 for forest.mods2; the records give no tolerance for the plot comparisons, so it is not stated whether either counts as matched); a free funnel of a multilevel model differs by 2.5e-8. Not available yet: the envelope option of normal Q-Q plots (qqnorm) and random-subset GOSH plots.",
             "The tiny differences are unlikely to matter for a picture. Note that qqnorm(fit) with no arguments uses R's default envelope=true and ends in a not-implemented error in Julia: call qqnorm(fit; envelope=false). If you need a Q-Q envelope or GOSH subsets, use R for now.",
             "llplot OR: 1.3e-10 (BiasedUrn rounding in R). forest.mods2: 3.7e-11 absolute (R's own fit is ill-conditioned). qqnorm envelope=TRUE and gosh random subsets are not ported."),
            ("Two reports disagree on whether the multi-panel plots and the radial plot are ready: the plot notes say they were fixed on 2026-11-27, but a later summary still lists them as not ready to ship.",
             "Treat these plots as unfinished until this is settled (see the Plots page).",
             "The Julia multi-panel renderer and radial plot are reported as fixed (W3-REPORT.md, 2026-11-27) and as not shippable (MORNING.md section 6). See the Plots page.")]),
        ("Influence functions (outlier and leave-one-out checks)", "", [
            ("There are two versions of the influence functions (leave1out, hatvalues, rstandard, rstudent, influence, cooks_distance and dfbetas). The ones you get under these names are the earlier versions. A newer set matches R in $(evx("influence_w4").passes) of $(evx("influence_w4").cases) test cases, but it is not exported, so that match says nothing about what you get when you call these names.",
             "The earlier versions are not measured against R by any test group (the Verification page lists them as group members only). The one comparison on record is the leave1out BCG example on the Examples page, which agrees with R to about $(@sprintf("%.0e", maxdiff(JSON.parsefile(joinpath(ROOT, "examples", "leave1out-bcg.json"))))) (its largest recorded absolute difference). So if you use these diagnostics to find outliers, cross-check them against R, especially for rma_mv models. Which set becomes the default is still undecided.",
             "Julia exports W2's versions of leave1out, hatvalues, rstandard, rstudent, influence, cooks_distance and dfbetas. W4's versions (446 of 446 against R) are in the unexported W4Influence module. The user chose W4's versions; Python has switched, Julia's swap was rolled back because W3's plot.infl and pilot tests read W2-shaped results (W2-REPORT.md). Decision still open."),
            ("In the newer set, the study ids of a model fitted on a subset of studies come out wrong (1, 2, 3 where 1, 3, 4 are expected), and the notes list a print method for leave1out results as missing (the leave1out example on this site does print a table).",
             "Check the ids when you use influence diagnostics on a subset fit.",
             "W4's influence ids for a subset fit are wrong (got 1,2,3, want 1,3,4) and there is no print method for leave1out results (W2-REPORT.md).")]),
        ("Project status", "", [
            ("The project's internal release checklist has not been signed off, and many of the check scripts for it are not written yet.",
             "This is a developer checklist. It means the package has not yet passed its own release checks, which is why this is an early preview.",
             "No release gate is marked met and many gate scripts are unwritten (MORNING.md section 1)."),
            ("Some of the automated tests only report a total number of failures, not which tests failed, so the counts quoted for the univariate-model methods and print output could not be itemised.",
             "Those counts come from the project's notes rather than from a test run that can be listed line by line.",
             "Several Julia suites print aggregate failures, so W2 methods and print counts are lane reports only (MORNING.md section 6, item 5)."),
            ("Some early tests still check that a feature is \"not implemented\" when it now is, and three diagnostics test files need updating.",
             "These are developer to-do items about the tests; they do not change results you compute.",
             "Some pilot tests still assert 'not ported' for things now ported (MORNING.md section 6, item 4); three W4 Julia test files need updating to the merged layout (item 3)."),
            ("No dataset is bundled, and dataset licences are not yet settled.",
             "You export a dataset from R yourself and load it with read_metadat (see the Examples page).",
             "No dataset is bundled. Dataset licences are unresolved (MORNING.md section 8). read_metadat loads a CSV export that the user supplies."),
            ("These pages are an early preview, and nothing is published.",
             "Treat everything here as work in progress.",
             "These pages are a local preview. Nothing is published.")]),
    ]
    for (t, intro, items) in sections
        println(io, "<h2>", esc(t), "</h2>")
        isempty(intro) || println(io, "<p class=\"note\">", esc(intro), "</p>")
        println(io, "<ul class=\"gaps\">")
        for (what, means, orig) in items
            println(io, "<li><p><strong>", esc(what), "</strong></p><p class=\"impact\"><em>What this means for you:</em> ", esc(means), "</p><details><summary>Details</summary><p class=\"small\">", esc(orig), "</p></details></li>")
        end
        println(io, "</ul>")
    end
    println(io, "<h2>R functions with no Julia version yet</h2>")
    println(io, "<p>These R functions do not exist in the Julia package yet ($(length(missing_fun)) in all), so calling them will fail. The list is of exported names only; it does not say how the function would be called under a different Julia name. If one you need is listed, use R for it for now.</p>")
    println(io, "<p>", join(["<code>$(esc(x))</code>" for x in missing_fun], ", "), "</p>")
    isempty(split_fun) || println(io, "<p>These R names are available in Julia as several separate names, so they are not missing: " * join(["<code>$(esc(r))</code> as " * join(["<code>$(esc(n))</code>" for n in split_into(r)], ", ") for r in split_fun], "; ") * ".</p>")
    withrec = [r for r in missing_fun if any(c -> c["r_name"] == r && _xp_text_kind(string(c["match_with_R"])) != :none, _xp_load_comparison())]
    isempty(withrec) || println(io, "<p>Some of the names in the list of missing functions above ($(join(["<code>" * esc(x) * "</code>" for x in withrec], ", "))) appear with matched cases on the Verification and Compared with R pages. Those matches are for helper functions or internal pieces that are not exported under the R name, so they do not mean you can call the R name from Julia.</p>")
    String(take!(io))
end

# ---------------------------------------------------------------- news
function news_pages!()
    io = IOBuffer()
    println(io, "<h1>News</h1>")
    println(io, "<h2>Changelog</h2><p>This package has not been released yet; these are development notes, dated from the project's reports. What you can do now: fit random- and mixed-effects models, compute effect sizes, get forest-plot layouts, fit multilevel models and run bias tests (see <a href=\"getting-started.html\">Getting started</a>). What does not work yet is on the <a href=\"limitations.html\">Limitations</a> page.</p>")
    println(io, """<ul>
<li><strong>2026-11-26 (night).</strong> The first five work areas wrote the Julia code and reference test suites: effect sizes and reshape, univariate models and result methods, plots, diagnostics, bias, robust, profile, selmodel and permutest, rma.mv, vcalc and matreg. Source: project notes.</li>
<li><strong>2026-11-27.</strong> The second to sixth work areas were merged into <code>Metafor.jl</code>, giving 205 exported names at the time of the merge (the current build has $(NEXPORTS[])). The sixth area added rma.glmm methods, utilities and the dataset loader.</li>
<li><strong>2026-11-27.</strong> Plots: the Julia renderer now lays out multi-panel plots, and the radial plot was fixed except for stacked fractions (W3-REPORT.md).</li>
<li><strong>2026-11-27.</strong> Univariate models: switching the exported influence functions to the newer set was tried and rolled back, and a broken test of an exact multivariate-normal probability calculation (pmvnorm) was replaced (MORNING.md section 6, item 4). A finding for later work: a root-finding step used in one p-value calculation (uniroot) should clamp its end values to plus or minus the largest representable number (DBL_MAX), as R does; this moved saddlepoint p-values by about 1e-6.</li>
</ul>""")
    println(io, "<h2>R metafor NEWS</h2><p>The NEWS.md of the R package (5.3-4, pinned commit 0031b3e) is copied unchanged on <a href=\"news/r-news.html\">its own page</a>. It is GPL (>= 2) text by Wolfgang Viechtbauer and describes R, not this package. It is shown for reference only: not every item exists in the Julia version, so check <a href=\"limitations.html\">Limitations</a>.</p>")
    write_page!("news.html", "News", String(take!(io)))
    if isfile(RNEWS)
        md = Markdown.parse(read(RNEWS, String))
        body = "<p class=\"crumb\"><a href=\"../news.html\">News</a></p><h1>R metafor NEWS</h1><p class=\"note\">Copied from metafor 5.3-4 (commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL (>= 2). Unmodified apart from conversion to HTML. This is R's own changelog, shown for reference only: not every item exists in the Julia version (see Limitations). It describes the R package, not Metafor.</p>\n" * sprint(Markdown.html, md)
        write_page!("news/r-news.html", "R metafor NEWS", body; root = "../")
    else
        warn!("R NEWS.md not found at $RNEWS")
    end
end

# ---------------------------------------------------------------- home
function home!(exports, nfun, ntype, ndoc, nmeas, nloose, nnv)
    body = """
<h1>metafor for Julia</h1>
<p class="lead">A native Julia version of Wolfgang Viechtbauer's R package <strong>metafor</strong> (version 5.3-4) for meta-analysis, checked against real R output wherever a comparison exists.</p>
<p><strong>Status: early local preview.</strong> The package is called <code>Metafor</code>. It is not on Julia's package registry, so <code>Pkg.add("Metafor")</code> does not work yet; you run it from a copy of the project folder (steps on <a href="getting-started.html">Getting started</a>). Each page states what was compared with R and what was not.</p>
<div class="notice"><p><strong>What NOT VERIFIED means.</strong> $(esc(NV_DEF)) It is a statement about our checking, not about the function.</p></div>
<div class="cards">
<a class="card" href="getting-started.html"><strong>Getting started</strong><span>Real calls, run when this site was built.</span></a>
<a class="card" href="examples/index.html"><strong>Examples</strong><span>Worked examples with R, Python and Julia output side by side.</span></a>
<a class="card" href="reference/index.html"><strong>Reference</strong><span>All $(length(exports)) functions, result types and data types, grouped as in R's metafor manual.</span></a>
<a class="card" href="verification.html"><strong>Verification</strong><span>R cases, matches and measured gaps per function group.</span></a>
<a class="card" href="limitations.html"><strong>Limitations</strong><span>Known gaps and what each means for you.</span></a>
<a class="card" href="plots.html"><strong>Plots</strong><span>Per-function plot status.</span></a>
<a class="card" href="news.html"><strong>News</strong><span>Changelog of metafor for Julia and R's NEWS.</span></a>
</div>
<h2>What is in this build</h2>
<ul>
<li>$(length(exports)) named items you can call in all: $(nfun) functions and $(ntype) types. The $(ntype) types are $(ntype - count(e -> e.name in DATA_TYPES, exports)) result types (what the functions return) and $(count(e -> e.name in DATA_TYPES, exports)) data types (the containers that hold your data table and its columns, listed last in the Reference). $(ndoc) have built-in help text and $(length(exports) - ndoc) do not yet.</li>
<li>Compared with R: $(kind_counts_html()). Belonging to a compared group is not the same as agreeing with R; each name's label comes from one rule and is the same on every page (see the key on the Reference index). Names marked NOT VERIFIED were not compared with R.</li>
<li>No dataset is bundled. Examples load data the way a user would and show results only.</li>
</ul>
<h2>Licence and credit</h2>
<p>Metafor is licensed under <strong>GPL-2.0-or-later</strong>. The R package metafor is by <strong>Wolfgang Viechtbauer</strong>, Copyright (C) Wolfgang Viechtbauer, also GPL (>= 2); this package is translated from it, follows its structure closely, and was modified (translated to Julia) in 2026. The per-file provenance notes are kept in the repository. Please cite the original: Viechtbauer, W. (2010), Conducting meta-analyses in R with the metafor package, Journal of Statistical Software, 36(3), 1-48.</p>
"""
    write_page!("index.html", "Home", body)
end

main()
