# SPDX-License-Identifier: GPL-2.0-only
#
# Static documentation generator for Metafor.jl, the Julia version of R metafor.
# Run:  julia --project=docs-port docs-port/gen.jl      (from the Metafor.jl-m2 worktree root)
# Output: docs-port/_build/html (set METAFOR_BUILD_DIR to write somewhere else)
#
# Reads the real exports of Metafor, writes one page per exported name, plus Home, Getting started,
# Reference index (R metafor's 12 sections), Verification, Plots, Limitations and News.
# Warnings are collected and the process exits 1 if there are any (warnings are errors).
# Documenter.jl is installed, but a custom generator is used so that both language sites share one stylesheet.
# Nothing here installs packages, publishes, or contacts a network.

using Markdown, Dates, DelimitedFiles, Logging
import LinearAlgebra   # only for the BLAS statement on the Verification page

const ROOT  = @__DIR__
const REPO  = dirname(ROOT)
# Locations outside the repository come from environment variables; the defaults assume the layout
# ~/metafor-work/{content-shared,plots-shared,pinned-metafor-*,metafor-py-m2} (set METAFOR_WORK to move it).
const WORK = get(ENV, "METAFOR_WORK", joinpath(homedir(), "metafor-work"))
const BUILDDIR = get(ENV, "METAFOR_BUILD_DIR", joinpath(ROOT, "_build"))
const BUILD = joinpath(BUILDDIR, "html")
const PLAN  = get(ENV, "METAFOR_PLAN", joinpath(homedir(), "Dropbox", "Github Local", "metafor-py", "planning"))
const PYCSS = get(ENV, "METAFOR_PY_CSS", joinpath(WORK, "metafor-py-m2", "docs-port", "assets", "site.css"))
const RNEWS = get(ENV, "METAFOR_RNEWS", joinpath(WORK, "pinned-metafor-0031b3e", "metafor-0031b3ea9d76a38fde69961af957a3fe16f40c1a", "NEWS.md"))
const BUILD_DATE = string(Dates.today())
const GH_REPO = "https://github.com/itchyshin/Metafor.jl"
const GH_REF = "main"      # the one place to change the branch or tag the source links point to

const WARNINGS = String[]
warn!(msg) = (push!(WARNINGS, msg); @warn msg)

include(joinpath(ROOT, "evidence.jl"))
include(joinpath(ROOT, "evidence_fresh.jl"))   # the fresh records of 3 December 2026 replace the old records for the names they cover
include(joinpath(ROOT, "superscripts.jl"))      # tau^2 and the like as real superscripts in prose
include(joinpath(ROOT, "explain.jl"))
include(joinpath(ROOT, "extra_pages.jl"))
include(joinpath(ROOT, "plots_pages.jl"))
include(joinpath(ROOT, "content_pages.jl"))
include(joinpath(ROOT, "wave2.jl"))
include(joinpath(ROOT, "documenter_layout.jl"))
using .DocumenterLayout
# the package's own dependencies (e.g. DataFrames) come from the package environment, stacked after docs-port's
REPO in LOAD_PATH || push!(LOAD_PATH, REPO)
include(joinpath(REPO, "src", "Metafor.jl"))
using .Metafor
const M = Metafor
include(joinpath(ROOT, "rdparse.jl")); using .RdParse     # structure of the pinned R .Rd files
include(joinpath(ROOT, "livesig.jl")); using .LiveSig     # live signatures (names and defaults read from the source)

# ---------------------------------------------------------------- helpers
esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
slug(s) = replace(lowercase(string(s)), r"[^a-z0-9]+" => "-")

function fname(name::String, istype::Bool)
    base = replace(name, "!" => "_bang")
    istype ? "$(base)-class.html" : "$(base).html"
end

# 16 Dec 2026 (merge C, review of merge B): the Julia commits named in record text (c37b705, 8b4bf7f, 785d036, 83303c0, b0a18f4, 0795b67) are local commits of the porting work and are not on GitHub. A page marks each as
# "local commit <sha>" (text only, never inside a tag); check.jl rejects an unmarked sha. 0031b3e is R metafor's own commit (published) and stays as it is.
const LOCAL_COMMITS = ["c37b705", "8b4bf7f", "785d036", "83303c0", "b0a18f4", "0795b67", "0800ed7", "6e371d0", "402c0dd", "c43e2ee"]   # merge E (19 Dec 2026): 402c0dd (rma.ls R-order path) and c43e2ee (the merged source tree the five lanes were rerun on)
function local_commits_html(h::AbstractString)
    io = IOBuffer()
    for s in split(h, r"(?=<)|(?<=>)")   # tag and text segments
        if startswith(s, "<")
            print(io, s)
        else
            s = String(s)
            for sha in LOCAL_COMMITS
                s = replace(s, Regex("(?<!local )commit " * sha * "(?![0-9A-Za-z_-])") => "local commit " * sha)
                s = replace(s, Regex("(?<![0-9A-Za-z./_-])(?<!commit )" * sha * "(?![0-9A-Za-z_-])") => "local commit " * sha)
            end
            print(io, s)
        end
    end
    String(take!(io))
end
const PAGES = Dict{String,String}()          # relative path => html
const PAGE_TITLES = Dict{String,String}()

# Public wording: internal ticket and file names, project jargon, and stale template sentences. Applied to every page when it is written;
# the sentence rules about comparisons (second block) apply to lesson pages only, because the R check pages say those things on purpose.
const OP_ = raw"(?:\(|&#40;)"; const CP_ = raw"(?:\)|&#41;)"
const PUBLIC_RULES = Pair{Regex,Any}[
    r"[,;]\s*JLFIX\d+(?:-VERIFY)?" => "",
    Regex("\\s*" * OP_ * "JLFIX\\d+(?:-VERIFY)?(?:, JLFIX\\d+(?:-VERIFY)?)*" * CP_) => "",
    r"since JLFIX\d+(?:-VERIFY)?" => "since a later update",
    r"JLFIX\d+-VERIFY" => "the later check",
    r"JLFIX\d+" => "a later update",
    Regex("\\s*" * OP_ * "NLMINB-STAGE4-RESULT\\.md" * CP_) => "",
    r"; it replaced the decision of 2026-11-27 to accept the gaps for now" => "; it closes the gaps of the earlier optimiser",
    Regex("\\s*" * OP_ * "lane report" * CP_) => "",
    r"\b(?:the )?(\d+ [A-Z][a-z]+) ledger\b" => s"the \1 check",
    r"the ledger of (\d+ [A-Z][a-z]+)" => s"the check of \1",
    r"\bthe ledger status of\b" => "the recorded status of",
    r"\b[Pp]roject ledgers\b" => "project records",
    r"\b([Tt]wo|[Tt]he) ledgers\b" => s"\1 records",
    r"\b[Ll]edgers\b" => "records",
    r"\b[Ll]edger\b" => "record",
    r"\bsecond-person\b" => "independent",
    r"\ba second person\b" => "an independent reviewer",
    r"\bA second person\b" => "An independent reviewer",
    r"\bsecond person\b" => "independent reviewer",
    r"\bthe project team\b" => "the authors",
    r"\bold oracle\b" => "earlier reference output",
    r"\boracle\b" => "reference",
]
const LESSON_RULES = Pair{Regex,Any}[
    r"\s*The tables show the Julia value, the R 5\.3-4 value and their difference\." => "",
    r"The summary table shows the R 5\.3-4 values; the tables after it set R and Julia side by side for every method\." => "The summary table shows the pooled result of each method.",
    r"Summary of the R 5\.3-4 results" => "Summary of the results",
    r"Every number in the tables was produced by the full script for R and for Julia, which makes the same calls as the snippets shown on this page; the numbers each snippet prints were checked against those tables\." => "Every number below was produced by the calls shown on this page.",
    r"Julia uses its own optimisation code in place of lme4, so the fits above agree with R to [0-9.e+-]+ or better on this data set, but other models, measures or data can show larger differences than those on this page\." => "Julia uses its own optimisation code, so on other models, measures or data the results can differ slightly from other software.",
    r"The Julia curve agrees with R(?:&#39;|')s\. R marks the observed p-values as a rug along the bottom axis; the Julia figure has no rug" => "The Julia figure has no rug of the observed p-values along the bottom axis",
    r"\s*The tables (?:below )?set R and Julia side by side(?: for every model)?\." => "",
    r"The results come from R metafor 5\.3-4 and the Julia version\. Every number in the tables below was produced by running the same calls as the two snippets shown on this page\." => "Every number below was produced by running the code shown on this page.",
    r"\s*Every call on this page was run in both languages\." => "",
    r"<p>The same code, apart from syntax, runs\.</p>\s*" => "",
    r"Each analysis, plot and note page of this site shows R and Julia output side by side, with an agreement note\. The page (?:&quot;|\")How closely we match R(?:&quot;|\") collects those notes in one place, and the Limitations page is meant to list what is not yet available in Julia; it is part of the planned site navigation and was not yet written when this page was produced\." =>
        "Each analysis, plot and note page of this site shows Julia only; a badge under its title links to the page where the numbers are set beside R. The page \"How closely we match R\" collects those checks in one place, and the Limitations page lists what is not yet available in Julia.",
    r"ourselves in both R and Julia from" => "ourselves from",
    r"(?:\(|&#40;)<code>boot-normals\.csv</code>, written by <code>make_data\.R</code>(?:\)|&#41;) so that R and Julia resample identical numbers and the results can be compared\. The profile and interval functions are metafor(?:&#39;|')s own in both R and Julia\." =>
        "&#40;<code>boot-normals.csv</code>&#41; so that the resampling is repeatable. The profile and interval functions are metafor&#39;s own.",
    r"\s*The printed output from metafor for (?:Python and metafor for )?Julia equals the R metafor 5\.3-4 reference text line by line[^.]*\." => "",
    r"[Tt]hese snippets run on their own once (?:the packages?(?: and the (?:data|metadat companion) packages?)?(?: \&#40;and the metadat companion for your language\&#41;)? (?:is|are) installed|the packages? and the two data files are in the working directory|the packages are installed and the files? (?:in this folder are|<code>[^<]*</code> is) in the working directory)(?: &#40;(?:(?!&#41;).)*&#41;)?\s?\." =>
        "Run these snippets from the project folder, as described in Getting started.",
]
function public_words(path, body)
    for (a, b) in PUBLIC_RULES; body = replace(body, a => b); end
    startswith(path, "r-check/") && return body
    for (a, b) in LESSON_RULES; body = replace(body, a => b); end
    body
end

include(joinpath(ROOT, "polish_rules.jl"))   # learner pages in Julia-only words (the evidence twins keep the original text)
function write_page!(path, title, body; root="", verbatim=false)
    PAGE_TITLES[path] = title
    verbatim || (body = plain(body))   # example pages carry spec text verbatim
    body = public_words(path, body)
    startswith(path, "r-check/") || (body = apply_polish(body, path))
    body = replace(body, r"\b([Nn])ot available in Julia yet\b" => s"\1ot available yet in Julia")   # one wording for availability
    check_port_word!(path, body)
    PAGES_RAW[path] = body   # laid out at the end, once every page (and so the page tree) is known
end
const PAGES_RAW = Dict{String,String}()

# The sidebar tree: the 11 top-level entries, with the pages (or sections) each one holds.
function nav_tree()
    # the pages an index page links to, in the order of its links, as paths from the site root
    function linked(p)
        haskey(PAGES_RAW, p) || return Tuple{String,String}[]
        d = dirname(p); out = Tuple{String,String}[]
        for m in eachmatch(r"href=\"([^\"#:]+\.html)\"", PAGES_RAW[p])
            c = normpath(isempty(d) ? m.captures[1] : joinpath(d, m.captures[1]))
            (c != p && haskey(PAGE_TITLES, c) && !any(x -> x[1] == c, out)) && push!(out, (c, PAGE_TITLES[c]))
        end
        out
    end
    kids = Dict{String,Vector{Tuple{String,String}}}()
    if haskey(PAGES_RAW, "reference/index.html")
        kids["reference/index.html"] = [("reference/index.html#" * m.captures[1], replace(replace(m.captures[2], r"<[^>]+>" => ""), "&amp;" => "&"))
                                        for m in eachmatch(r"<h2 id=\"([^\"]+)\">(.*?)</h2>"s, PAGES_RAW["reference/index.html"])]
    end
    kids["analyses/index.html"] = filter(x -> startswith(x[1], "analyses/") && !endswith(x[1], "-check.html"), linked("analyses/index.html"))
    kids["plots.html"] = filter(x -> startswith(x[1], "plots/"), linked("plots.html"))
    kids["notes/index.html"] = filter(x -> startswith(x[1], "notes/") && !endswith(x[1], "-check.html"), linked("notes/index.html"))
    kids["news.html"] = sort([(c, t) for (c, t) in PAGE_TITLES if startswith(c, "news/")])
    [haskey(kids, e[1]) && !isempty(kids[e[1]]) ? (e[1], e[2], kids[e[1]]) : e for e in NAV]
end

# search index: every page title, with the section it belongs to, and (fourth field, searched after the titles) the page's summary line
# and its own headings. A heading that more than 25 pages share ("Arguments", "Compared with R", ...) says nothing about one page and is left out.
function search_index_js(tree)
    secname(p) = (s = DocumenterLayout.section_of(tree, p); s === nothing ? (p == "index.html" ? "" : "Page") : s[2])
    js(s) = replace(string(s), "\\" => "\\\\", "\"" => "\\\"", "<" => "\\u003c", "\n" => " ")
    txt(h) = strip(replace(replace(replace(h, r"<[^>]+>" => ""), r"&#?\w+;" => " "), r"\s+" => " "))
    heads = Dict(p => unique([txt(m.captures[1]) for m in eachmatch(r"<h[23][^>]*>(.*?)</h[23]>"s, get(PAGES_RAW, p, ""))]) for p in keys(PAGE_TITLES))
    nuse = Dict{String,Int}(); for hs in values(heads), h in hs; nuse[h] = get(nuse, h, 0) + 1; end
    function extra(p)
        m = match(r"<p class=\"lead[^\"]*\">(.*?)</p>"s, get(PAGES_RAW, p, ""))
        first(join(vcat(m === nothing ? String[] : [first(txt(m.captures[1]), 200)], [h for h in heads[p] if nuse[h] <= 25]), " | "), 500)
    end
    rows = ["[\"$(js(p))\",\"$(js(sup_text(t)))\",\"$(js(secname(p)))\",\"$(js(extra(p)))\"]" for (p, t) in sort(collect(PAGE_TITLES))]
    "window.MF_PAGES = [\n" * join(rows, ",\n") * "\n];\n"
end

const NAV = [("getting-started.html", "Getting started"), ("reference/index.html", "Reference"), ("analyses/index.html", "Analysis examples"), ("plots.html", "Plots"),
             ("function-map.html", "Function map"), ("tips.html", "Tips"), ("notes/index.html", "Tips and notes"), ("recipes.html", "Recipes"), ("datasets.html", "Datasets"), ("help.html", "Help"), ("faq.html", "FAQ"),
             ("features.html", "Features"), ("compared-with-r.html", "Compared with R"), ("match-r.html", "How closely we match R"), ("three-way.html", "R, Python and Julia compared"),
             ("verification.html", "Verification"), ("limitations.html", "Limitations"), ("news.html", "News"), ("updates.html", "Updates"), ("credits-and-links.html", "Credits and links")]


# ---------------------------------------------------------------- wording filter (no "port" in page text)
# Data-derived text (evidence, cross.json, docstrings) is passed through these rules when a page is laid out.
const PLAIN_RULES = [
    "<code>COMPATIBILITY.md</code>" => "the compatibility notes in the repository",
    "(COMPATIBILITY.md)" => "(see the compatibility notes in the repository)",
    "&#40;COMPATIBILITY.md&#41;" => "&#40;see the compatibility notes in the repository&#41;",
    "the PORT library&#39;s routine DRMNF" => "the routine DRMNF of the Fortran library that R&#39;s nlminb() calls",
    "the PORT library's routine DRMNF" => "the routine DRMNF of the Fortran library that R's nlminb() calls",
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
    "a port of " => "a Julia translation of ",
    "Ported with" => "Implemented with",
    "(W2 rma.ls port)" => "(W2 rma.ls)",
    "in either port" => "in either Python or Julia",
    "the Python port" => "metafor for Python",
    ", port gets" => ", metafor for Julia gets",
    "; ports agree" => "; Python and Julia agree",
    "the Julia port" => "metafor for Julia",
    "Julia port" => "metafor for Julia",
    "the other port" => "Python",
    "The port&#39;s" => "Metafor for Julia's",
    "The port's" => "Metafor for Julia's",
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
    "The port " => "The Julia version ",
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
    s = replace(s, r"(?<=\w) W\d(?= (?:helpers|escalc methods|reshape|rma|influence family|follow-up|gaps|provenance))" => "")
    s = replace(s, r"\bW\d(?= (?:helpers|escalc methods|reshape|rma|influence family|follow-up|gaps|provenance))" => "")
    s = replace(s, r"\bproject notess\b" => "project notes")
    for (k, nm) in (("1", "effect-size suite"), ("2", "univariate-model suite"), ("3", "plot suite"), ("4", "diagnostics suite"), ("5", "multivariate-model suite"), ("6", "glmm and utilities suite"))
        s = replace(s, Regex("\\bW$(k)\\b") => nm)
    end
    s = replace(s, "suite own suite" => "suite")
    s = replace(s, "row ' " => "row '")
    s = replace(s, "in my run" => "in the report's own run", "in my re-run" => "in the report's own re-run")
    s = replace(s, r"\bthe the\b" => "the", r"\bthe project notes the project notes\b" => "the project notes")
    # internal module, helper and file names
    s = replace(s, "measured through the InfluenceFamily module" => "measured through the influence functions")
    s = replace(s, r"(?:<code>)?InfluenceFamily\.rma_mv_with_data(?:</code>)?" => "the refit used for the influence diagnostics")
    s = replace(s, r"\(method (?:<code>)?ranef\(::InfluenceFamily\.MvRefit\)(?:</code>)?\)" => "(a separate method of <code>ranef</code>)")
    s = replace(s, r"(?:<code>)?InfluenceFamily\.(?:MhPetoRefit|MvRefit)(?:</code>)?" => "an internal type", r"\bInfluenceFamily\b" => "influence")
    s = replace(s, r"(?:<code>)?RRngCore(?:</code>)?" => "the package's own random-number generator")
    s = replace(s, r"(?:<code>)?w[0-9]_(?:cumul|gosh|density|rutil|util)(?:\.jl)?(?:</code>)?" => "an internal helper")
    s = replace(s, r"\(an internal helper, not exported\)" => "(not exported)")
    s = replace(s, r"\binternal helper(?: an internal helper)+" => "internal helper")
    s = replace(s, r"(?:<code>)?_[a-zA-Z][A-Za-z0-9_]*(?:</code>)?(?= returns NaN)" => "the wrapper")
    s = replace(s, r"\bintegrator\b" => "package maintainers")
    s = replace(s, r"(?:<code>)?InfluenceFamily\.\w+(?:</code>)?" => "the multivariate fitting function")
    s = replace(s, r"\bpilot Escalc\b" => "Escalc", r"\bpilot tests\b" => "older tests", r"\ba pilot\b" => "an earlier", r"\bpilot\b" => "earlier")
    s = replace(s, r"tr_list_rma_vcovmat\.jl" => "the package source")
    s = replace(s, r"Metafor\.cumul_plot_data\(" => "cumul(", r"\bcumul_plot_data\b" => "cumul")
    s = replace(s, "an internal helper (not exported) rather than" => "a helper that is not exported rather than")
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

banner(root) = """<p class="notice">Preview built $(BUILD_DATE), not yet released. <strong>Not verified</strong> means no comparison with R is on record; <a href="$(root)verification.html">Verification</a> lists what was compared.</p>"""
const COPYRIGHT_LINE = "Copyright (C) Wolfgang Viechtbauer (original R package metafor). Copyright (C) 2026 Shinichi Nakagawa, Yefeng Yang and Wolfgang Viechtbauer (Julia version). GPL-2.0-only."
const SITE_FOOTER = """<p>$(COPYRIGHT_LINE)</p>
<p>Metafor.jl (metafor for Julia), by Shinichi Nakagawa, Yefeng Yang and Wolfgang Viechtbauer, is translated from the R package <strong>metafor</strong> by <strong>Wolfgang Viechtbauer</strong> (metafor 5.3-4, pinned commit 0031b3e), licensed under GPL (>= 2). The code is derived from metafor, Copyright (C) Wolfgang Viechtbauer, and modified here (translated to Julia, 2026); see the provenance notes in the repository. Metafor.jl itself is licensed under <strong>GPL-2.0-only</strong>.</p>"""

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

# GitHub link to the file and line where a name is defined (docstring location, else its first method); nothing if unknown
function source_url(name::String)
    sym = Symbol(name)
    isdefined(M, sym) || return nothing
    locs = Tuple{String,Int}[]
    b = Base.Docs.Binding(M, sym)
    md = get(Base.Docs.meta(M), b, nothing)
    if md !== nothing
        for (_, d) in md.docs
            p = get(d.data, :path, nothing); l = get(d.data, :linenumber, nothing)
            p === nothing || l === nothing || push!(locs, (string(p), Int(l)))
        end
    end
    if isempty(locs)
        f = getfield(M, sym)
        if f isa Function
            for m in methods(f)
                parentmodule(m) === M && push!(locs, (string(m.file), Int(m.line)))
            end
        end
    end
    srcdir = joinpath(REPO, "src") * "/"
    locs = filter(x -> startswith(x[1], srcdir), locs)
    isempty(locs) && return nothing
    p, l = first(sort(locs, by = x -> (x[1], x[2])))
    l2 = def_end_line(p, l)
    push!(SRC_LINKS, string(GH_REPO, "/blob/", GH_REF, "/src/", p[length(srcdir)+1:end], "#L", l, l2 === nothing ? "" : "-L$(l2)"))
    # the page holds a placeholder until it is laid out: the wording filter runs on the page text before that, and the
    # real path (src/port/...) is put in afterwards, so the link carries the plain folder name
    "@@SRCLINK$(length(SRC_LINKS))@@"
end
# The published site: the public repository does not hold these source files, so the location is plain text (file name and lines), not a link.
publish_build() = !isempty(get(ENV, "METAFOR_PUBLISH", "")) || get(ENV, "METAFOR_LINKS_MODE", "local") == "public"
function source_plain(url)
    m = match(r"/([^/#]+)#L(\d+)(?:-L(\d+))?\z", url)
    m === nothing && return ""
    "Defined in the package source, lines " * m.captures[2] * (m.captures[3] === nothing ? "" : " to " * m.captures[3])
end
const SRC_LINKS = String[]
fill_src_links(html) = replace(replace(html, r"@@SRCLINK(\d+)@@" => (m -> SRC_LINKS[parse(Int, m[10:end-2])])), r"@@SRCTEXT(\d+)@@" => (m -> source_plain(SRC_LINKS[parse(Int, m[10:end-2])])))
# last line of the docstring-plus-definition (or of the definition) that starts on line l of file p; nothing if it does not parse
function def_end_line(p, l)
    text = read(p, String); cu = codeunits(text); off = 1
    for _ in 1:l-1
        off = findnext(==(UInt8('\n')), cu, off); off === nothing && return nothing; off += 1
    end
    ex, nxt = try Meta.parse(text, off; greedy = true, raise = false) catch; return nothing end
    (ex isa Expr && ex.head in (:error, :incomplete)) && return nothing
    s = rstrip(text[1:prevind(text, nxt)])
    count(==(UInt8('\n')), codeunits(s)) + 1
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
    s == "Union{}" && return "General help text (all methods)"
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

const LIVE = Dict{String,Any}()   # function name => its live source definitions (LiveSig.live_defs)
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
            LIVE[String(n)] = live_defs(v, M); EXPORT_DOCS[String(n)] = something(raw, "")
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
const NOISE_NOTES = JSON.parsefile(joinpath(ROOT, "noise_notes.json"))   # written reasons (R's own noise) shown on the page of a Partly name; no effect on any label or count
const NAMEMAP = JSON.parsefile(joinpath(SHARED, "name-map.json"))["names"]
# An entry may carry a "jl" block: fields that hold for the Julia name only when the same spelling maps differently in the two versions (the file stays identical in both worktrees).
for (_, v) in NAMEMAP; haskey(v, "jl") && for (k, x) in v["jl"]; k == "why" || (v[k] = x); end; end
const SECTIONS = [(s["title"], s["desc"], String[]) for s in PKG["sections"]]
const JULIA_SECTION = ("Julia-side types and helpers", "Names with no R function of the same name: result containers (the objects that functions return), plot-layout functions and data-frame helpers. For example, the not-implemented error is raised when an R option is not available in Julia yet.", String[])
# Data containers that hold your data table or its columns. They are plain building blocks, so they are listed last, apart from the functions you call.
const DATA_TYPES = Set(["Escalc", "EscalcFrame", "EsFrame", "EsCol", "EsFactor", "ECol", "EFactor", "HelperFrame", "HFactor", "HMatrix", "MatrixColumn", "NamedVec", "RArray", "RFactor", "RFrame", "RList", "FmtChar"])
# ---------------------------------------------------------------- translation tests (shared/tr-runs-jl.json, from shared/parse_tr_runs.py)
# Names added to the name map after the verification reports (field "added") get evidence only from the translation
# test files (test/port/runtests_tr_*.jl), which compare Julia with stored R 5.3-4 output. One row per set of files
# covering the same names. A name is a member with figures ("names") when its R name is named in the file's header
# comment, and a member without figures of its own ("loose") when it only occurs in the code. The test files count
# assertions, not R cases, so no R case count and no tolerance are read from them (the header's own wording is quoted).
# working words in the test-file headers, replaced by plain ones when the header is quoted
function tr_header_words(h)
    t = tr_header_words0(h)
    # sentences about how the test file was wired into the package (project-internal), and source file names
    sents = split(t, r"(?<=[.!?])\s+")
    sents = filter(x -> !occursin(r"integrator|not yet included|is included here until|flat, included into|includes the group file|is loaded into the module here|Not yet included", x), sents)
    t = join(sents, " ")
    t = replace(t, r"\s*\((?:src/)?tr_[\w]+\.jl(?: \(wrapper\))?\)" => "", r"(?:src/)?tr_[\w]+\.jl(?: \(wrapper\))?" => "the Julia source file")
    t = replace(t, r"\(Export names \(for the integrator\)[^)]*\)" => "")
    t
end
tr_header_words0(h) = replace(string(h), "test/port/" => "test/", "src/port/" => "src/", r"planning/[\w/.-]+\.md" => "the trace comparison rule", r"\bthe Julia (\S+) port\b" => s"the Julia \1 version", r"\b(\S+) port\b(?= stores)" => s"\1 version", r"\bThe plot ports\b" => "The Julia plot functions", r"\bthis port\b" => "the Julia version", r"\bports?\b" => "Julia version")
const TR_RUNS = let f = joinpath(SHARED, "tr-runs-jl.json"); isfile(f) ? JSON.parsefile(f) : nothing; end
function tr_evidence!()
    TR_RUNS === nothing && return 0
    known = Set(n for e in EVIDENCE for n in vcat(e.names, e.loose))
    added = Set(k for (k, v) in NAMEMAP if haskey(v, "added"))
    files_of = Dict{String,Vector{Any}}()
    exported = Set(EXPORT_NAMES)
    hdr_names(r, n) = (pr = nmget(n, "primary_r"); pr !== nothing && occursin(Regex("(?<![A-Za-z0-9_.])" * replace(string(pr), r"([.\[\]$()<-])" => s"\\\1") * "(?![A-Za-z0-9_.])"), string(r["header"])))
    for r in TR_RUNS["runs"], n in r["names_in_file"]
        # a new name, or a name with no other record whose R name the file's header names
        (n in exported && !(n in known) && (n in added || hdr_names(r, n))) && push!(get!(files_of, n, Any[]), r)
    end
    bykey = Dict{Vector{String},Vector{String}}()
    for (n, rs) in files_of; push!(get!(bykey, sort([r["file"] for r in rs]), String[]), n); end
    nadd = 0
    for (k, ns) in sort(collect(bykey); by = first)
        rs = [r for r in TR_RUNS["runs"] if r["file"] in k]
        hdr = join([string(r["header"]) for r in rs], " ")
        named(n) = (pr = nmget(n, "primary_r"); pr !== nothing && occursin(Regex("(?<![A-Za-z0-9_.])" * replace(pr, r"([.\[\]$()<-])" => s"\\\1") * "(?![A-Za-z0-9_.])"), hdr))
        nm = sort([n for n in ns if named(n)]); lo = sort([n for n in ns if !named(n)])
        res = String[]; gap = String[]
        for r in rs
            s = r["summary"]; stem = replace(replace(r["file"], r"^runtests_tr_" => ""), ".jl" => "")
            if s === nothing
                push!(gap, "the run of $(stem) did not finish (exit $(r["exit"])), so it has no result")
            else
                push!(res, "$(s["pass"]) pass, $(s["fail"]) fail, $(s["error"]) error, $(s["broken"]) broken ($(stem); exit $(r["exit"]))")
                s["error"] > 0 && push!(gap, "$(s["error"]) assertion(s) in $(stem) ended in an error")
            end
        end
        isempty(res) && pushfirst!(res, "0 pass recorded")
        title = "Translation tests: " * join([replace(replace(f, r"^runtests_tr_" => ""), ".jl" => "") for f in k], " and ")
        gid = "tr-" * slug(join(k, "-"))[1:min(end, 60)]
        while haskey(TRCOUNT, gid); gid *= "x"; end   # the shortened ids of two groups can be the same
        np = sum((r["summary"] === nothing ? 0 : r["summary"]["pass"]) for r in rs)
        nt = sum((r["summary"] === nothing ? 0 : sum(r["summary"][x] for x in ("pass", "fail", "error", "broken"))) for r in rs)
        TRCOUNT[gid] = (np, nt)
        for n in nm; NAME_GROUP[n] = gid; end
        push!(EVIDENCE, Ev(gid, title, nm, lo,
            "no R case count recorded (the test files count assertions, not R cases)",
            join(res, "; ") * " (one run on $(TR_RUNS["run_date"]), working copy)",
            join(gap, "; "), join(k, ", "); note = "From the test file header (folder names shortened): " * tr_header_words(hdr)))
        nadd += 1
    end
    nadd
end
const NTR = Ref(0)

# exports that the shared name map does not know yet (new exports): listed here, never a build failure
const UNPLACED_SECTION = ("Not placed in a section yet", "New names that the shared name map does not list yet, so their R counterpart and section are not known to this build. Each has its own page.", String[])
const BUILD_NOTES = String[]
note!(msg) = (msg in BUILD_NOTES || (push!(BUILD_NOTES, msg); println(stderr, "NOTE (not an error): ", msg)); nothing)
nmget(name, key) = (nm = get(NAMEMAP, name, nothing); nm === nothing ? nothing : nm[key])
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
    nm === nothing && (note!("export '$name' is not in shared/name-map.json; it is listed under '$(UNPLACED_SECTION[1])'. Add it with shared/add_new_exports.py"); return RRef[])
    rd = nm["rd"] === nothing ? "" : string(nm["rd"])
    [RRef(string(r), rd) for r in nm["r_names"]]
end

function primary(name, refs)
    isempty(refs) && return nothing
    nm = NAMEMAP[name]
    RRef(string(nm["primary_r"]), string(nm["rd"]))
end

# ---------------------------------------------------------------- R help topics (rd/*.json: the R metafor 5.3-4 help pages, translated for Julia)
# Each exported function is mapped to the help topic that documents it (an Rd file documents several functions,
# and a method is documented on its generic's page). The page of a function shows that topic in R's order.
const RDDIR = joinpath(ROOT, "rd")
const RMAN = get(ENV, "METAFOR_RMAN", joinpath(dirname(RNEWS), "man"))           # the pinned R man/*.Rd (for R's own example code)
const AUTHOR_LINE = "Wolfgang Viechtbauer (R metafor); Julia version by Shinichi Nakagawa, Yefeng Yang and Wolfgang Viechtbauer"
const R_AUTHOR_FALLBACK = "Wolfgang Viechtbauer (wvb@metafor-project.org, https://www.metafor-project.org)."
const JULIA_AUTHOR_LINE = "Julia version (metafor for Julia): Shinichi Nakagawa, Yefeng Yang and Wolfgang Viechtbauer."
function load_rd(dir)
    out = Dict{String,Any}()
    isdir(dir) || return out
    for f in sort(readdir(dir)); endswith(f, ".json") || continue
        d = JSON.parsefile(joinpath(dir, f)); out[string(d["topic"])] = d
    end
    out
end
const RD = load_rd(RDDIR)
split_natives(s) = s === nothing ? String[] : String[replace(strip(p), r"^Base\." => "") for p in split(string(s), r"\s*/\s*") if !isempty(strip(p))]
# R names in an Rd "r_name" field such as "rstandard.rma.uni / .rma.mh" or "anova.rma (two models)"
function clean_rnames(s)
    s === nothing && return String[]
    t = replace(string(s), r"\s*\([^)]*\)" => "")
    String[String(strip(p)) for p in split(t, r"\s*[,/]\s*") if occursin(r"^[A-Za-z\[$]", strip(p))]
end
const RD_OF = Dict{String,Vector{Tuple{String,String}}}()   # Julia name => [(topic, R name field)]
for t in sort(collect(keys(RD))), fn in RD[t]["native"]["functions"], n in split_natives(fn["native_name"])
    push!(get!(RD_OF, n, Tuple{String,String}[]), (t, something(fn["r_name"], "")))
end
# where the generic topic is not the page a reader wants (the generic has no examples of its own, or the name map points to a side page)
const TOPIC_OVERRIDE = Dict("forest" => "forest.rma", "logLik" => "fitstats", "vcov" => "vcov.rma", "rtext" => "print.rma",
    "cooks_distance" => "influence.rma.uni", "dfbetas" => "influence.rma.uni", "hatvalues" => "influence.rma.uni",
    "fit_call" => "formula.rma", "as_data_frame" => "methods.anova.rma")
function topics_of(name)
    c = String[t for (t, _) in get(RD_OF, name, Tuple{String,String}[])]
    rd = nmget(name, "rd"); (rd !== nothing && haskey(RD, string(rd))) && push!(c, string(rd))
    unique(c)
end
function primary_topic(name)
    c = topics_of(name); isempty(c) && return nothing
    o = get(TOPIC_OVERRIDE, name, nothing); (o !== nothing && o in c) && return o
    rd = nmget(name, "rd"); (rd !== nothing && string(rd) in c) && return string(rd)
    for (t, r) in get(RD_OF, name, Tuple{String,String}[]); t in clean_rnames(r) && return t; end
    first(c)
end
# Fill in the R names and section of exports that the shared name map lists without an R name, from the help pages
# (the shared file is not changed; only this build's copy).
function augment_namemap!(exports)
    n = 0
    for e in exports
        e.isfun || continue
        pt = primary_topic(e.name); pt === nothing && continue
        own = String[r for (t, f) in get(RD_OF, e.name, Tuple{String,String}[]) if t == pt for r in clean_rnames(f)]
        rn = unique(vcat(own, String[r for (t, f) in get(RD_OF, e.name, Tuple{String,String}[]) for r in clean_rnames(f)]))
        nm = get!(NAMEMAP, e.name) do
            Dict{String,Any}("r_names" => Any[], "primary_r" => nothing, "rd" => nothing, "section" => nothing, "r_class" => nothing, "in_py" => false, "in_jl" => true)
        end
        if isempty(nm["r_names"]) && !isempty(rn)
            nm["r_names"] = rn; nm["primary_r"] = first(rn); nm["rd"] === nothing && (nm["rd"] = pt); n += 1
        end
        (nm["section"] === nothing && !isempty(nm["r_names"])) && (nm["section"] = get(PKG["rd_first_section"], pt, nothing))
    end
    n
end
const TOPIC_OWNERS = Dict{String,Vector{String}}()   # topic => exported functions whose main topic it is (the first one carries the page)
const SECONDARY_OF = Dict{String,Vector{String}}()   # export => other topics that also document it
function assign_topics!(exports)
    for e in exports
        e.isfun || continue
        pt = primary_topic(e.name); pt === nothing && continue
        push!(get!(TOPIC_OWNERS, pt, String[]), e.name)
        SECONDARY_OF[e.name] = [t for t in topics_of(e.name) if t != pt]
    end
    for (t, ns) in TOPIC_OWNERS
        exact(n) = any(f -> t in clean_rnames(f[2]) && f[1] == t, get(RD_OF, n, Tuple{String,String}[]))
        sort!(ns; by = n -> (exact(n) ? 0 : 1, length(n), n))
    end
end
# the 58 transf_* functions share one R help page: one shared page (transf.html) lists them with an anchor each, their own pages are short
const SHARED_TOPICS = Set(["transf"])
topic_file(t) = t in SHARED_TOPICS ? "$(t).html" : isempty(get(TOPIC_OWNERS, t, String[])) ? "topic-$(t).html" : fname(TOPIC_OWNERS[t][1], false)
# The pinned Rd file of a topic, read with RdParse: R's section order, its \item names, its \subsection titles and
# its example code (\dontrun blocks kept and marked as R marks them). Pages follow this structure, not the JSON's.
const RDS = Dict{String,Any}()
function rdinfo(t)
    get!(RDS, t) do
        f = joinpath(RMAN, t * ".Rd")
        isfile(f) || (warn!("R help file not found for topic $t: $f"); return nothing)
        s = rd_read(f); top = rd_top(s)
        blk(tag) = (b = [x[3] for x in top if x[1] == tag]; isempty(b) ? nothing : b[1])
        a = blk("arguments"); dt = blk("details")
        (expected = rd_sections_expected(s), groups = a === nothing ? Vector{String}[] : rd_item_groups(a),
         itemtext = a === nothing ? Dict{String,String}() : rd_item_texts(a),
         subs = dt === nothing ? Tuple{Int,String}[] : rd_subsections(dt),
         top = top,
         pre = dt === nothing ? String[] : rd_preformatted(dt),
         pre_anchor = dt === nothing ? String[] : rd_preformatted_anchor(dt),
         examples = rd_examples_code(s), usage = something(blk("usage"), ""), seealso = blk("seealso"))
    end
end
rd_examples(t) = (ri = rdinfo(t); ri === nothing ? nothing : ri.examples[1])
# working words in the comments of the translated example scripts, replaced by plain ones (every comment is kept)
const SCRIPT_WORDS = [r"translated to the Julia port" => "translated to Julia", r"\bthe Julia port\b" => "the Julia version", r"\bThe port\b" => "The Julia version",
    r"\bthe port\b" => "the Julia version", r"\bnot ported\b" => "not translated yet", r"\bported\b" => "translated", r"\bport\b" => "Julia version",
    r" ?\([WS]\d version\)" => "", r"\([WS]\d version, " => "(", r"\(the [WS]\d version\)" => "", r"\bthe [WS]\d\b" => "the internal", r"\b[WS]\d version\b" => "internal version",
    # what happened when the R reference output was recorded, not a property of R
    r"\bfails? in R itself\b" => "failed when the R reference output was recorded",
    # Rd markup in prose: R's \dontrun{} is "R's not-run block"
    r"\b(?:inside|in) \\dontrun\{\}" => "in R's not-run block", r"\\dontrun\{\}" => "R's not-run block", r"\\dontrun\b" => "R's not-run block"]
script_words(s) = (for (a, b) in SCRIPT_WORDS; s = replace(s, a => b); end; s)
# Display fixes for comments the audit of 2026-11-28 found stale (checked against the code then)
const DISPLAY_FIXES = ["Metafor.InfluenceFamily.leave1out(res; cluster=dat.alloc)   # the exported leave1out has no cluster argument" => "leave1out(res; cluster=dat.alloc)"]
# the text of the first argument of a macro call written as `@m arg k=v ...` (the longest prefix that is exactly one argument)
function first_macro_arg(rest::AbstractString)
    cuts = [i for i in eachindex(rest) if rest[i] == ' ']; push!(cuts, ncodeunits(rest) + 1)
    best = nothing
    for c in cuts
        txt = rest[1:prevind(rest, c)]
        ex = try Meta.parse("@x " * txt; raise = false) catch; nothing end
        (ex isa Expr && ex.head === :macrocall) || continue
        count(a -> !(a isa LineNumberNode), ex.args[2:end]) == 1 && (best = c)
    end
    best === nothing ? (String(rest), "") : (String(rest[1:prevind(rest, best)]), String(rest[best:end]))
end
# The translated scripts carry a small recording harness (include of _harness/rdrec.jl, @rec/@step, rd_data, rd_load)
# that compares them with R. The page shows them without it, so that they can be copied and run as they are.
function reader_script(src::AbstractString)
    out = String[]; dedent = nothing; hidden = false
    for l0 in split(script_words(src), '\n')
        l = String(l0); s = strip(l)
        # helper code that only serves the comparison with R (re-keying a result in R's layout) is not shown
        s == "# harness:begin" && (hidden = true; continue)
        s == "# harness:end" && (hidden = false; continue)
        hidden && continue
        for (a, b) in DISPLAY_FIXES; l = replace(l, a => b); end
        (startswith(s, "include(") && occursin("_harness", s)) && continue
        startswith(s, "# @rec ") && continue
        occursin(r"^(?:[^#]*\|\|\s*)?rd_load\(", s) && continue
        occursin(r"^using \.RdRec", s) && continue
        if (m = match(r"^(\s*)@step\s+(?:\"[^\"]*\"|[A-Za-z_]\w*)\s+begin\s*(#.*)?$", l)) !== nothing
            dedent = m.captures[1]; m.captures[2] === nothing || push!(out, m.captures[1] * m.captures[2]); continue
        end
        if dedent !== nothing
            if occursin(Regex("^" * dedent * "end\\s*(#.*)?\$"), l)
                dedent = nothing; continue
            end
            startswith(l, dedent * "    ") && (l = dedent * l[length(dedent)+5:end])
        end
        l = replace(l, r"@step\s+(?:\"[^\"]*\"|[A-Za-z_]\w*)\s+" => "")
        if (m = match(r"^(.*?)@rec\s+(?:\"[^\"]*\"|[A-Za-z_]\w*)\s*(.*)$", l)) !== nothing
            pre, rest = m.captures
            arg, tail = first_macro_arg(rest)
            cm = findfirst('#', tail); comment = cm === nothing ? "" : "   " * tail[cm:end]
            argc = strip(replace(arg, r"#.*$" => ""))
            (argc in ("", "nothing") && isempty(strip(pre))) && ((c = match(r"#.*$", arg * comment)) === nothing || push!(out, strip(c.match)); continue)
            l = pre * rstrip(arg) * comment
        end
        # the re-keying helpers of the comparison are dropped from the shown call: vifrec(vif(res)) is shown as vif(res)
        l = replace(l, r"^(\s*)(?:vifrec|vif_named)\((.*); rename=true\)(\s*(?:#.*)?)$" => s"\1\2\3", r"^(\s*)(?:vifrec|vif_named)\((.*)\)(\s*(?:#.*)?)$" => s"\1\2\3",
                    r"^(\s*)Dict\(\"beta\" => vifrec\(v\[\"beta\"\]\), \"alpha\" => vifrec\(v\[\"alpha\"\]\)\)" => s"\1v")
        l = replace(l, r"\brd_data\(\"(dat\.[^\"]+)\"\)" => s"read_metadat(\"\1\")")
        # an R 'datasets' table (mtcars, ...) is not bundled: the line says how to make the CSV file it reads
        if (m = match(r"\brd_data\(\"([^\"]+)\"\)", l)) !== nothing
            nm = m.captures[1]
            l = replace(l, m.match => "read_metadat(\"$nm\"; file=\"$nm.csv\")") * "   # $nm.csv: R's $nm table, saved in R with write.csv($nm, \"$nm.csv\", row.names = FALSE); it is not bundled with Metafor"
        end
        # comments that name the recording harness or a source file
        l = replace(l, r"\s+(?:for|by|in|with) @rec\b" => "", r"\s*\((?:[\w./]+\.jl)\)" => "", r"\s*\(see [\w./]+\.jl\)" => "")
        if startswith(strip(l), "#") && occursin(r"dontrun|not-run block", l)
            l = replace(l, r"(?:,?\s*(?:and|so)\s+(?:they\s+)?(?:are|is)\s+not translated|:\s*not translated|\s*and are not translated)" => "; translated in the not-run block below (not run by default, as in R)")
        end
        push!(out, l)
    end
    while !isempty(out) && isempty(strip(out[end])); pop!(out); end
    code = join(out, "\n")
    # a loop over recording keys ("L84", ...) zipped with the values: only the values are needed without the harness
    code = replace(code, r"for \((\w+), (\w+)\) in zip\(\((?:\"L\d+\",?\s*)+\),\s*(\((?:[^()]|\([^()]*\))*\))\)" => s"for \2 in \3")
    # a loop over tuples whose first element is the recording key: the key is dropped from each tuple
    code = replace(code, r"(?m)^(\s*)for \((\w+), ([^)]*)\) in (.*\"L\d+\".*)$" => function (l)
        m = match(r"^(\s*)for \((\w+), ([^)]*)\) in (.*)$", l)
        m[1] * "for (" * m[3] * ") in " * replace(m[4], r"\"L\d+\",\s*" => "")
    end)
    code
end
# Julia names of the R functions that an R help topic documents (for counting calls in the examples)
function julia_names_for(t, g)
    out = String[]
    for fn in RD[t]["native"]["functions"]
        rs = clean_rnames(fn["r_name"])
        any(r -> r == g || startswith(r, g * "."), rs) && append!(out, split_natives(fn["native_name"]))
    end
    push!(out, replace(g, "." => "_"))
    unique(filter(n -> occursin(r"^[A-Za-z_][A-Za-z0-9_!]*$", n), out))
end
r_callables(t) = (u = rdinfo(t).usage; filter(g -> occursin(r"^[A-Za-z][A-Za-z0-9._]*$", g), unique(vcat([m[1] for m in eachmatch(r"\\method\{([^{}]+)\}\{[^{}]+\}", u)], [m[1] for m in eachmatch(r"(?m)^\s*([A-Za-z][A-Za-z0-9._]*)\s*\(", u)]))))
nocomment(code) = join([replace(l, r"#.*$" => "") for l in split(code, '\n')], "\n")
count_r_calls(code, g) = length(collect(eachmatch(Regex("(?<![A-Za-z0-9_.\$])\\Q" * g * "\\E\\s*\\("), nocomment(code))))
count_jl_calls(code, names) = length(collect(eachmatch(Regex("(?<![A-Za-z0-9_.\$])(?:Metafor\\.(?:[A-Za-z0-9_]+\\.)*)?(?:" * join(names, "|") * ")\\s*\\("), nocomment(code))))
# the Julia argument names that one row of the help page's argument table names
function arg_ids(native)
    s = replace(string(something(native, "")), r"\s*\([^)]*\)" => "")
    out = String[]
    for p in split(s, r"\s*[,;/]\s*")
        p = replace(strip(p), r"\.\.\.$" => "")
        occursin(r"^[A-Za-z_][A-Za-z0-9_!]*$", p) && push!(out, p)
    end
    out
end
linkify(h) = replace(h, r"https?://[^\s<>\"]+[^\s<>\".,;:)]" => (u -> "<a href=\"$u\">$u</a>"))
# inline markup of the translated R help text: `code` becomes <code>, URLs become links (equations stay $...$ for KaTeX)
codeify(h) = replace(h, r"`([^`\n]+)`" => (m -> code_span(m[2:end-1])))
# an R function name in code is shown with the name of the Julia function for it, linked to its page
const RJ = Dict{String,String}()
function julia_for_r(x)
    x in EXPORT_NAMES && return x
    if isempty(RJ)
        for (j, v) in NAMEMAP, r in something(get(v, "r_names", nothing), Any[]); j in EXPORT_NAMES && get!(RJ, string(r), j); end
    end
    for c in (x, x * ".rma", x * ".rma.uni", x * ".default")
        haskey(RJ, c) && return RJ[c]
        o = get(TOPIC_OWNERS, c, String[]); isempty(o) || return o[1]
    end
    nothing
end
function code_span(x)
    occursin(r"^[A-Za-z][A-Za-z0-9._]*$", x) || return "<code>$x</code>"
    j = isempty(EXPORT_NAMES) ? nothing : julia_for_r(x)
    j === nothing ? "<code>$x</code>" : "<a href=\"$(fname(String(j), isdefined(M, Symbol(j)) && getfield(M, Symbol(j)) isa Type))\"><code>$(esc(j))</code></a>"
end
rich(s) = linkify(codeify(esc(s)))
# a paragraph that keeps its line breaks is an Rd \preformatted block (a table or a code layout): shown in <pre>
# Julia-specific sentences inside R's help text (a sentence that mentions Julia, or says what R does, and that R's own
# help page does not contain) are wrapped in <span class="jl-note"> so that R's words and ours are told apart.
const CUR_RTEXT = Ref{Union{Nothing,String}}(nothing)     # squashed text of the R help page being laid out
const JL_MARK = r"\bJulia\b|\bIn R\b|\bin R\b|\bR's\b|[Nn]ot available yet|\b[Nn]ot implemented\b|\bnot translated\b"
function mark_julia(s::AbstractString)
    CUR_RTEXT[] === nothing && return s
    parts = split(s, r"(?<=[.!?])\s+(?=[A-Z(\"'`\[])")
    changed = false
    out = map(parts) do p
        (occursin(JL_MARK, p) && !occursin(squash(p), CUR_RTEXT[])) || return String(p)
        changed = true
        "\u0001" * p * "\u0002"
    end
    changed ? join(out, " ") : String(s)
end
jl_spans(h) = replace(replace(h, "\u0001" => "<span class=\"jl-note\">"), "\u0002" => "</span>")
# A string of several prose paragraphs (blank lines between them and no indented line, or one long line per item of a numbered list) is not a
# layout: each paragraph becomes a <p>, so that its links, code and equations are rendered. Anything else with line breaks stays in <pre>.
function rdp(s)
    occursin('\n', s) || return "<p>" * jl_spans(rich(mark_julia(s))) * "</p>"
    raw = filter(l -> !isempty(strip(l)), split(rstrip(s), '\n'))
    prose = !any(l -> startswith(l, "  ") || startswith(l, "\t"), raw) && (!occursin(r"(?<!\n)\n(?!\n)", rstrip(s)) || all(l -> length(l) > 150, raw))
    prose || return "<pre class=\"preformatted\">" * esc(rstrip(s)) * "</pre>"
    join(("<p>" * jl_spans(rich(mark_julia(String(strip(l))))) * "</p>" for l in raw), "")
end
function see_link(x, root)
    x = string(x)
    any(e -> e == x, EXPORT_NAMES) && return "<a href=\"$(root)$(fname(x, false))\"><code>$(esc(x))</code></a>"
    haskey(RD, x) && return "<a href=\"$(root)$(topic_file(x))\"><code>$(esc(x))</code></a>"
    "<code>$(esc(x))</code>"
end
const EXPORT_NAMES = String[]
# ---- the Arguments table: one row per R \item of the pinned Rd, joined with the live Julia signature
# The cell wordings below are the only ones used (check.jl accepts only these).
const NO_JL = "<em>(no Julia argument)</em>"
const JL_ONLY = "<em>(Julia only)</em>"
const NA_CELL = "<em>(not applicable)</em>"
const REQUIRED = "(required)"
const NOT_AVAILABLE = "Not available yet in Julia."
const NO_EFFECT = "Accepted, with no effect in Julia."     # the keyword is in the signature so that calls written for R run; it changes nothing
const PARTLY = "Partly available in Julia."                # some values work, others raise an error; the note says which
# ordered union of the live arguments of the functions `fns` (internal names starting with `_` are not arguments a
# reader passes and are left out); `ndefs` and `defs_of` tell which methods take an argument
is_internal(n) = startswith(n, "_")
function live_args(fns)
    order = String[]; info = Dict{String,Any}(); splats = String[]; kwkeys = String[]; unknown = Symbol[]
    defs = [(f, d) for f in fns for d in get(LIVE, f, Any[])]
    for (i, (f, d)) in enumerate(defs)
        d.unknown === :none || push!(unknown, d.unknown); append!(kwkeys, d.kwkeys)
        for a in d.args
            is_internal(a.name) && continue
            if a.kind === :kwsplat; a.name in splats || push!(splats, a.name); continue; end
            dv = a.default === nothing ? (a.kind === :varargs ? "(any number)" : REQUIRED) : a.default
            if !haskey(info, a.name)
                push!(order, a.name); info[a.name] = (defaults = String[dv], kind = a.kind, defs = Int[i])
            else
                dv in info[a.name].defaults || push!(info[a.name].defaults, dv)
                i in info[a.name].defs || push!(info[a.name].defs, i)
            end
        end
    end
    unk = isempty(unknown) ? :none : length(unique(unknown)) > 1 ? :mixed : unknown[1]
    (order = order, info = info, splats = splats, kwkeys = unique(filter(!is_internal, kwkeys)), unknown = unk, defs = defs)
end
defcell(ds) = join([x in (REQUIRED, "(any number)", NOT_SET) ? x : "<code>$(esc(x))</code>" for x in ds], " or ")
const NOT_SET = "(not set)"   # a keyword that the method takes by name from its keyword splat: no default value
rnames_of(a) = String[String(strip(replace(p, r"\\dots" => "..."))) for p in split(replace(string(something(a["r_name"], "")), r"\s*\([^)]*\)" => ""), r"\s*[,/]\s*") if !isempty(strip(p))]
clean_note(n) = replace(strip(string(something(n, ""))), r"^(?:(?:In )?Julia:\s*)+" => "")
# R's own case for the first letter of a description (R writes "vector of length k ...")
function rd_case(desc, rdtxt)
    (isempty(desc) || rdtxt === nothing || isempty(rdtxt)) && return desc
    c = first(rdtxt); d0 = first(desc)
    (isletter(c) && isletter(d0)) || return desc
    (islowercase(c) ? lowercase(d0) : uppercase(d0)) * desc[nextind(desc, 1):end]
end
const CONTRADICTIONS = String[]
# does the source of these functions (the files their methods are defined in) raise the not-implemented error for keyword k?
function raises_np(fns, k)
    defs = [d for f in fns for d in get(LIVE, f, Any[])]
    fw = Set(x for d in defs for x in d.forwards)
    files = unique(vcat([d.file for d in defs], [d.file for d in values(LiveSig.DEFS) if d.fname in fw]))
    rx = Regex("\\b" * k * "\\b")
    any(f -> isfile(f) && any(l -> occursin(rx, l) && (occursin(r"NotImplementedInPort\(|not ported|NOT PORTED", l) || (occursin("@warn", l) && occursin(r"\bignored\b", l))), eachline(f)), files)
end
# what the keyword splat does with a keyword that no row names, measured from the source (LiveSig.unknown)
const UNKNOWN_TEXT = Dict(:warn => "Any other keyword is disregarded with a warning.", :error => "Any other keyword raises an error.",
                          :ignore => "Other keywords are accepted and not used.")
# the same behaviour, read from a translated note (nothing when the note does not say)
note_unknown(n) = occursin(r"disregarded|ignored with a warning"i, n) ? :warn : occursin(r"not accepted|raises? an error|[Nn]o further"i, n) ? :error :
    occursin(r"accepted\b.*\bnot used|silently ignored"i, n) ? :ignore : nothing
function splat_sentence(L, extra_keys, jsnote, t)
    s = isempty(extra_keys) ? "" : "Also takes these keywords by name: " * join(["<code>$(esc(k))</code>" for k in extra_keys], ", ") * ". "
    nu = note_unknown(jsnote)
    if !isempty(jsnote) && (nu === nothing || nu == L.unknown)
        return s * rich(jsnote)
    end
    if L.unknown === :mixed
        # the methods differ: say it per method
        grp = Dict{Symbol,Vector{String}}()
        for (f, d) in L.defs
            d.unknown === :none && continue
            push!(get!(grp, d.unknown, String[]), "<code>" * esc(split(usage_line(f, d), ';')[1]) * (occursin(';', usage_line(f, d)) ? "; ...)" : "") * "</code>")
        end
        return s * join(["For " * join(unique(v), ", ") * ": " * lowercasefirst(UNKNOWN_TEXT[k]) for (k, v) in sort(collect(grp); by = first)], " ")
    end
    nu === nothing || note!("$t: the translated note on R's ... ('$(jsnote)') does not match the live splat behaviour ($(L.unknown)); the page shows the live behaviour")
    s * get(UNKNOWN_TEXT, L.unknown, "")
end
# names that R's help text writes as \code{name} or \code{name = ...} anywhere (arguments R passes through ...)
function rd_code_names(t)
    f = joinpath(RMAN, t * ".Rd"); isfile(f) || return Set{String}()
    s = read(f, String)
    Set(String(m.captures[1]) for m in eachmatch(r"\\code\{([A-Za-z][A-Za-z0-9._]*)\s*(?:=[^{}]*)?\}", s))
end
# the description of an argument that only Julia has: the translated row, else the line of the docstring that names it
function jl_only_desc(n, fns, t)
    for f in fns
        e = get(EXPORT_DOCS, f, nothing); e === nothing && continue
        for l in split(e, '\n')
            m = match(Regex("^\\s*(?:[-*•]\\s*)?`?" * n * "(?:\\s*=[^`:]*)?`?\\s*(?:\\([^)]*\\))?\\s*(?::|–|-)\\s+(.+)\$"), l)
            m === nothing || return String(strip(m.captures[1]))
        end
    end
    # a docstring argument list in the source file of the function ("- `a`, `b`: ...")
    rx = Regex("^\\s*[-*]\\s+(?:`\\w+`,\\s*)*`" * n * "`(?:,\\s*`\\w+`)*\\s*(?:\\([^)]*\\))?\\s*:\\s+(.+)\$")
    for f in fns, d in get(LIVE, f, Any[]), l in LiveSig.srclines(d.file)
        m = match(rx, l); m === nothing || return String(strip(m.captures[1]))
    end
    haskey(JL_COMMON, n) && return JL_COMMON[n]
    t === nothing && return ""
    jo = get(RD[t], "julia_only", Dict{String,Any}())
    string(get(jo, n, ""))
end
# the same argument documented on another R help topic of these functions (forest.default for forest, ...):
# (translated row, topic) or nothing
function other_topic_row(n, fns, t)
    fw = unique([string(x) for f in fns for d in get(LIVE, f, Any[]) for x in d.forwards if string(x) in EXPORT_NAMES])
    near = unique(vcat([tt for f in fns for tt in topics_of(f)], [tt for f in topic_natives(t) for tt in topics_of(f)], [tt for f in fw for tt in topics_of(f)]))
    # an argument name whose meaning is the same everywhere may take its description from any help topic
    n in AMBIGUOUS_ARGS || (near = unique(vcat(near, sort(collect(keys(RD))))))
    for tt in near
        tt == t && continue
        for a in RD[tt]["arguments"]
            (n in arg_ids(a["native_name"]) || replace(n, "_" => ".") in rnames_of(a)) && !isempty(strip(string(something(a["description"], "")))) && return (a, tt)
        end
    end
    nothing
end
const EXPORT_DOCS = Dict{String,String}()   # function name => raw docstring text
const AMBIGUOUS_ARGS = Set(["names", "x", "object", "type", "colnames", "rownames", "y", "s", "i", "j", "value", "what", "fixed", "random"])
const JL_COMMON = Dict("io" => "The output stream (for example stdout) that the text is written to.")
function row_desc(a, desc0, ids_empty)
    na = a !== nothing && string(get(a, "availability", "")) == "not available yet"
    note = a === nothing ? "" : clean_note(get(a, "note", nothing))
    # a note about how Julia takes the argument says nothing when this function has no such argument
    ids_empty && !na && (note = "")
    occursin(r"^(?:Julia-only|Native|Python and Julia only)[^.]*\.?$"i, note) && (note = "")
    av = a === nothing ? "" : string(get(a, "availability", ""))
    lead = na ? "<strong>$(NOT_AVAILABLE)</strong> " : av == "accepted, no effect" ? "<strong>$(NO_EFFECT)</strong> " : av == "partly available" ? "<strong>$(PARTLY)</strong> " : ""
    lead * rich(desc0) * (isempty(note) ? "" : "<br><span class=\"small\">In Julia: $(rich(note))</span>")
end
fnlinks(fs) = join(["<a href=\"$(fname(f, false))\"><code>$(esc(f))</code></a>" for f in fs], ", ")
function args_table(t, fns; siblings = String[])
    L = live_args(fns)
    rows = String[]; covered = String[]; splat_done = Ref(false)
    jrows = t === nothing ? Any[] : RD[t]["arguments"]
    groups = t === nothing ? Vector{String}[] : rdinfo(t).groups
    rdt = t === nothing ? Dict{String,String}() : rdinfo(t).itemtext
    rdcodes = t === nothing ? Set{String}() : rd_code_names(t)
    sibL = Dict(f => live_args([f]) for f in siblings if !(f in fns))
    allr = Set(x for g in groups for rn in g for x in (rn, replace(rn, "." => "_")))
    # R's first argument and the Julia function's first positional argument are the same thing when no row names the latter
    # (one per method: its first positional argument other than an output stream, when no R row names it)
    fps = String[]
    for (_, d) in L.defs
        ps = [a.name for a in d.args if a.kind === :pos && a.name != "io" && !is_internal(a.name)]
        isempty(ps) || ps[1] in allr || ps[1] in fps || push!(fps, ps[1])
    end
    shownkeys = String[]; dots_note = Ref("")
    for (gi, grp) in enumerate(groups)
        i = findfirst(a -> any(r -> r in rnames_of(a), grp), jrows); a = i === nothing ? nothing : jrows[i]
        isdots = grp == ["..."]
        ids = a === nothing ? String[] : [x for x in arg_ids(a["native_name"]) if haskey(L.info, x)]
        (isempty(ids) && (a === nothing || a["native_name"] !== nothing)) && (ids = unique([x for rn in grp for x in (replace(rn, "." => "_"), rn) if haskey(L.info, x)]))
        gi == 1 && !isdots && (ids = unique(vcat(ids, fps)))
        # the positional alias of a keyword (vcalc(vi, cluster_; cluster=...)): the same argument, shown in its row
        for x in copy(ids); y = x * "_"; haskey(L.info, y) && !(y in ids) && push!(ids, y); end
        keyids = isempty(ids) && !isdots ? unique([x for rn in grp for x in (replace(rn, "." => "_"), rn) if x in L.kwkeys]) : String[]
        append!(covered, ids); append!(shownkeys, keyids)
        desc0 = a === nothing ? get(rdt, grp[1], "") : string(something(a["description"], ""))
        desc0 = rd_case(desc0, get(rdt, grp[1], nothing))
        rcell = join(["<code>$(esc(r))</code>" for r in grp], ", ")
        if isdots
            va = [n for n in L.order if L.info[n].kind === :varargs && !(n in covered)]
            append!(covered, va)
            nm_ = [x for x in ids if !(x in va)]
            ncell = isempty(L.splats) && isempty(va) && isempty(nm_) ? NO_JL : join(vcat(["<code>$(esc(x))</code>" for x in vcat(nm_, va)], ["<code>$(esc(x))...</code>" for x in L.splats]), ", ")
            dcell = join(unique(vcat([defcell(L.info[x].defaults) for x in nm_], isempty(va) ? String[] : ["(any number)"])), "; ")
            isempty(dcell) && (dcell = NA_CELL); splat_done[] = !isempty(L.splats)
            jsn = a === nothing ? "" : clean_note(get(a, "note", nothing))
            dots_note[] = jsn
            push!(rows, "<tr><td class=\"argname\">$ncell</td><td class=\"rname\">$rcell</td><td class=\"default\">$dcell</td><td>$(rich(desc0))<br><span class=\"small\">In Julia: @@DOTS@@</span></td></tr>")
            continue
        end
        if !isempty(ids)
            ncell = join(["<code>$(esc(x))</code>" for x in ids], ", ")
            dcell = join(unique([defcell(L.info[x].defaults) for x in ids]), "; ")
            desc = row_desc(a, desc0, false)
            any(x -> endswith(x, "_") && x[1:end-1] in ids, ids) && (desc *= " <span class=\"small\">" * join(["<code>$(esc(x))</code> is the same argument given by position" for x in ids if endswith(x, "_") && x[1:end-1] in ids], "; ") * ".</span>")
            na = a !== nothing && string(get(a, "availability", "")) == "not available yet"
            na && !occursin(r"\b(?:[Aa]ccepted|raises)\b", string(something(get(a, "note", nothing), ""))) && any(x -> L.info[x].kind === :kw && !raises_np(fns, x), ids) && push!(CONTRADICTIONS, "$t: $(join(grp, ", ")) is marked not available, but $(join(ids, ", ")) is a keyword of $(join(fns, "/")) and its source raises no not-implemented error for it")
        elseif !isempty(keyids)
            ncell = join(["<code>$(esc(x))</code>" for x in keyids], ", ")
            dcell = NOT_SET
            desc = row_desc(a, desc0, false) * " <span class=\"small\">A keyword taken by name through <code>$(esc(join(L.splats, ", ")))...</code>.</span>"
        else
            owners = [(f, x) for (f, S) in sibL for rn in grp for x in (replace(rn, "." => "_"), rn) if haskey(S.info, x)]
            if isempty(owners)
                ncell = NO_JL; dcell = NA_CELL; desc = row_desc(a, desc0, true)
            else
                xs = unique([x for (_, x) in owners]); fs = sort(unique([f for (f, _) in owners]))
                ncell = join(["<code>$(esc(x))</code>" for x in xs], ", ") * " <span class=\"small\">(argument of " * fnlinks(fs) * ")</span>"
                dcell = join(unique([defcell(sibL[f].info[x].defaults) for (f, x) in owners]), "; ")
                desc = row_desc(a, desc0, true) * "<br><span class=\"small\">In Julia this argument belongs to " * fnlinks(fs) * ", not to " * fnlinks(fns) * ".</span>"
            end
        end
        push!(rows, "<tr><td class=\"argname\">$ncell</td><td class=\"rname\">$rcell</td><td class=\"default\">$dcell</td><td>$desc</td></tr>")
    end
    for n in L.order
        n in covered && continue
        (endswith(n, "_") && n[1:end-1] in covered) && continue
        j = findfirst(a -> n in arg_ids(a["native_name"]), jrows)
        a = j === nothing ? nothing : jrows[j]
        ot = (a === nothing && t !== nothing) ? other_topic_row(n, fns, t) : nothing
        ot === nothing || (a = ot[1])
        d0 = a === nothing ? "" : string(something(a["description"], ""))
        isempty(strip(d0)) && (d0 = jl_only_desc(n, fns, t))
        if isempty(strip(d0))
            t === nothing ? (d0 = get(STUB_ARGS, (join(fns, "/"), n), "Described in the help text below.")) :
                warn!("argument '$n' of $(join(fns, "/")) has no description (add it to the docstring as \"- `$n`: ...\" or to \"julia_only\" in rd/$(t).json)")
        end
        desc = row_desc(a, d0, false)
        ot === nothing || (desc *= " <span class=\"small\">(From R's help topic <a href=\"$(topic_file(ot[2]))\"><code>$(esc(ot[2]))</code></a>.)</span>")
        # an argument that only some of the methods take
        if length(L.defs) > 1 && length(L.info[n].defs) < length(L.defs)
            heads = unique([split(usage_line(f, d), ';')[1] * (occursin(';', usage_line(f, d)) ? "; ...)" : "") for (f, d) in L.defs[L.info[n].defs]])
            desc *= " <span class=\"small\">Only for " * join(["<code>$(esc(h))</code>" for h in heads], ", ") * ".</span>"
        end
        # an argument R documents in its help text (passed through ... in R): its R name, not "Julia only"
        rn = a !== nothing && !occursin(r"^\s*(?:\(none\)|none|None|nothing|)\s*$", string(something(a["r_name"], ""))) ? string(a["r_name"]) :
             replace(n, "_" => ".") in rdcodes ? replace(n, "_" => ".") : n in rdcodes ? n : nothing
        inusage = rn !== nothing && t !== nothing && occursin(Regex("(?<![A-Za-z0-9._])\\Q" * rn * "\\E(?![A-Za-z0-9_])"), rdinfo(t).usage)
        rcell = rn === nothing ? JL_ONLY : "<code>$(esc(rn))</code>" * (inusage ? "" : " <span class=\"small\">(through <code>...</code> in R)</span>")
        push!(rows, "<tr><td class=\"argname\"><code>$(esc(n))</code></td><td class=\"rname\">$rcell</td><td class=\"default\">$(defcell(L.info[n].defaults))</td><td>$desc</td></tr>")
    end
    extra = setdiff(L.kwkeys, shownkeys, L.order)
    vtxt = any(n -> L.info[n].kind === :varargs, L.order) ? "Further positional values are collected by the positional splat. " : ""
    rows = [replace(r, "@@DOTS@@" => (isempty(L.splats) ? vtxt * "The Julia function takes no further keyword arguments." : vtxt * splat_sentence(L, extra, dots_note[], t))) for r in rows]
    if !isempty(L.splats) && !splat_done[]
        push!(rows, "<tr><td class=\"argname\">$(join(["<code>$(esc(x))...</code>" for x in L.splats], ", "))</td><td class=\"rname\">$(JL_ONLY)</td><td class=\"default\">$(NA_CELL)</td><td>$(splat_sentence(L, extra, "", t))</td></tr>")
    end
    isempty(rows) && push!(rows, "<tr><td class=\"argname\">$(NO_JL)</td><td class=\"rname\">$(NA_CELL)</td><td class=\"default\">$(NA_CELL)</td><td>The Julia method takes no arguments.</td></tr>")
    main = "<table class=\"ref args\" id=\"arguments-table\"><thead><tr><th>Julia argument</th><th>R argument</th><th>Default (Julia)</th><th>Description</th></tr></thead><tbody>" * join(rows, "") * "</tbody></table>"
    main * method_tables(fns, main)
end
# One small table per Julia method (the arguments and defaults that method has, read from the source), after the main table,
# when the methods of the function take different arguments. The R name and the description of an argument are in the main table.
function method_tables(fns, main)
    defs = [(f, d) for f in fns for d in get(LIVE, f, Any[])]
    length(defs) > 1 || return ""
    names_ = [Set(a.name for a in d.args if a.kind in (:pos, :kw, :varargs)) for (_, d) in defs]
    all(==(first(names_)), names_) && return ""
    rmap = Dict{String,String}()
    for m in eachmatch(r"<tr[^>]*><td class=\"argname\">(.*?)</td><td class=\"rname\">(.*?)</td>"s, main), c in eachmatch(r"<code>([^<]*)</code>", m.captures[1])
        get!(rmap, c.captures[1], m.captures[2])
    end
    io = IOBuffer()
    println(io, "<h3 id=\"arguments-by-method\">Arguments of each Julia method</h3><p class=\"small\">The arguments and defaults each method has, as written in the source code of the package. What each argument means is in the table above.</p>")
    for (f, d) in defs
        ul = usage_line(f, d)
        head = split(ul, ';')[1] * (occursin(';', ul) ? "; ...)" : "")
        println(io, "<h4>Arguments of <code>", esc(head), "</code></h4>")
        println(io, "<table class=\"ref methods-args\"><thead><tr><th>Julia argument</th><th>R argument</th><th>Default (Julia)</th></tr></thead><tbody>")
        for a in d.args
            a.kind === :kwsplat && (println(io, "<tr><td class=\"argname\"><code>", esc(a.name), "...</code></td><td class=\"rname\">$(JL_ONLY)</td><td class=\"default\">$(NA_CELL)</td></tr>"); continue)
            r = get(rmap, esc(a.name), JL_ONLY)
            dflt = a.default === nothing ? (a.kind === :varargs ? "(any number)" : "(required)") : "<code>" * esc(a.default) * "</code>"
            println(io, "<tr><td class=\"argname\"><code>", esc(a.name), a.kind === :varargs ? "..." : "", "</code></td><td class=\"rname\">", r, "</td><td class=\"default\">", dflt, "</td></tr>")
        end
        println(io, "</tbody></table>")
    end
    String(take!(io))
end
# R's \usage block as R prints it: \method{generic}{class}(...) becomes "# S3 method for class 'class'" and the call
function rd_usage_r(u::AbstractString)
    t = replace(String(u), r"\\(?:S3)?method\{([^{}]*)\}\{([^{}]*)\}\(" => s"# S3 method for class '\2'\n\1(")
    t = replace(t, r"\\dots\b|\\ldots\b" => "...", "\\%" => "%", "\\\\" => "\\", r"\\(?:dontrun|special)\{" => "")
    join(rstrip.(split(strip(t, ['\n', ' ']), '\n')), "\n")
end
# the Usage lines of functions, from their live source definitions
usage_lines(fns) = [usage_line(f, d) for f in fns for d in get(LIVE, f, Any[])]
function paras(x)
    x === nothing && return ""
    x isa AbstractString ? (isempty(strip(x)) ? "" : rdp(x)) : join(rdp.(x), "")
end
# R's \preformatted blocks are taken from the pinned Rd itself, where the translated paragraph has the same words
# (the translation may have lost the line breaks that make the layout)
squash(x) = replace(string(x), r"\s+" => "")
function pre_or_p(x, pre)
    i = findfirst(b -> squash(b) == squash(x) || (length(squash(b)) > 20 && occursin(squash(b), squash(x)) && length(squash(x)) < 1.2 * length(squash(b))), pre)
    i === nothing ? rdp(x) : "<pre class=\"preformatted\">" * esc(rstrip(pre[i])) * "</pre>"
end
function details_html(d, t = nothing)
    ri = (t === nothing) ? nothing : rdinfo(t)
    pre = ri === nothing ? String[] : ri.pre
    # the R \preformatted blocks that no translated paragraph carries: shown after the paragraph that has the words
    # R writes just before the block (or at the end of Details), marked as R's code
    paras_ = String[x isa AbstractString ? x : p for x in d["details"] for p in (x isa AbstractString ? [x] : x["paragraphs"])]
    used = Set(i for i in eachindex(pre) if any(x -> (b = squash(pre[i]); squash(x) == b || (length(b) > 20 && occursin(b, squash(x)) && length(squash(x)) < 1.2 * length(b))), paras_))
    after = Dict{String,Vector{Int}}(); tail = Int[]
    for i in eachindex(pre)
        i in used && continue
        # the place recorded in rd/<topic>.json (paragraph number, 0 for the end): the text is in our own words, so R's
        # words before the block are not in it
        if haskey(d, "r_pre_after") && haskey(d["r_pre_after"], string(i))
            kk = Int(d["r_pre_after"][string(i)])
            (1 <= kk <= length(paras_)) ? push!(get!(after, paras_[kk], Int[]), i) : push!(tail, i)
            continue
        end
        anc = ri.pre_anchor[i]; ws = split(squash_words(anc)); k = nothing
        for n in (6, 4, 3)
            length(ws) >= n || continue
            key = join(ws[end-n+1:end], " ")
            k = findfirst(x -> occursin(key, squash_words(x)), paras_); k === nothing || break
        end
        k === nothing ? push!(tail, i) : push!(get!(after, paras_[k], Int[]), i)
    end
    rpre(i) = "<p class=\"small\">R's code at this point of R's help page:</p><pre class=\"preformatted r-code\">" * esc(rstrip(pre[i])) * "</pre>"
    io = IOBuffer()
    emit(p) = pre_or_p(p, pre) * join([rpre(i) for i in get(after, p, Int[])], "")
    for x in d["details"]
        if x isa AbstractString
            println(io, emit(x))
        else
            tag = get(x, "level", 2) >= 3 ? "h4" : "h3"
            println(io, "<$tag>", codeify(esc(x["heading"])), "</$tag>", join([emit(p) for p in x["paragraphs"]], ""))
        end
    end
    print(io, join([rpre(i) for i in tail], ""))
    String(take!(io))
end
squash_words(x) = lowercase(replace(replace(string(x), r"`|\\[a-z]+\{|[{}]" => ""), r"[^A-Za-z0-9]+" => " "))
# the Julia field cell: "___" or nothing means no named Julia field (R's "some additional elements")
value_name_cell(n) = (n === nothing || strip(string(n)) in ("", "___", "...")) ? "<span class=\"small\">(other fields)</span>" : "<code>$(esc(string(n)))</code>"
value_rname_cell(r) = (r === nothing || isempty(strip(string(r)))) ? "<span class=\"small\">(not in R)</span>" : "<code>$(esc(string(r)))</code>"
function value_html(v)
    s = isempty(string(something(v["summary"], ""))) ? "" : rdp(v["summary"])
    isempty(v["fields"]) ? s : s * "<table class=\"ref\"><thead><tr><th>Julia field</th><th>R name</th><th>Description</th></tr></thead><tbody>" *
        join(["<tr$((f["r_name"] === nothing || isempty(strip(string(f["r_name"])))) ? " class=\"jl-row\"" : "")><td>$(value_name_cell(f["native_name"]))</td><td>$(value_rname_cell(f["r_name"]))</td><td>$(jl_spans(rich(mark_julia(string(something(f["description"], ""))))))</td></tr>" for f in v["fields"]], "") * "</tbody></table>"
end
nonempty(x) = x !== nothing && !(x isa AbstractString ? isempty(strip(x)) : isempty(x))
# The R help sections of one topic, in the order of R's help page for the pinned Rd (R text as translated, not reworded).
# fns: the Julia functions whose Usage and arguments are shown. Returns (R sections, Julia-only material for the notes box).
function rd_sections(t, fns, root; julia_sig_shown = false)
    d = RD[t]; ri = rdinfo(t); io = IOBuffer(); extra = IOBuffer()
    ri === nothing && return ("", "")
    CUR_RTEXT[] = squash(join([rd_text(b) for (_, _, b) in ri.top], " "))
    secs = get(d, "sections", Any[])
    sec(h) = (i = findfirst(x -> x["heading"] == h, secs); i === nothing ? nothing : secs[i])
    for h in ri.expected
        if h == "Description"
            println(io, "<h2>Description</h2>", join(rdp.(String.(split(string(d["description"]), r"\n\s*\n"))), ""))
        elseif h == "Usage"
            ul = usage_lines(fns)
            ru = rd_usage_r(ri.usage)
            if isempty(ul)
                println(io, "<h2>Usage</h2><pre class=\"code\">", esc(join(d["usage"], "\n")), "</pre>")
            elseif julia_sig_shown
                # the Julia signature heads the page; Usage keeps R's own usage for comparison
                println(io, "<h2>Usage</h2><p class=\"small\">The Julia signature is at the top of this page.", isempty(ru) ? "" : " R's own usage is on <a id=\"r-usage\" href=\"https://wviechtb.github.io/metafor/reference/$(esc(t)).html#ref-usage\">R's reference page</a>.", "</p>")
            else
                println(io, "<h2>Usage</h2><p class=\"small\">In Julia (read from the source code of the package when this page was built):</p><pre class=\"sig\" id=\"julia-methods\">", esc(join(ul, "\n")), "</pre>")
                isempty(ru) || println(io, "<p class=\"small\">R's own usage is on <a id=\"r-usage\" href=\"https://wviechtb.github.io/metafor/reference/$(esc(t)).html#ref-usage\">R's reference page</a>.</p>")
            end
        elseif h == "Arguments"
            println(io, "<h2>Arguments</h2>", args_table(t, fns; siblings = topic_natives(t)))
        elseif h == "Details"
            isempty(d["details"]) && warn!("topic $t: R's help page has Details, but rd/$t.json has none")
            println(io, "<h2>Details</h2>", details_html(d, t))
        elseif h == "Value" && sec(h) === nothing
            v = d["value"]; (nonempty(v["summary"]) || !isempty(v["fields"])) || warn!("topic $t: R's help page has Value, but rd/$t.json has none")
            println(io, "<h2>Value</h2>", value_html(v))
        elseif h == "Note" && sec(h) === nothing
            nonempty(d["note"]) || warn!("topic $t: R's help page has a Note, but rd/$t.json has none")
            println(io, "<h2>Note</h2>", prose_or_rd(t, "note", nothing, paras(d["note"]), root))
        elseif h == "Author"
            ai = findfirst(x -> x[1] == "author", ri.top)
            rauthor = ai === nothing ? "<p>" * esc(R_AUTHOR_FALLBACK) * "</p>" : rd_prose_html(ri.top[ai][3], root)
            println(io, "<h2>Author</h2>", rauthor, "<p><span class=\"jl-note\">", esc(JULIA_AUTHOR_LINE), "</span></p>", isempty(string(get(d, "credit", ""))) ? "" : "<p class=\"small\">" * esc(d["credit"]) * "</p>")
        elseif h == "References"
            isempty(d["references"]) && warn!("topic $t: R's help page has References, but rd/$t.json has none")
            println(io, "<h2>References</h2><ul class=\"refs\">", join(["<li>" * linkify(esc(r)) * "</li>" for r in d["references"]], ""), "</ul>")
        elseif h == "See also"
            println(io, "<h2>See also</h2>", seealso_html(t, root))
        elseif h == "Examples"
            println(io, "<h2>Examples</h2>", examples_html(t))
        else
            s = sec(h)
            s === nothing ? warn!("topic $t: R's help page has the section '$h', but rd/$t.json has no such section") :
                println(io, "<h2>", esc(h), "</h2>", prose_or_rd(t, "section", h, join(rdp.(s["paragraphs"]), ""), root))
        end
    end
    # translated content for which R's page has no section goes to the notes box, labelled
    v = d["value"]
    ("Value" in ri.expected || !(nonempty(v["summary"]) || !isempty(v["fields"]))) || println(extra, "<h3>What the Julia function returns</h3>", value_html(v))
    ("Note" in ri.expected || !nonempty(d["note"])) || println(extra, "<h3>Further note</h3>", paras(d["note"]))
    ("Details" in ri.expected || isempty(d["details"])) || println(extra, "<h3>Further details</h3>", details_html(d))
    ("References" in ri.expected || isempty(d["references"])) || println(extra, "<h3>References</h3><ul class=\"refs\">", join(["<li>" * linkify(esc(r)) * "</li>" for r in d["references"]], ""), "</ul>")
    ("See also" in ri.expected || isempty(d["see_also"])) || println(extra, "<h3>See also</h3><p>", join([see_link(x, root) for x in d["see_also"]], ", "), "</p>")
    ("Examples" in ri.expected) || (x = examples_html(t); occursin("<pre", x) && println(extra, "<h3>Julia example</h3>", x))
    CUR_RTEXT[] = nothing
    (String(take!(io)), String(take!(extra)))
end
# ---- the shown Julia example is run at build time, statement by statement, exactly as printed. A statement that
# raises an error is not left in as if it worked: it is commented out, with the error it raises in Julia, so the
# printed script runs from top to bottom. (The call counts below then show which of R's calls are missing.)
const EXEC_DATA = joinpath(BUILDDIR, "exec-data")   # R 'datasets' tables written by Rscript for this run only (not published)
const EXEC_LOG = String[]
function exec_data!()
    isdir(EXEC_DATA) && isfile(joinpath(EXEC_DATA, "mtcars.csv")) && return
    mkpath(EXEC_DATA)
    try
        run(pipeline(`Rscript --vanilla -e "for (n in c('mtcars')) write.csv(get(n), file.path('$(EXEC_DATA)', paste0(n, '.csv')), row.names = FALSE)"`; stdout = devnull, stderr = devnull))
    catch
        push!(BUILD_NOTES, "Rscript was not available, so examples that read R's mtcars table were run without it")
    end
end
function stmt_spans(code)
    out = Tuple{Int,Int,Any}[]; pos = 1; n = ncodeunits(code)
    while pos <= n
        ex, npos = Meta.parse(code, pos; greedy = true, raise = false)
        ex === nothing && break
        # the first line of the statement: skip blank lines and comment lines after pos
        st = pos
        while st <= n
            c = code[st]
            if c in (' ', '\t', '\n', '\r'); st = nextind(code, st)
            elseif c == '#'; e = findnext('\n', code, st); st = e === nothing ? n + 1 : e + 1
            else break end
        end
        st > n && break
        en = prevind(code, npos); while en > st && code[en] in (' ', '\n', '\t', '\r'); en = prevind(code, en); end
        push!(out, (count(==('\n'), SubString(code, 1, st)) + (code[st] == '\n' ? 0 : 1), count(==('\n'), SubString(code, 1, en)) + 1, ex))
        pos = npos
    end
    out
end
const EXEC_CACHE = Dict{String,String}()
# `using Metafor` / `import Metafor: x` in the shown code refers to the package; here it is the module loaded by this build
main_using(ex) = ex isa Expr && ex.head in (:using, :import) ? Expr(ex.head, [main_path(a) for a in ex.args]...) :
    ex isa Expr && ex.head in (:toplevel, :block) ? Expr(ex.head, main_using.(ex.args)...) : ex
main_path(a) = a isa Expr && a.head === :(:) ? Expr(:(:), main_path(a.args[1]), a.args[2:end]...) :
    (a isa Expr && a.head === :. && !isempty(a.args) && a.args[1] === :Metafor) ? Expr(:., :Main, a.args...) : a
# results are kept in _build/exec-cache, keyed by the shown code and the state of the package source (any change to a
# file under src/ runs every example again)
const SRC_STAMP = let fs = [joinpath(d, f) for (d, _, ff) in walkdir(joinpath(REPO, "src")) for f in ff if endswith(f, ".jl")]
    string(hash(sort([(f, mtime(f), filesize(f)) for f in fs])))
end
const EXEC_PRINTED = Dict{String,String}()   # topic => what the shown example prints when it is run (statement by statement)
function exec_shown(t, code)
    get!(EXEC_CACHE, t) do
        cdir = joinpath(BUILDDIR, "exec-cache"); mkpath(cdir)
        cf = joinpath(cdir, replace(t, r"[^A-Za-z0-9._-]" => "_") * ".json")
        key = string(hash((code, SRC_STAMP, "printed-v2")))
        if isfile(cf)
            c = JSON.parsefile(cf)
            c["key"] == key && haskey(c, "printed") && (EXEC_PRINTED[t] = String(c["printed"]); return String(c["shown"]))
        end
        shown, printed = exec_shown_run(t, code)
        EXEC_PRINTED[t] = printed
        open(io -> JSON.print(io, Dict("key" => key, "shown" => shown, "printed" => printed)), cf, "w")
        shown
    end
end
# What a statement of a shown example prints, as in the REPL: its own output, or else the display of its value (a bare call,
# or an assignment that creates a fitted model or result object). Nothing is typed: the text is what Julia printed.
const EX_SKIP = Set(["Escalc", "EscalcFrame", "EsFrame", "EsCol", "EsFactor", "ECol", "EFactor", "HelperFrame", "HFactor", "HMatrix", "MatrixColumn", "NamedVec", "RArray", "RFactor", "RFrame", "RList", "FmtChar"])
function ex_resultlike(v)
    v === nothing && return false
    T = typeof(v); pm = string(parentmodule(T))
    startswith(pm, "Metafor") && !(string(nameof(T)) in EX_SKIP)
end
function ex_display(ex, val)
    val === nothing && return ""
    (ex isa Expr && ex.head in (:using, :import, :function, :const, :macrocall)) && return ""
    isassign = ex isa Expr && ex.head === :(=)
    (isassign && !(ex_resultlike(val))) && return ""
    (!isassign && ex isa Expr && ex.head !== :call) && return ""
    try
        sprint(show, MIME("text/plain"), val; context = (:limit => true, :displaysize => (40, 100), :compact => false))
    catch
        ""
    end
end
function exec_shown_run(t, code)
    let
        exec_data!()
        mod = Module(Symbol("example_", replace(t, r"\W" => "_")))
        Core.eval(mod, :(const Metafor = Main.Metafor)); Core.eval(mod, :(using Main.Metafor))
        Core.eval(mod, :(include(p) = Base.include($mod, p)))
        lines = split(code, '\n'); bad = Dict{Int,Tuple{Int,String}}()
        outs = Dict{Int,String}()
        t0 = time(); tmp = tempname()
        for (l1, l2, ex) in stmt_spans(code)
            ts = time(); val = nothing
            get(ENV, "EXEC_TRACE", "") == "1" && (println(stderr, "EXEC $t line $l1"); flush(stderr))
            try
                cd(EXEC_DATA) do
                    open(tmp, "w") do tio
                        redirect_stdout(tio) do
                            with_logger(NullLogger()) do
                                val = Core.eval(mod, main_using(ex))
                            end
                        end
                    end
                end
                nat = read(tmp, String)
                txt = isempty(strip(nat)) ? ex_display(ex, val) : nat
                # a very long or machine-like result is left out (it is not worth reading)
                (length(txt) > 2500 || occursin("Main.Metafor.", txt) || maximum(length, split(txt, '\n')) > 300) && (txt = "")
                isempty(strip(txt)) || (outs[l1] = rstrip(replace(txt, r"\e\[[0-9;]*m" => "")))
            catch e
                e isa LoadError && (e = e.error)
                msg = e isa UndefVarError ? "it uses a name from a line above that is not run" :
                    (em = replace(sprint(showerror, e), r"\s+" => " "); tn = string(nameof(typeof(e)));
                     "in Julia it raises " * first(startswith(em, tn) ? em : tn * ": " * em, 160))
                bad[l1] = (l2, script_words(msg))
            end
            time() - ts > 20 && println(stderr, "NOTE: example $t line $l1 took $(round(time() - ts; digits = 1)) s")
        end
        push!(EXEC_LOG, "$t: $(length(bad)) statement(s) commented out, $(round(time() - t0; digits = 1)) s")
        printed = join(["# " * first(strip(lines[l1]), 110) * "\n" * outs[l1] for l1 in sort(collect(keys(outs))) if !haskey(bad, l1)], "\n\n")
        isempty(bad) && return (code, printed)
        out = String[]; i = 1
        while i <= length(lines)
            if haskey(bad, i)
                l2, msg = bad[i]
                push!(out, "# Not run (" * msg * "):")
                for k in i:l2; push!(out, "# " * lines[k]); end
                i = l2 + 1
            else
                push!(out, lines[i]); i += 1
            end
        end
        (join(out, "\n"), printed)
    end
end
# R's own text of an Rd block (See also, or a section whose translation lost text), with its links pointing to the
# pages of this site, code in <code>, \preformatted blocks in <pre> and \itemize items as a list
function rd_prose_html(b, root)
    links = Tuple{String,String}[]; pres = String[]
    b = replace(b, r"\\preformatted\s*\{" => "\\preformatted{")
    while (m = findfirst(r"\\preformatted\{", b)) !== nothing
        g = RdParse.group(b, last(m)); push!(pres, strip(RdParse.unesc(RdParse.inner(b, g)), '\n'))
        b = b[1:prevind(b, first(m))] * "\n\nQQPRE$(length(pres))QQ\n\n" * b[nextind(b, g[2]):end]
    end
    rx = r"\\code\{\\link(?:\[([^\]]*)\])?\{([^{}]*)\}\}|\\link(?:\[([^\]]*)\])?\{([^{}]*)\}"
    b2 = replace(b, rx => function (x)
        m = match(rx, x); opt = something(m.captures[1], m.captures[3], ""); nm = something(m.captures[2], m.captures[4])
        tgt = startswith(opt, "=") ? opt[2:end] : nm
        push!(links, (nm, tgt)); "QQLINK$(length(links))QQ"
    end)
    b2 = replace(b2, r"\\item\b" => "\n\nQQITEM ")
    txt = rd_text(b2)
    function lk(nm, tgt)
        for c in (tgt, replace(tgt, "." => "_"), nm)
            (any(==(c), EXPORT_NAMES) || haskey(RD, c)) && return replace(see_link(c, root), r"<code>[^<]*</code>" => "<code>$(esc(nm))</code>")
        end
        "<code>$(esc(nm))</code>"
    end
    out = String[]; items = String[]
    flush_items() = (isempty(items) || (push!(out, "<ul>" * join(["<li>$i</li>" for i in items], "") * "</ul>"); empty!(items)))
    for p in split(txt, r"\n\s*\n")
        p = strip(p); isempty(p) && continue
        p = replace(p, r"^-\s+" => "")
        if (m = match(r"^QQPRE(\d+)QQ$", p)) !== nothing
            flush_items(); push!(out, "<pre class=\"preformatted\">" * esc(rstrip(pres[parse(Int, m[1])])) * "</pre>")
        elseif startswith(p, "QQITEM")
            push!(items, codeify(esc(strip(p[7:end]))))
        else
            flush_items(); push!(out, "<p>" * codeify(esc(p)) * "</p>")
        end
    end
    flush_items()
    h = join(out, "")
    h = replace(h, r"`?QQLINK(\d+)QQ`?" => (x -> (i = parse(Int, match(r"\d+", x).match); lk(links[i]...))))
    replace(h, r"<code><a ([^>]*)><code>([^<]*)</code></a></code>" => s"<a \1><code>\2</code></a>")
end
function seealso_html(t, root)
    b = rdinfo(t).seealso
    b === nothing && return "<p>" * join([see_link(x, root) for x in RD[t]["see_also"]], ", ") * "</p>"
    rd_prose_html(b, root)
end
nwords_(x) = length(collect(eachmatch(r"[A-Za-z0-9]+", replace(string(x), r"<[^>]+>" => " "))))
# the translated text of a section, or R's own text when the translation lost much of it (re-extracted from the Rd)
function prose_or_rd(t, tag, title, html, root)
    ri = rdinfo(t)
    i = findfirst(x -> x[1] == tag && (title === nothing || rd_text(something(x[2], "")) == title), ri.top)
    i === nothing && return html
    b = ri.top[i][3]
    nwords_(html) >= 0.6 * nwords_(rd_text(b)) && return html
    note!("topic $t: the translated '$(something(title, tag))' has $(nwords_(html)) words, R's $(nwords_(rd_text(b))); R's own text is shown")
    "<p class=\"small\">R's own text (the translation of this section is not complete yet):</p>" * rd_prose_html(b, root)
end
const REF_EVIDENCE = Dict{String,NamedTuple{(:t, :body),Tuple{String,String}}}()   # reference page path => R's example, call counts (shown on r-check/<path>)
const CUR_REF_PAGE = Ref("")   # the page that is being written (set by function_page! and topic_page!)
function examples_html(t)
    ex = RD[t]["examples"]
    f = ex isa AbstractDict ? ex["file"] : nothing
    note = ex isa AbstractDict ? string(something(get(ex, "note", nothing), "")) : ""
    notrun = ex isa AbstractDict ? get(ex, "not_run", Any[]) : Any[]
    note = script_words(note)
    # a sentence saying the not-run code is not translated is wrong when the translation of it is shown below
    isempty(notrun) || (note = join(filter(x -> !(occursin("not-run", x) && occursin("not translated", x)), split(note, r"(?<=\.)\s+")), " "))
    rfull, rblocks = rdinfo(t).examples
    length(notrun) == length(rblocks) || warn!("topic $t: R's examples have $(length(rblocks)) \\dontrun block(s), rd/$t.json examples.not_run has $(length(notrun))")
    jl = f === nothing ? nothing : joinpath(REPO, string(f))
    pgpath = CUR_REF_PAGE[]
    io = IOBuffer(); ev = IOBuffer(); shown = ""
    rlink = "<a href=\"https://wviechtb.github.io/metafor/reference/$(esc(t)).html#ref-examples\">$(esc(t)) in the metafor reference</a>"
    if jl !== nothing && isfile(jl)
        shown = exec_shown(t, reader_script(read(jl, String)))
        printed = get(EXEC_PRINTED, t, "")
        println(io, "<p class=\"small\">A worked example in Julia (the file <code>$(esc(f))</code> in the repository, without the lines that record its output), with all of its comments. The script below was run when this page was built: a statement that raised an error in Julia is commented out, with that error, so the script runs as printed.</p>")
        println(io, "<pre class=\"code\" id=\"julia-example\">", esc(shown), "</pre>")
        if !isempty(strip(printed))
            nl = count(==('\n'), printed) + 1
            blk = "<pre class=\"code output\" id=\"julia-example-output\">" * esc(printed) * "</pre>"
            println(io, ("<h3 id=\"example-output\">Output</h3><p class=\"small\">What Julia prints when the script above is run: the first line of each statement, then what it prints. Nothing is edited.</p>" *
                (nl > 60 ? "<details><summary>Show the output ($(nl) lines)</summary>" * blk * "</details>" : blk)))
        end
        isempty(strip(note)) || println(io, "<p class=\"small\">", rich(note), "</p>")
    elseif !isempty(rfull)
        println(io, "<p class=\"note\">The Julia version of this example is coming. Wolfgang Viechtbauer's example for this topic is on his page: $(rlink).</p>")
    end
    if !isempty(notrun)
        nrcode = join(["## Not run:\n" * strip(string(b)) * "\n## End(Not run)" for b in notrun], "\n\n")
        shown *= "\n" * nrcode
        println(io, "<p class=\"small\"><strong>Not run by default (as in R).</strong> R's example marks this code so that R does not run it when the examples are run. Julia translation of that code, not run when this page is built:</p><pre class=\"code not-run\" id=\"julia-example-not-run\">", esc(nrcode), "</pre>")
    end
    # R's example and the calls it makes are on the R check page of this reference page
    if !isempty(rfull)
        if jl !== nothing && isfile(jl)
            println(ev, "<h2 id=\"r-example\">R's example</h2><p class=\"small\">The example code of R's help page, as R runs it (R metafor 5.3-4).</p><pre class=\"code\"><code class=\"language-r\">", esc(rfull), "</code></pre>")
        else
            println(ev, "<h2 id=\"r-example\">R's example</h2><p class=\"small\">R's help page has this example code; the Julia version is not written yet.</p><pre class=\"code\"><code class=\"language-r\">", esc(rfull), "</code></pre>")
        end
    end
    if !isempty(rfull) && !isempty(strip(shown))
        cs = String[]; gaps = String[]
        for g in r_callables(t)
            nr = count_r_calls(rfull, g); nr == 0 && continue
            names = julia_names_for(t, g); nj = count_jl_calls(shown, names)
            push!(cs, "<span class=\"call-count\" data-fn=\"$(esc(g))\" data-r=\"$nr\" data-jl=\"$nj\" data-names=\"$(esc(join(names, "|")))\"><code>$(esc(g))()</code>: R $nr, Julia $nj</span>")
            nj < nr && push!(gaps, "<code>$(esc(g))()</code> ($nj of R's $nr)")
        end
        isempty(cs) || println(ev, "<h2 id=\"call-counts\">Calls in R's example and in the Julia version</h2><p class=\"small call-counts\">Calls in R's example and in the Julia translation (the not-run block included): ", join(cs, "; "), ".</p>")
        isempty(gaps) || println(ev, "<p class=\"notice example-gap\"><strong>This translation leaves out some of R's calls:</strong> ", join(gaps, ", "), ". The comments in the script say why, where they do.</p>")
    end
    if isempty(rfull)
        println(io, "<p class=\"note\">R's help page for this topic has no example code.</p>")
    else
        println(io, "<p class=\"small r-example-link\">Wolfgang Viechtbauer's version of this example, in R: <a href=\"https://wviechtb.github.io/metafor/reference/$(esc(t)).html#ref-examples\">$(esc(t)) in the metafor reference</a>.", isempty(pgpath) ? "" : " <a href=\"../r-check/$(esc(pgpath))\">R code of the example and the calls it makes</a>.", "</p>")
        isempty(pgpath) || (REF_EVIDENCE[pgpath] = (t = String(t), body = String(take!(ev))))
    end
    String(take!(io))
end
# raw HTML kept out of the wording filter (R help text and example scripts are shown as they are)
const RAWS = String[]
raw!(h) = (push!(RAWS, h); "@@RAW$(length(RAWS))@@")
# inline code written with backticks in recorded text (test notes, docstring-free notes) is shown as code, outside <pre>
function backticks_to_code(h)
    parts = split(h, r"(?=<pre\b)|(?<=</pre>)")
    join([startswith(p, "<pre") ? p : replace(p, r"`([^`<>\n]+)`" => s"<code>\1</code>") for p in parts], "")
end
function write_mixed!(path, title, body; root = "")
    b = plain(body)
    b = replace(b, r"@@RAW(\d+)@@" => (m -> RAWS[parse(Int, m[6:end-2])]))
    b = backticks_to_code(b)
    empty!(RAWS)
    write_page!(path, title, b; root = root, verbatim = true)
end
# the one box for everything this site adds to R's help page
julia_notes(inner) = "<section class=\"julia-notes\"><h2 id=\"notes-for-julia-users\">Notes for Julia users</h2>" * replace(inner, r"<h2(\s[^>]*)?>" => "<h3>", "</h2>" => "</h3>") * "</section>"
topic_natives(t) = unique([n for fn in RD[t]["native"]["functions"] for n in split_natives(fn["native_name"]) if n in EXPORT_NAMES && haskey(LIVE, n)])
function topic_page!(t)
    CUR_REF_PAGE[] = "reference/" * topic_file(t)
    d = RD[t]; io = IOBuffer()
    println(io, "<p class=\"crumb\"><a href=\"index.html\">Reference</a> / R help topic</p>")
    println(io, "<h1><code>", esc(t), "</code></h1>")
    println(io, raw!("<p class=\"lead\">" * esc(d["title"]) * "</p>"))
    println(io, "<p class=\"small r-link-line\">R's own page for this topic: <a href=\"https://wviechtb.github.io/metafor/reference/$(esc(t)).html\">$(esc(t)) on the metafor reference site</a>.</p>")
    nats = topic_natives(t)
    rs, extra = rd_sections(t, nats, "")
    println(io, raw!(rs))
    if t in SHARED_TOPICS
        fnames = get(TOPIC_OWNERS, t, String[])
        println(io, "<h2 id=\"functions\">The functions of this help page</h2><p>One help page in R describes all $(length(fnames)) functions below. The page of each function in Julia is short: its signature, status and a link back to the matching row here.</p><table class=\"ref transf-stubs\"><thead><tr><th>Julia function</th><th>R function</th><th>Status</th></tr></thead><tbody>")
        for n in fnames
            println(io, "<tr id=\"$(esc(n))\"><td><a href=\"$(fname(n, false))\"><code>$(esc(n))</code></a></td><td><code>$(esc(replace(n, "transf_" => "transf.")))</code></td><td>$(nbadge(n))</td></tr>")
        end
        println(io, "</tbody></table>")
    end
    about = "<p>This is the R help topic <code>$(esc(t))</code> of R metafor 5.3-4, translated for Julia. $(t in SHARED_TOPICS ? "It describes many functions, so the page of each function is short and points here." : "No Julia function has it as its main help page, so it has a page of its own.")" *
        (isempty(nats) ? " It names no exported Julia function." : " Julia functions it describes: " * join(["<a href=\"$(fname(n, false))\"><code>$(esc(n))</code></a>" for n in nats], ", ") * ".") * "</p>"
    println(io, raw!(julia_notes(about * extra * same_elsewhere_html("reference/" * topic_file(t), "", false; topic = t))))
    write_mixed!("reference/" * topic_file(t), t, String(take!(io)); root = "../")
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
    # ---- result types and helpers that are new in this version of the package
    "RResult" => "The general container behind the result types listed below (<code>TrimfillRma</code>, <code>RobustRma</code>, <code>RegtestResult</code> and so on). It is a lookup table (a Julia <code>AbstractDict</code>) whose keys are R's element names: <code>r[\"se.k0\"]</code>, or as a property with the dot written as an underscore, <code>r.se_k0</code>. When R's object extends a fitted model (trimfill, robust), the fields of that model can be read the same way, for example <code>r.beta</code>. Typing the name of the object in the REPL shows the text R's <code>print()</code> would write. You do not create these objects yourself.",
    "TrimfillRma" => "What <a href=\"trimfill.html\"><code>trimfill</code></a> returns (R class <code>rma.uni.trimfill</code>): the fitted model after the missing studies were filled in, with the extra elements R keeps (<code>k0</code>, <code>side</code>, <code>fill</code> and so on). It is an <a href=\"RResult-class.html\"><code>RResult</code></a>, so elements are read by R's name or as properties, and it prints as R does.",
    "RobustRma" => "What <a href=\"robust.html\"><code>robust</code></a> returns for an <code>rma_uni</code> fit (R class <code>robust.rma</code>): the same model with cluster-robust standard errors and tests. Fields of the original model, such as <code>beta</code> and <code>se</code>, are read from it directly. It is an <a href=\"RResult-class.html\"><code>RResult</code></a> and prints as R does.",
    "RegtestResult" => "What <a href=\"regtest.html\"><code>regtest</code></a> returns (R class <code>regtest</code>): the regression test for funnel plot asymmetry. Read the test statistic and p-value by R's names, for example <code>rt[\"zval\"]</code> and <code>rt[\"pval\"]</code>. It prints as R does; <code>rtext_regtest(rt)</code> gives the same text as a string.",
    "RanktestResult" => "What <a href=\"ranktest.html\"><code>ranktest</code></a> returns (R class <code>ranktest</code>): the rank correlation test for funnel plot asymmetry, with Kendall's tau and its p-value under R's names. It prints as R does; <code>rtext_ranktest</code> gives the text as a string.",
    "FsnResult" => "What <a href=\"fsn.html\"><code>fsn</code></a> returns (R class <code>fsn</code>): the fail-safe N, the number of studies with a null result that would be needed to overturn the observed result. It prints as R does; <code>rtext_fsn</code> gives the text as a string.",
    "TesResult" => "What <a href=\"tes.html\"><code>tes</code></a> returns (R class <code>tes</code>): the test of excess significance, comparing the observed number of significant studies with the number expected from their power. It prints as R does; <code>rtext_tes</code> gives the text as a string.",
    "HcResult" => "What <a href=\"hc.html\"><code>hc</code></a> returns (R class <code>hc.rma.uni</code>): the results of the method of Henmi and Copas for a random-effects model. It prints as R does; <code>rtext_hc</code> gives the text as a string.",
    "HettestResult" => "What <a href=\"hettest.html\"><code>hettest</code></a> returns (R class <code>hettest</code>): a test of whether the heterogeneity in the true effects is heteroscedastic, that is, whether it differs across the values of a variable. It prints as R does; <code>rtext_hettest</code> gives the text as a string.",
    "CumulRma" => "What <a href=\"cumul.html\"><code>cumul</code></a> returns (R class <code>cumul.rma</code>): one row for each step of a cumulative meta-analysis, in which studies are added one at a time. Columns such as <code>estimate</code>, <code>se</code>, <code>ci_lb</code>, <code>ci_ub</code>, <code>tau2</code> and <code>I2</code> are read by R's name. It prints as R does.",
    "InflRma" => "What <a href=\"influence.html\"><code>influence</code></a> returns for an <code>rma_uni</code> fit (R class <code>infl.rma.uni</code>): the outlier and influence diagnostics. <code>inf</code> holds the diagnostics for each study, <code>dfbs</code> the DFBETAS values; other elements (<code>ids</code>, <code>not_na</code>, <code>is_infl</code>, <code>tau2</code>, <code>QE</code>, <code>k</code>, <code>p</code>, <code>m</code>, <code>digits</code>) are read as properties. It prints as R does; <code>rtext_infl</code> gives the text as a string.",
    "ProfileRma" => "What <a href=\"profile.html\"><code>profile</code></a> returns (R class <code>profile.rma</code>): the profile likelihood of a variance component. The profiled values and the log-likelihood <code>ll</code> are read by name (<code>p[\"ll\"]</code>); other elements include <code>maxll</code>, <code>xlim</code>, <code>ylim</code> and <code>comps</code>. It prints as R does; <code>plot_profile</code> draws it.",
    "SummaryRmaMv" => "What <code>summary</code> returns for a fit made with <a href=\"rma_mv.html\"><code>rma_mv</code></a> (R: <code>summary.rma</code>). It shows the model together with its fit statistics, and every field of the fit is read as <code>s.name</code>, for example <code>s.beta</code> or <code>s.tau2</code>.",
    "SummarySelmodel" => "What <code>summary</code> returns for a fit made with <a href=\"selmodel.html\"><code>selmodel</code></a> (R: <code>summary.rma</code>). It shows the selection model together with its fit statistics.",
    "ICTable" => "What <code>AIC</code> and <code>BIC</code> return when you give them several fitted models (R returns a data frame with the columns <code>df</code> and <code>AIC</code>, <code>AICc</code> or <code>BIC</code>, one row per model). <code>t.df</code> and <code>t.AIC</code> (or <code>t.AICc</code>, <code>t.BIC</code>) are the columns, and the REPL shows R's table. R takes the row names from the argument names, which a Julia function cannot see, so the rows are called \"1\", \"2\", ... unless you pass <code>names</code>.",
    "load_dataset" => "Loads one of the bundled metadat datasets, for example <code>load_dataset(\"dat.bcg\")</code>. A dataset that is a data frame in R comes back as a <code>DataFrame</code>: numbers as <code>Union{Missing,Float64}</code>, text and factor labels as <code>Union{Missing,String}</code>, logical columns as <code>Union{Missing,Bool}</code>, and R's <code>NA</code> as <code>missing</code>. For a factor, R's level order is stored as column metadata (<code>colmetadata(df, :col, \"levels\")</code>), and each column carries its codebook description. A dataset that is a list in R (for example <code>dat.metap</code>) comes back as a <code>NamedTuple</code> of its elements. <a href=\"dataset_info.html\"><code>dataset_info</code></a> gives the codebook and <a href=\"list_datasets.html\"><code>list_datasets</code></a> lists the names.",
    "dataset_info" => "Returns the codebook of a bundled dataset as a dictionary: title, description, details, columns (name, R class, description, number missing, factor levels), source citation and licence. Use it to look up what a column means before you use <a href=\"load_dataset.html\"><code>load_dataset</code></a>.",
    "list_datasets" => "Returns the names of the bundled metadat datasets, sorted. Pass one of them to <a href=\"load_dataset.html\"><code>load_dataset</code></a> or <a href=\"dataset_info.html\"><code>dataset_info</code></a>.",
    "vcv_phylo" => "Builds the variance-covariance matrix of the tips of a phylogenetic tree under Brownian motion (the same matrix as <code>ape::vcv</code> in R), from a tree written in Newick format. The tree needs branch lengths. With <code>corr=true</code> you get a correlation matrix. A tree for it comes from <code>load_dataset(\"dat.moura2021\"; element=\"tree\")</code>.",
    "sigma" => "The generic function for the residual standard deviation of a fit, as in R. At present it has a method for the result of <code>matreg</code>.",
    "simulate" => "Simulates estimates from a fitted model, as R's <code>simulate()</code> does for <code>rma</code> objects. The help text of R's page is on <a href=\"simulate_rma.html\"><code>simulate_rma</code></a>.",
    "update" => "Updates a fitted model, changing some of its arguments, and refits it, as R's <code>update()</code> does for <code>rma</code> objects. The help text of R's page is on <a href=\"update_rma.html\"><code>update_rma</code></a>.",
)

# The arguments most people use, shown in the plain-words box at the top of the function's page (the full table is under Arguments).
# Every name must be an argument of the live Julia methods; common_args_html() warns (and so fails the build) if one is not.
const COMMON_ARGS = Dict(
    "rma_uni" => [("yi", "the effect size of each study"),
                  ("vi", "the sampling variance of each effect size (or give <code>sei</code>, the standard errors)"),
                  ("method", "how the between-study variance tau^2 is estimated (default <code>\"REML\"</code>)"),
                  ("mods", "moderators, for a meta-regression: a matrix, or a formula such as <code>\"~ ablat\"</code> together with <code>data</code>"),
                  ("data", "a table that holds the columns, when you pass column names"),
                  ("test", "<code>\"z\"</code> (default) or <code>\"t\"</code> for the tests and intervals of the coefficients; <code>\"knha\"</code> for the Knapp and Hartung method"),
                  ("slab", "study labels"),
                  ("level", "confidence level in percent (default 95)")],
    "escalc" => [("measure", "which effect size to compute, for example <code>\"RR\"</code> (log risk ratio), <code>\"OR\"</code> (log odds ratio), <code>\"SMD\"</code> (standardized mean difference) or <code>\"ZCOR\"</code> (Fisher's z of a correlation)"),
                 ("ai, bi, ci, di", "the four counts of a 2x2 table: group 1 with and without the event, then group 2"),
                 ("m1i, sd1i, n1i, m2i, sd2i, n2i", "means, standard deviations and group sizes of two groups, for measures such as <code>\"SMD\"</code>"),
                 ("ri, ni", "correlations and sample sizes, for measures such as <code>\"ZCOR\"</code>"),
                 ("data", "a table that holds the columns, when you pass column names"),
                 ("var_names", "the names of the two new columns (default <code>[\"yi\", \"vi\"]</code>)")],
    "forest" => [("x", "the fitted model"),
                 ("slab", "study labels"),
                 ("transf", "a function applied to the estimates and interval bounds, for example <code>exp</code> to show ratios"),
                 ("xlim", "the horizontal limits of the whole plot"),
                 ("refline", "where the vertical reference line is drawn (default 0)"),
                 ("header", "column headings above the plot (default <code>true</code>)")],
    "predict" => [("x", "the fitted model"),
                  ("newmods", "moderator values to predict at, for a meta-regression"),
                  ("transf", "a function applied to the predictions and bounds, for example <code>exp</code>"),
                  ("level", "confidence level in percent (default: the level of the fit)"),
                  ("digits", "number of decimals printed")],
    "confint" => [("x", "the fitted model"),
                  ("fixed", "<code>true</code> gives intervals for the model coefficients (default <code>false</code>)"),
                  ("random", "intervals for the variance components such as tau^2 (default <code>true</code>)"),
                  ("level", "confidence level in percent (default: the level of the fit)"),
                  ("digits", "number of decimals printed")],
)
function common_args_html(name)
    haskey(COMMON_ARGS, name) || return ""
    L = live_args([name]); known = Set(vcat(L.order, L.kwkeys))
    for (a, _) in COMMON_ARGS[name], x in split(a, ", ")
        x in known || warn!("COMMON_ARGS: $(name) has no argument '$(x)' in its live Julia methods")
    end
    "<p>The arguments most people use:</p><table class=\"ref common-args\"><thead><tr><th>Argument</th><th>What it is</th></tr></thead><tbody>" *
    join(["<tr><td>" * join(["<code>$(esc(x))</code>" for x in split(a, ", ")], ", ") * "</td><td>$(d)</td></tr>" for (a, d) in COMMON_ARGS[name]]) *
    "</tbody></table><p class=\"small\">Every argument, with its R name and default, is in the Arguments table further down.</p>"
end

# ---------------------------------------------------------------- ONE status policy
# Every status label on this site (Reference index and pages, Compared with R, Verification, Plots, Python-and-Julia block)
# is computed here from the same record, so one function never gets two labels.
#   Measured                          tolerance recorded, R case count recorded, matched <= cases, every case matched, no gaps
#   Matches R, tolerance not recorded every recorded case matched and no gaps are listed, but the group has no tolerance
#   Partly matches R                  any recorded failure, gap or unmatched case (the page states "N of M matched")
#   Counts not reconciled             matched > cases, or unmatched cases are not explained, or other counts conflict
#   Group result only                 the group was compared, but not shown to be this function's own code, or its own record says not verified
#   Group member, not itemised        listed in a tested group without figures of its own
#   Not verified                      no R comparison on record (a one-example check or the R 5.3-4 cross-check is reported in text only)
#   No R counterpart                  no R function or R behaviour of this name to compare (types, constants, loaders, Julia-only helpers) and no record compares it
#   Measured, K cases set aside       step 4 where every unmatched case is classified in the record as R numerical noise (see noise_set_aside); K = their number
#   Measured; N failing cases set aside (reasons)   a name whose failing cases include cases set aside under the owner's four rules of 12 Dec 2026
#                                     (setaside_wire.json, see SETASIDE_WIRE); reasons = R noise / R unstable / R fault, not copied / printed digit flip / glmm optimiser end point
const STATUS_LABEL = Dict(:measured => "Measured", :gaps => "Partly matches R", :recorded => "Matches R, tolerance not recorded",
    :unrec => "Recorded comparison, counts not reconciled", :scope => "Group result only; this function itself not verified",
    :loose => "Group member, not itemised", :none => "Not verified", :trtest => "Translation test against R", :norc => "No R counterpart")
# weakest first; the weaker of two labels is the one shown when two records speak about the same name
const KIND_RANK = Dict(:norc => -1, :none => 0, :loose => 1, :scope => 2, :trtest => 3, :unrec => 4, :gaps => 5, :recorded => 6, :measured => 7)
# translation-test groups: (passing assertions, all assertions) per group id, and the group of each name in such a group
const TRCOUNT = Dict{String,Tuple{Int,Int}}()
const NAME_GROUP = Dict{String,String}()
# the label of a kind; a translation-test label carries its counts ("N of M" assertions passed)
setaside_label(K::Int) = "Measured, $K case$(K == 1 ? "" : "s") set aside"
klabel(k::Symbol, gid = nothing) = k == :trtest && gid !== nothing && haskey(TRCOUNT, gid) ? "Translation test against R: $(TRCOUNT[gid][1]) of $(TRCOUNT[gid][2]) assertions passed" :
    k == :measured && gid !== nothing && (sa = setaside_of_id(gid)) !== nothing ? setaside_label(sa[1]) : STATUS_LABEL[k]
# the Measured label of a name that has cases set aside: the cases of every record that covers it, added (NAME_SETASIDE is filled where the kind of the name is decided)
const NAME_SETASIDE = Dict{String,Tuple{Int,Vector{String}}}()
glabel(name) = KIND[name] == :measured && haskey(NAME_SETASIDE, name) ? (haskey(SETASIDE_WIRE_APPLIED, name) ? setaside_wire_label(name) : setaside_label(NAME_SETASIDE[name][1])) : klabel(KIND[name], get(NAME_GROUP, name, nothing))
# The one rule, as shown on the Verification, Reference and Compared with R pages (group_kind and ev_kind below implement it;
# check.jl recomputes the group steps from the data attributes of each Verification row). Steps 1 to 4 are tried in order.
const RULE_STEPS = [
    (:unrec, "Step 1. The recorded counts conflict: more matched than R cases, unmatched cases that the listed gaps do not explain, recorded outcomes that do not add up, or a second record of the same R cases (the other version's record, shown on the three-way comparison page) that gives more passes than there are cases."),
    (:gaps, "Step 2. Otherwise, if any recorded case did not match, or the record lists a gap or a failed or broken test, or a caution on the row names a feature that is not available in Julia, a case outside the stated agreement, or records that disagree on whether the feature is ready to use. The page then states how many of the recorded cases matched (N of M matched). A recorded tolerance does not change this step. The one exception is a record whose every unmatched case is classified, in the record itself, as R numerical noise: see Step 4."),
    (:recorded, "Step 3. Otherwise every recorded case matched and no gap is listed, but no tolerance is recorded for the group, so how closely Julia agrees with R is not known."),
    (:measured, "Step 4. Otherwise: a tolerance and an R case count are recorded for the group, the matched count is not larger than the case count, every case matched, and no gap is listed. Also Step 4: every case that did not match is classified in the record itself as R numerical noise (R run against R with one input moved by 1e-12 fails the same tolerance for that case), the record has no other gap, and the recorded tolerance, counts and case ids are present. The label then reads Measured, K cases set aside, K is the number of those cases, and the Verification row lists each case id. A case is never set aside where the record calls it a Julia difference or bug, a difference in an error text, an R fault, a fault of the comparison script, a case where R's own movement under the 1e-12 change is smaller than the gap, or a difference whose cause is not established; a printed-text case counts only where the record itself calls it R noise. Any other unmatched case keeps the group at Step 2."),
    (:trtest, "Translation tests (the groups whose name starts with \"Translation tests\") do not go through steps 1 to 4. Their test files compare Julia with stored output of R metafor 5.3-4, one assertion at a time, at the tolerance written at the top of each file. Such a group gets this label with its own counts, N of M: N assertions passed out of M run. These are assertions, not R cases, so the label says nothing about how many R cases there were. A group whose run did not finish gets Not verified."),
]
const NAME_STEPS = [
    (:scope, "the function's group was compared, but the record is not shown to describe this function's own code, or this function's own cases are NOT VERIFIED."),
    (:loose, "the function is listed as a member of a tested group, but the record gives it no figures of its own."),
    (:none, "no comparison with R is on record for this function. A check in one worked example, or the R 5.3-4 cross-check on simulated data, is reported in the function's own text where it exists, but it does not lift this label. This does not mean the function is wrong."),
]
rule_text(k) = (i = findfirst(s -> s[1] == k, RULE_STEPS); i !== nothing ? RULE_STEPS[i][2] : NAME_STEPS[findfirst(s -> s[1] == k, NAME_STEPS)][2])
# the rule as one block of HTML (identical on every page that shows it; check.jl compares the copies). badgef draws a label.
function rule_html(badgef)
    "<ol class=\"status-rule\">" * join(["<li>$(badgef(k)): $(esc(t))</li>" for (k, t) in RULE_STEPS], "") * "</ol>" *
    "<p>A function then gets its group's label, unless one of these applies (each gives the weaker label):</p><ul class=\"status-rule-names\">" *
    join(["<li>$(badgef(k)): $(esc(t))</li>" for (k, t) in NAME_STEPS], "") * "</ul>" *
    "<p>$(badgef(:norc)): a name that has no R function and no R behaviour to compare (a type, a constant, a loader or a helper that exists only in Julia), and that no record compares, gets this label instead of Not verified. It is not a weaker label: there is nothing on the R side to check. A name that any record compares keeps the label of that record.</p>" *
    "<p>One more source can lower a function's label: the wording of its own entry on the Compared with R page. Those entries are hand-written records. If an entry calls the function not verified, not itemised or not reconciled, says it matched without a tolerance, or lists gaps, the function gets the matching more cautious label. The entry's own status words are not shown as a label; only the label from this rule is. This is the one place where the wording of a record, and not its figures, sets a label; the function's own page then names the entry and quotes it. Group labels (steps 1 to 4) come from the figures alone.</p>" *
    "<p>Where two records speak about one function, the more cautious label is shown. The labels, from strongest to most cautious: $(join([esc(STATUS_LABEL[k]) * (k == :trtest ? " (shown with its counts: N of M assertions passed)" : "") for k in sort([k for k in keys(KIND_RANK) if k != :norc]; by = k -> -KIND_RANK[k])], "; ")). No R counterpart is listed apart, because it is not a degree of agreement. Only Measured says how close the agreement is. Matches R, tolerance not recorded means every recorded case matched, but how closely is not known. Partly matches R means at least one recorded case did not match, a test failed, or a gap or missing feature is listed; the page says how many cases matched. Translation test against R: N of M assertions passed means a test file compared the function with stored R 5.3-4 output and N of its M assertions passed; when N is less than M, some assertions failed.</p>"
end
# A short key to the labels, for the Reference index and the top of the Verification page: one line per label. It restates the rule above in
# plain words and decides nothing; the rule is RULE_STEPS / NAME_STEPS (rule_html), shown in full on the Verification and Compared with R pages.
# `counts` adds the number of names that carry each label (the same counts as kind_counts_html).
const LABEL_KEY = [
    (:measured, "Every recorded R case matched within a recorded tolerance, and no gap is listed."),
    (:recorded, "Every recorded case matched, but no tolerance is recorded, so how closely is not known."),
    (:gaps, "At least one recorded case did not match, or a gap, a failed test or a missing feature is listed. The function's page says how many cases matched."),
    (:trtest, "A test file compared the function with stored R 5.3-4 output. The label is shown with its counts (N of M assertions passed)."),
    (:unrec, "A comparison is on record, but its counts conflict, so they are not a match count."),
    (:scope, "The function's group was compared, but the record is not shown to cover this function's own code."),
    (:loose, "Listed as a member of a tested group, with no figures of its own."),
    (:none, "No comparison with R is on record. This does not mean the function is wrong."),
    (:norc, "There is no R function or R behaviour of this name to compare (a type, constant, loader or Julia-only helper), and no record compares it."),
]
label_key_html(; counts::Bool = false) = "<table class=\"ref label-key\"><thead><tr><th>Label</th>" * (counts ? "<th>Names</th>" : "") * "<th>What it means</th></tr></thead><tbody>" *
    join(["<tr><td>$(badge(k))</td>" * (counts ? "<td>$(count(==(k), values(KIND)))</td>" : "") * "<td>$(esc(t))</td></tr>" for (k, t) in LABEL_KEY]) * "</tbody></table>"
weaker(a::Symbol, b::Symbol) = KIND_RANK[a] <= KIND_RANK[b] ? a : b
const KIND = Dict{String,Symbol}()
const NEXPORTS = Ref(0)
const TEXTKIND = Dict{String,Symbol}()   # weakest wording-based label per Julia name, from the Compared with R entries
const SUPERSEDED_ENTRIES = Set{String}()   # Compared with R entries that fresh records have taken over for all their names
const TEXTSRC = Dict{String,Tuple{String,String}}()   # the entry (R name, record text) that gave TEXTKIND

function statusbox(status, inner)
    cls = status == :measured ? "status-ok" : status in (:loose, :unrec, :gaps, :recorded, :scope, :trtest, :norc) ? "notice" : "status-nv"
    "<div class=\"$cls\">$inner</div>"
end

# one colour per kind of label: Measured (green), Matches R (teal), Partly matches R (blue), translation test (purple),
# the three cautious group labels (grey), Not verified (amber)
const BADGE_CLASS = Dict(:measured => "ok", :recorded => "match", :gaps => "partial", :trtest => "tr", :unrec => "caution", :scope => "caution", :loose => "caution", :none => "nv", :norc => "caution")
badge(status, gid = nothing) = "<span class=\"badge $(BADGE_CLASS[status])\">$(esc(klabel(status, gid)))</span>"
nbadge(name) = "<span class=\"badge $(BADGE_CLASS[KIND[name]])\">$(esc(glabel(name)))</span>"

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
# A group tolerance is recorded only where the R test cases or Result column says "rtol X", "within X" or "exact, rtol 0 and atol 0" (a comparison that requires equality).
# A size of a difference (for example "up to 9e-4") is a gap, not a tolerance. A bare number in brackets next to a count,
# such as "(1e-10; ...)", is not read as a tolerance: the record does not say whether it is a tolerance or the largest
# difference found, or whether it is relative or absolute. A tolerance written in the gap column applies only to the
# cases named there (an override), so it is shown separately and is not the group's tolerance.
const TOL_PATTERNS = [r"\brtol (\d(?:\.\d+)?e-\d+)", r"\bwithin (\d(?:\.\d+)?e-\d+)", r"\bexact, rtol 0 and atol 0"]
const AMBIG_NUM = r"\((\d(?:\.\d+)?e-\d+);"
_toks(txts) = unique([m.match for txt in txts for p in TOL_PATTERNS for m in eachmatch(p, txt)])
tol_tokens(ev::Ev) = _toks((ev.rcases, ev.julia))
case_tol_tokens(ev::Ev) = setdiff(_toks((ev.gaps,)), tol_tokens(ev))
has_tolerance(ev::Ev) = !isempty(tol_tokens(ev))
tol_cell(ev::Ev) = (t = tol_tokens(ev); c = case_tol_tokens(ev);
    (isempty(t) ? "not recorded" : join(t, "; ")) * (isempty(c) ? "" : " (for the cases named in the gap column only: " * join(c, "; ") * ")"))
ambig_note(ev::Ev) = (m = match(AMBIG_NUM, ev.julia); m === nothing ? "" :
    "The figure $(m[1]) in brackets in the Result line is not read as a tolerance: the record does not say whether it is a tolerance or the largest difference found, or whether it is relative or absolute.")
# failed or broken tests reported in the Result column (step 2)
has_failures(ev::Ev) = occursin(r"\b[1-9]\d* (?:fail|broken)", ev.julia)
# the details of a count conflict, computed from the record; "" when there is none
function count_conflict(ev::Ev)
    cases, passes = ev_counts(ev)
    pp = py_pass(ev)
    if ev.id == "glmm"
        m = match(r"(\d+) match, (\d+) unmatched, (\d+) R errors", ev.julia)
        nr = CROSS === nothing ? nothing : (mm = match(r"(\d+) not run", join(string(p["py_rcases"]) for p in CROSS["pairs"] if p["jl_group"] == ev.title)); mm === nothing ? nothing : parse(Int, mm[1]))
        (m === nothing || cases === nothing || nr === nothing) && return "The recorded counts for this group do not add up."
        sm = sum(parse.(Int, m.captures))
        tot = (mt = match(r"\d+ of (\d+)", ev.rcases); mt === nothing ? nothing : parse(Int, mt[1]))
        return "$cases R cases are listed in the record ($(ev.rcases)), of which $nr were not run, so $(cases - nr) were scored; the recorded outcomes ($(m[1]) match, $(m[2]) unmatched, $(m[3]) R errors) add up to $sm. That leaves $(cases - nr - sm) scored case(s) ($(cases - nr) minus $sm) with no recorded outcome; the record does not say what happened to them." * (tot === nothing ? "" : " The record also does not say what the other $(tot - cases) of the $tot are.") * " These figures cannot all be right."
    elseif ev.id == "escalc"
        return "$passes passes are recorded against $cases R cases, so $(cases - passes) cases are not explained. The record says test assertions and R cases are counted differently, so this is not a per-case ratio." * (pp === nothing ? "" : " A second record of the same R cases (on the three-way comparison page) gives $pp passes.")
    elseif ev.id == "reshape"
        (pp === nothing || cases === nothing || pp <= cases) && return ""
        return "The Julia record gives $passes passes for $cases R cases, which is consistent on its own. A second record of the same $cases R cases (the other version's, on the three-way comparison page) gives $pp passes, which is more than the number of cases. Because two records of the same R cases do not agree, the counts are not reconciled; this lowers the Julia label too."
    elseif ev.id == "helpers"
        return "The record gives $cases R cases and no per-case pass count, only the word 'all'." * (pp === nothing ? "" : " A second record of the same R cases (on the three-way comparison page) gives $pp passes, which is more than the number of cases.") * " No tolerance is recorded."
    elseif haskey(GAP_CASES, ev.id) && cases !== nothing && passes !== nothing && cases - passes > GAP_CASES[ev.id]
        return "$cases R cases are recorded and $passes matched, so $(cases - passes) are unmatched, but the gaps listed cover only $(GAP_CASES[ev.id]) case(s). $(cases - passes - GAP_CASES[ev.id]) unmatched case(s) are not accounted for." * (ev.id == "bias" ? " The record also says some of the cases are R errors and does not say whether they are inside the matched count." : "")
    end
    cases === nothing || passes === nothing ? "" : count_caveat(ev.rcases, ev.julia, ev.gaps)
end
# group-level label from the record alone (see the policy above)
const LIMITED_GROUPS = Set(["profile_ls", "permutest_ls", "llplot", "funnel", "forest", "qqnorm", "plot_rma", "gosh", "plot_profile", "cumul_plots"])  # (radial and plot_infl left this set on 17 Dec 2026, owner ruling: see CARRIED_LIMITS) their cautions name a feature that is not implemented, or a case outside the stated agreement
istr(ev::Ev) = startswith(ev.id, "tr-")
# A limit of an old record that a fresh record does not lift: the caution is about whether the figure can be drawn (the renderer), and the fresh
# records compare numbers and drawing steps only (they say "Not covered: drawing"). The fresh record that replaced such an old record keeps the
# old record's caution and its place in step 2. To lift one, take the old id out of this set (an owner decision; nothing else needs changing).
const CARRIED_LIMITS = String[]   # 17 Dec 2026 (merge D, owner ruling of 17 Dec 2026): plot_infl and radial lifted on the drawing evidence (records/evidence-17dec/jp-17dec/drawing: every drawn case draws, panels equal R's plot() calls, stacked-fraction labels typeset)
carried_from(ev::Ev) = is_fresh(ev) ? (i = findfirst(o -> get(FRESH_ALIAS, o, "") == ev.id, CARRIED_LIMITS); i === nothing ? nothing : CARRIED_LIMITS[i]) : nothing
is_limited(ev::Ev) = ev.id in LIMITED_GROUPS || carried_from(ev) !== nothing
group_caution(ev::Ev) = haskey(GROUP_CAUTION, ev.id) ? GROUP_CAUTION[ev.id] : (o = carried_from(ev); o === nothing ? "" : get(GROUP_CAUTION, o, ""))
function group_kind(ev::Ev)
    istr(ev) && return get(TRCOUNT, ev.id, (0, 0))[2] > 0 ? :trtest : :none   # translation tests: their own rule
    isempty(count_conflict(ev)) || return :unrec                       # step 1
    noise_set_aside(ev) !== nothing && return :measured                # step 4, set-aside cases (every unmatched case is recorded R numerical noise)
    cases, passes = ev_counts(ev)
    nocount = cases === nothing || passes === nothing
    (has_gaps(ev) || has_failures(ev) || is_limited(ev) || (!nocount && passes < cases)) && return :gaps   # step 2 (tolerance not used)
    (nocount || !has_tolerance(ev)) && return :recorded                 # step 3
    :measured                                                           # step 4
end
# Step 4, set-aside cases. A record whose ONLY unmatched cases are classified, in the record's own gap text, as R numerical noise (the pre-fixed R-against-R
# check, one input moved by 1e-12, failed the same tolerance for that case) reads Measured with K = the number of those cases set aside. Recorded
# classifications only; nothing is reclassified here. Every gap segment must read "(i) N case(s), R numerical noise ..." (or "R's own numerical noise"),
# the clause before "Case id and first recorded difference" must not name a port difference or bug, an error text, an R fault, a fault of the comparison
# script, a cause that is not established, or R moving by less than the gap, and the case ids listed must number N. The count of cases that did not match
# must equal the sum of the N and cases - matched, and the record needs a tolerance, a matched-of-cases count, no failed or broken test and no carried limit.
# Returns (K, case ids) or nothing.
const NOISE_HEAD = r"^\((\d+)\) (\d+) cases?, (?:R numerical noise|R's own numerical noise)\b"
const NOISE_NOT = r"port|error text|R fault|harness|not established|cause not|not shown|smaller than|less than the gap|weak"i
const SETASIDE_MEMO = Dict{String,Any}()
function noise_set_aside(ev::Ev)
    istr(ev) && return nothing
    (has_gaps(ev) && !has_failures(ev) && !is_limited(ev) && has_tolerance(ev)) || return nothing
    cases, passes = ev_counts(ev)
    (cases === nothing || passes === nothing || passes >= cases) && return nothing
    m = match(r"^(\d+) cases? do(?:es)? not match\.\s*(.*)$"s, strip(ev.gaps))
    (m === nothing || parse(Int, m[1]) != cases - passes) && return nothing
    K = 0; ids = String[]
    for sg in split(m[2], r"(?<=[.\)]) (?=\(\d+\) \d+ cases?, )")
        sg = strip(sg)
        h = match(NOISE_HEAD, sg); h === nothing && return nothing
        parts = split(sg, "Case id and first recorded difference:"; limit = 2)
        length(parts) == 2 || return nothing
        occursin(NOISE_NOT, parts[1]) && return nothing
        sid = unique([x.captures[1] for x in eachmatch(r"(?:^|; )\s*([A-Za-z0-9_.]+/[^\s:;]+):", strip(parts[2]))])
        length(sid) == parse(Int, h[2]) || return nothing
        K += length(sid); append!(ids, sid)
    end
    K == cases - passes ? (K, ids) : nothing
end
function setaside_of_id(gid::AbstractString)
    haskey(SETASIDE_MEMO, gid) && return SETASIDE_MEMO[gid]
    i = findfirst(e -> e.id == gid, EVIDENCE); i === nothing && (i = findfirst(e -> e.id == gid, FRESH_ALL); i === nothing && return nothing; return SETASIDE_MEMO[gid] = noise_set_aside(FRESH_ALL[i]))
    SETASIDE_MEMO[gid] = noise_set_aside(EVIDENCE[i])
end
# which parts of step 2 apply to a group (shown on the function pages, so the reader sees why)
function step2_reasons(ev::Ev)
    cases, passes = ev_counts(ev); r = String[]
    has_gaps(ev) && push!(r, "the record lists gaps (the Unmatched, measured gap line)")
    has_failures(ev) && push!(r, "the record reports failed or broken tests (the Matched line)")
    (cases !== nothing && passes !== nothing && passes < cases) && push!(r, "$passes of $cases recorded cases matched")
    is_limited(ev) && push!(r, "a caution below names a feature that is not available in Julia, a case outside the stated agreement, or records that disagree on whether the feature is ready")
    r
end
# "N of M matched", stated next to every Partly matches R label
matched_note(ev::Ev) = ((c, p) = ev_counts(ev); (c === nothing || p === nothing) ? "no matched count against a case count is recorded" : "$p of $c matched")
# the inputs of steps 1 to 4, written on each Verification row so that check.jl can recompute the label
function rule_attrs(ev::Ev)
    cases, passes = ev_counts(ev)
    "data-conflict=\"$(isempty(count_conflict(ev)) ? 0 : 1)\" data-gaps=\"$(has_gaps(ev) ? 1 : 0)\" data-failed=\"$(has_failures(ev) ? 1 : 0)\" data-limit=\"$(is_limited(ev) ? 1 : 0)\" data-cases=\"$(something(cases, ""))\" data-matched=\"$(something(passes, ""))\" data-tol=\"$(esc(join(tol_tokens(ev), "|")))\" data-casetol=\"$(esc(join(case_tol_tokens(ev), "|")))\" data-tr=\"$(istr(ev) ? join(get(TRCOUNT, ev.id, (0, 0)), "|") : "")\" data-setaside=\"$(let sa = noise_set_aside(ev); sa === nothing ? 0 : sa[1] end)\""
end
const SCOPE_NAMES = Set(["vif", "cumul"])   # the group record is not shown to be this function's own code, or its own cases are NOT VERIFIED
# Step 4, wired noise names (12 Dec 2026, Shinichi: "Yes, count R-noise names"). A record whose gap text is NOT in the set-aside format above can still read
# Measured FOR A NAME when every one of its unmatched cases is shown to be R noise by the jitter test (a random relative 1e-12 on every non-integer input of
# the R call, 10 to 20 seeds, live R 5.3-4; the case is noise only if R's own value moves by at least the recorded port-R gap). The cases and the evidence
# tables are in noise_wire.json (written by planning/w5/julia-noise-wire-12dec/build_noise_wire.py from the evidence tables). The record is not edited and
# no tolerance is changed. A record counts only if: its only reason for Partly is its unmatched cases (no failed test, no carried limit, a tolerance
# recorded, counts that do not conflict), and the wire lists exactly as many cases for it as it has unmatched cases. One more unmatched case, or a record
# that is weaker for another reason, keeps the name Partly. The label is then "Measured, K cases set aside" (K = the cases of every record, added).
const NOISE_WIRE = let f = joinpath(ROOT, "noise_wire.json"); isfile(f) ? JSON.parsefile(f) : Dict{String,Any}() end
# 16 Dec 2026: noise_wire_additions.json appends R-noise names without editing the pinned noise_wire.json. The build STOPS if an added name is already in the wire
# or if an entry has no "cases", "evidence" or "summary".
let f = joinpath(ROOT, "noise_wire_additions.json")
    if isfile(f)
        for (name, w) in JSON.parsefile(f)["additions"]
            haskey(NOISE_WIRE, name) && error("noise_wire_additions.json: $name is already in noise_wire.json")
            all(k -> haskey(w, k) && !isempty(w[k]), ("cases", "evidence", "summary")) || error("noise_wire_additions.json: the entry for $name lacks cases, evidence or summary")
            NOISE_WIRE[name] = w
        end
    end
end
# 16 Dec 2026 (L3b): the Mac-only notice. The comparisons behind the labels of these four names (and the rma_mv rows of the Verification page) were run on macOS arm64,
# where rma_mv uses R's order of arithmetic by default. check.jl requires the notice (id mv-rorder-notice) on exactly these pages and on verification.html.
# 16 Dec 2026 (merge C): as_data_frame_confint and as_data_frame_list_confint are added: in the rerun of the list.rma coercions on macOS arm64 the rma_mv confint cases adf/CI_Mv and adf/CI_Mv_s1 match R (they did not in the earlier run), which is the R-order path of rma_mv.
# 16 Dec 2026 (merge C, review of merge B): rma_mv, RmaMv, cooks_distance and dfbetas are added: they are Measured only on the macOS arm64 rerun with the R-order path of rma_mv on (rma_mv_fits_fresh 741 of 742; the retired cooks_distance and dfbetas cases match only on that path).
const MV_RORDER_NAMES = ["confint_rma_mv", "SummaryRmaMv", "rstandard", "rstudent", "as_data_frame_confint", "as_data_frame_list_confint", "rma_mv", "RmaMv", "cooks_distance", "dfbetas"]
const MV_RORDER_NOTICE = "Measured on macOS arm64. There, rma_mv uses R's call order and vecLib arithmetic by default, provided R's own libRlapack library is also found (rma_mv fits are about 1.4 times slower); on other systems, or on a Mac where R's libRlapack is not found, the earlier path is used silently and the comparison with R behind this label was not run there. METAFOR_MV_VECLIB=0 opts out; =1 opts in."
mv_rorder_notice_html() = "<p class=\"note\" id=\"mv-rorder-notice\"><strong>Platform.</strong> " * esc(MV_RORDER_NOTICE) * "</p>"
# 16 Dec 2026 (L2): the Mac-only notice of the lme4-order path of rma_glmm. The comparisons behind the labels of these names were run on macOS arm64, where the
# glmer() fits of rma_glmm use lme4's own order of arithmetic by default; the label of each rests on rma.glmm cases that match R only with that path.
# check.jl requires the notice (id glmm-rorder-notice) on exactly these pages and on verification.html.
# 16 Dec 2026 (merge C): emmprep, RmaGlmm, print_rma_glmm and vcov_mat are added: their labels, or the set-aside cases printed on their pages, change with the rerun of the rma_glmm cases on macOS arm64 (emmprep: grid-glmm matches; RmaGlmm and print_rma_glmm: the glmm cases that matched only with lme4's order of arithmetic are no longer set aside; vcov_mat: V_G0_fitted).
const GLMM_RORDER_NAMES = ["DeltaMethod", "EmmGrid", "EmmSummary", "addpoly_predict", "addpoly_rma", "as_data_frame_list_rma", "as_matrix", "as_matrix_list_rma", "emmeans", "fit_call", "head_list_rma", "emmprep", "RmaGlmm", "print_rma_glmm", "vcov_mat", "update_rma", "FitStats", "PredictRma"]
# 17 Dec 2026 (merge D): update_rma is added: it is Measured only through the update cases of rma.glmm fits that match R on the lme4-order path. Measured by rerunning the update lane on this tree with METAFOR_GLMM_VECLIB=0: 9 more update cases of rma.glmm fits fail (24 failing update cases instead of 15; planning/w5/julia-merge-d-16dec/logs/glmm-path).
# 19 Dec 2026: FitStats and PredictRma are added. They now carry the label of their own records (FitStats_fresh, PredictRma_fresh; before, "Group member, not itemised"), and those records
# match in full only with the lme4-order path: with the three R-order paths switched off FitStats_fresh reads 82 of 84 and PredictRma_fresh 115 of 118, the failing cases being rma.glmm UM.FS fits
# (docs-port/records/port-records-19dec/result-types/paths-off-result-classes.tsv). Confint (89 of 89 either way) needs no notice.
const GLMM_RORDER_NOTICE = "Measured on macOS arm64. There, the glmer() fits of rma_glmm use lme4's own order of arithmetic by default (no measurable cost), provided R's own libRlapack library is also found; on other systems, or on a Mac where R's libRlapack is not found, the earlier path is used silently and the comparison with R behind this label was not run there. METAFOR_GLMM_VECLIB=0 opts out; =1 opts in."
glmm_rorder_notice_html() = "<p class=\"note\" id=\"glmm-rorder-notice\"><strong>Platform.</strong> " * esc(GLMM_RORDER_NOTICE) * "</p>"
# 19 Dec 2026 (merge E, owner ruling: the R-order path of rma.ls is the default on macOS arm64 only): the Mac-only notice of that path. LS_RORDER_NAMES are the names with a record in which at least one
# case matches R only with the path on (measured per record as more matching cases with the path on, the default, than with METAFOR_LS_VECLIB=0: the five lanes rerun both ways on the merged tree, and the ten lanes of the rma.ls work
# before and after the path; the list is written by scripts of the merge, not typed). check.jl requires the notice (id ls-rorder-notice) on exactly these pages and on verification.html.
# 20 Dec 2026 (merge p100): AnovaWald and rtext are added: in the reruns of 20 Dec 2026 their newly matching cases (AnovaWald/LS_bcg-att2; rtext/print/ls_int, rtext/summary/ls_int, rtext/summary-dig6/ls_mods)
# fail again with METAFOR_LS_VECLIB=0 (the six lanes rerun both ways on the Mac, docs-port/records/p100/paths-off/paths-off-lost.tsv).
const LS_RORDER_NAMES = ["AnovaWald", "rtext", "PermutestRmaUni", "Rma", "RmaLs", "SummaryRma", "SummaryRmaX", "anova", "anova_list", "as_data_frame", "as_data_frame_anova", "as_data_frame_list_anova", "as_data_frame_list_confint", "as_data_frame_vif", "coef", "confint", "fitstats", "permutest", "permutest_ls", "plot_profile", "predict", "profile", "profile_rma_ls", "se", "se_rma", "update", "update_rma", "vcov", "vcov_mat"]
const LS_RORDER_NOTICE = "Measured on macOS arm64. There, location-scale fits of rma_uni (R's rma.ls) use R's order of arithmetic by default, provided Apple's vecLib and R's own libRlapack library are also found; on other systems, or on a Mac where R's libRlapack is not found, the earlier path is used silently and the comparison with R behind this label was not run there. METAFOR_LS_VECLIB=0 opts out; =1 opts in."
ls_rorder_notice_html() = "<p class=\"note\" id=\"ls-rorder-notice\"><strong>Platform.</strong> " * esc(LS_RORDER_NOTICE) * "</p>"
# 20 Dec 2026 (merge p100): the Mac-only notice of the R-order path of continuous selection models (selmodel; METAFOR_SEL_VECLIB, merge F). SEL_RORDER_NAMES are the names with a record of the reruns of
# 20 Dec 2026 in which at least one case matches R with the path on (the default on macOS arm64) and fails with METAFOR_SEL_VECLIB=0 (the six lanes rerun both ways on the Mac, docs-port/records/p100/paths-off/paths-off-lost.tsv;
# each lost case mapped to the names of its record). Records not rerun in this merge were not measured with the path off. check.jl requires the notice (id sel-rorder-notice) on exactly these pages and on verification.html.
const SEL_RORDER_NAMES = ["Rma", "RmaUniSelmodel", "SummarySelmodel", "as_data_frame", "as_data_frame_list_confint", "profile", "se", "se_rma", "selmodel"]
const SEL_RORDER_NOTICE = "Measured on macOS arm64. There, selection models (selmodel) use R's order of arithmetic by default, provided Apple's vecLib and R's own libRlapack library are also found; on other systems, or on a Mac where R's libRlapack is not found, the earlier path is used silently and the comparison with R behind this label was not run there. METAFOR_SEL_VECLIB=0 opts out; =1 opts in."
sel_rorder_notice_html() = "<p class=\"note\" id=\"sel-rorder-notice\"><strong>Platform.</strong> " * esc(SEL_RORDER_NOTICE) * "</p>"
const NOISE_WIRE_APPLIED = Dict{String,Tuple{Int,Vector{String}}}()   # name => (cases set aside in wired records, noise and set-aside together; the wired record ids)
# Step 4, the owner's four set-aside rules (12 Dec 2026, Shinichi: "yes, set aside" to each; planning/w5/EVENING-DAY5.md). setaside_wire.json lists, per
# name and record, failing cases set aside under one rule each: {name: {"cases": {record_id: [{"case", "rule" (R1..R4), "evidence", "note"}]}}}. They count
# exactly like the noise cases above: a record flips to Measured for a name only when the noise cases and the set-aside cases together (distinct case ids)
# number exactly its unmatched cases and the record has no other reason for Partly (the same conditions as above). Records are not edited. An entry with a
# rule outside R1..R4, or with no case, evidence or note, is a warning (warnings are errors) and does not count, so its record stays Partly.
const SETASIDE_WIRE = let f = joinpath(ROOT, "setaside_wire.json"); isfile(f) ? JSON.parsefile(f) : Dict{String,Any}() end
# 16 Dec 2026 (L1c): setaside_note_overrides.json replaces the printed note of single cases whose pinned note went stale or was worded wrongly. Keyed by record id + case id;
# the build STOPS if the wire's note is not exactly the recorded old text, or if an override matches no entry.
# 16 Dec 2026 (merge C): a second file, setaside_note_overrides_c.json (the closing sentence that names an internal patch file is dropped from 33 R4 notes), is read the same way.
for f in (joinpath(ROOT, "setaside_note_overrides.json"), joinpath(ROOT, "setaside_note_overrides_c.json"), joinpath(ROOT, "setaside_note_overrides_d.json"))   # merge D: _d replaces the word "port" in 9 update notes
    if isfile(f)
        for o in JSON.parsefile(f)["overrides"]
            hit = 0
            for (_, w) in SETASIDE_WIRE, x in get(get(w, "cases", Dict()), o["record"], [])
                x isa AbstractDict && strip(string(get(x, "case", ""))) == o["case"] || continue
                string(x["note"]) == o["old"] || error("setaside_note_overrides.json: the note of $(o["case"]) in $(o["record"]) is no longer the recorded old text; refusing to override")
                x["note"] = o["new"]; hit += 1
            end
            hit > 0 || error("setaside_note_overrides.json: no wire entry for $(o["case"]) in $(o["record"])")
        end
    end
end
# 16 Dec 2026: setaside_wire_additions.json appends set-aside entries without editing the pinned setaside_wire.json. The build STOPS if an added case is already in the wire
# for that record, or if an entry has no "case", "rule", "evidence" or "note".
# 16 Dec 2026 (JA): a second pinned file, setaside_wire_additions_b.json, is read after the first in the same way (same stops).
# 16 Dec 2026 (lane JD): a third, setaside_wire_additions_jd.json (R1, selection-model Hessian standard errors), is read after those two.
# 16 Dec 2026 (L2): setaside_wire_cmel_16dec.json (CM.EL default Hessian, owner ruling of 16 Dec 2026) is read the same way, after those three.
# 16 Dec 2026 (merge C): setaside_wire_hahn_cmel_16dec.json (R1 for the hahn CM.EL case only, owner ruling of 16 Dec 2026) is read last; the build STOPS if it names any other case or rule (checked just below).
for f in (joinpath(ROOT, "setaside_wire_additions.json"), joinpath(ROOT, "setaside_wire_additions_b.json"), joinpath(ROOT, "setaside_wire_additions_jd.json"), joinpath(ROOT, "setaside_wire_cmel_16dec.json"), joinpath(ROOT, "setaside_wire_hahn_cmel_16dec.json"), joinpath(ROOT, "setaside_wire_additions_17dec.json"), joinpath(ROOT, "setaside_wire_cmel_e_19dec.json"), joinpath(ROOT, "setaside_wire_r1_e_19dec.json"))   # merge E (19 Dec 2026): the CM.EL read-through file and the R1 file of this merge are read last (their closed lists are checked below)   # merge D (17 Dec 2026): the owner rulings of 17 Dec 2026 (radial/gEL, labbe legend, update CM.EL and R1), pinned in check.jl
    if isfile(f)
        for (name, w) in JSON.parsefile(f)["additions"]
            dst = get!(get!(SETASIDE_WIRE, name, Dict{String,Any}("cases" => Dict{String,Any}())), "cases", Dict{String,Any}())
            for (rid, xs) in get(w, "cases", Dict())
                have = Set(strip(string(get(x, "case", ""))) for x in get(dst, rid, []) if x isa AbstractDict)
                lst = get!(dst, rid, Any[])
                for x in xs
                    all(k -> haskey(x, k) && !isempty(strip(string(x[k]))), ("case", "rule", "evidence", "note")) || error("$(basename(f)): an entry for $name / $rid lacks case, rule, evidence or note")
                    strip(string(x["case"])) in have && error("$(basename(f)): $(x["case"]) is already in the wire for $rid")
                    push!(lst, Dict{String,Any}(x))
                end
            end
        end
    end
end
# 16 Dec 2026: setaside_wire_additions_r7.json (owner decision of 16 Dec 2026: rule R7, for qqnorm.labelout only). Same append as above; the build STOPS if R7 is used for any case but qqnorm / qqnorm_fresh / qqnorm.labelout.
let f = joinpath(ROOT, "setaside_wire_additions_r7.json")
    if isfile(f)
        for (name, w) in JSON.parsefile(f)["additions"]
            dst = get!(get!(SETASIDE_WIRE, name, Dict{String,Any}("cases" => Dict{String,Any}())), "cases", Dict{String,Any}())
            for (rid, xs) in get(w, "cases", Dict())
                have = Set(strip(string(get(x, "case", ""))) for x in get(dst, rid, []) if x isa AbstractDict)
                lst = get!(dst, rid, Any[])
                for x in xs
                    all(k -> haskey(x, k) && !isempty(strip(string(x[k]))), ("case", "rule", "evidence", "note")) || error("setaside_wire_additions_r7.json: an entry for $name / $rid lacks case, rule, evidence or note")
                    (x["rule"] == "R7" && (name, rid, strip(string(x["case"]))) == ("qqnorm", "qqnorm_fresh", "qqnorm.labelout")) || error("setaside_wire_additions_r7.json: rule R7 is for qqnorm / qqnorm_fresh / qqnorm.labelout only, not $name / $rid / $(x["case"])")
                    strip(string(x["case"])) in have && error("setaside_wire_additions_r7.json: $(x["case"]) is already in the wire for $rid")
                    push!(lst, Dict{String,Any}(x))
                end
            end
        end
    end
end
# 19 Dec 2026 (merge E): setaside_wire_cmel_e_19dec.json holds only the three GL_cmel cases (predict, vcov, summary of the dat.bcg CM.EL fit) under rule R2; the build STOPS if it names any other case, record or rule.
let f = joinpath(ROOT, "setaside_wire_cmel_e_19dec.json")
    if isfile(f)
        ok = Set([("predict", "predict_fresh", "predict/GL_cmel"), ("vcov", "vcov_fresh", "vcov/GL_cmel"), ("SummaryRma", "summary_fresh", "summary/GL_cmel"), ("SummaryRmaX", "summary_fresh", "summary/GL_cmel")])
        for (name, w) in JSON.parsefile(f)["additions"], (rid, xs) in w["cases"], x in xs
            (x["rule"] == "R2" && (name, rid, strip(string(x["case"]))) in ok) || error("setaside_wire_cmel_e_19dec.json: the file is for the three GL_cmel cases under rule R2 only, not $name / $rid / $(x["case"]) / $(x["rule"])")
        end
    end
end
# 19 Dec 2026 (merge E): setaside_wire_r1_e_19dec.json may use rule R1 only, and only with a ratio table: every entry must cite an evidence file r1-ratio-table.tsv in which every row of its case (one row per
# failing element) has 20 seeds and a ratio (R's largest own movement under the relative 1e-12 jitter / the gap between Julia and R) of at least 1, with the verdict FOUND. The build STOPS otherwise.
let f = joinpath(ROOT, "setaside_wire_r1_e_19dec.json")
    if isfile(f)
        for (name, w) in JSON.parsefile(f)["additions"], (rid, xs) in w["cases"], x in xs
            x["rule"] == "R1" || error("setaside_wire_r1_e_19dec.json: rule R1 only, not $(x["rule"]) for $name / $rid / $(x["case"])")
            tabs = [string(e) for e in x["evidence"] if endswith(string(e), "r1-ratio-table.tsv")]
            length(tabs) == 1 && isfile(joinpath(ROOT, tabs[1])) || error("setaside_wire_r1_e_19dec.json: $(x["case"]) cites no r1-ratio-table.tsv that exists")
            hit = false
            for line in eachline(joinpath(ROOT, tabs[1]))   # columns: name, record, case id, element, port value, R seed 0, gap, R max move over seeds 1-20, move/gap, ..., R values seeds 1..20, verdict
                g = split(line, '\t'); (length(g) >= 13 && g[1] == name && g[2] == rid && g[3] == strip(string(x["case"]))) || continue
                (length(split(g[12], ';')) == 20 && something(tryparse(Float64, g[9]), 0.0) >= 1.0 && startswith(g[13], "FOUND")) || error("setaside_wire_r1_e_19dec.json: the ratio table does not show R1 for $(x["case"]) element $(g[4]) (20 seeds, largest R move / gap at least 1)")
                hit = true
            end
            hit || error("setaside_wire_r1_e_19dec.json: the ratio table has no row for $(x["case"])")
        end
    end
end
let f = joinpath(ROOT, "setaside_wire_hahn_cmel_16dec.json")
    if isfile(f)
        for (name, w) in JSON.parsefile(f)["additions"], (rid, xs) in w["cases"], x in xs
            (name == "rma_glmm" && rid == "glmm_cmel_jlfix14_hahn" && x["rule"] == "R1" && strip(string(x["case"])) == "hahn/CM.EL") || error("setaside_wire_hahn_cmel_16dec.json: rule R1 is for the hahn CM.EL case only, not $name / $rid / $(x["case"]) / $(x["rule"])")
        end
    end
end
# 16 Dec 2026 (JA): setaside_wire_removals.json drops pinned set-aside entries whose case matches R in the later rerun of its record (the wire is never edited). The build STOPS
# if a removal names a case that is not in the wire (after the additions) for that name and record, or if an entry has no reason.
let f = joinpath(ROOT, "setaside_wire_removals.json")
    if isfile(f)
        for (name, w) in JSON.parsefile(f)["removals"]
            haskey(w, "reason") && !isempty(strip(string(w["reason"]))) || error("setaside_wire_removals.json: the entry for $name has no reason")
            for (rid, cs) in w["cases"]
                lst = get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, nothing)
                lst === nothing && error("setaside_wire_removals.json: no wire entries for $name / $rid")
                for c in cs
                    i = findfirst(x -> x isa AbstractDict && strip(string(get(x, "case", ""))) == c, lst)
                    i === nothing && error("setaside_wire_removals.json: $c is not in the wire for $name / $rid")
                    deleteat!(lst, i)
                end
            end
        end
    end
end
# 16 Dec 2026 (lane JC): setaside_wire_jc.json (pinned in check.jl) changes the in-memory wire without editing setaside_wire.json.
#   "retire": a pinned entry for a case that now MATCHES in the current record is dropped (the wire needs exactly the record's unmatched cases). The build STOPS if the
#   entry is not there, if its note is not the recorded old text, or if the record's own text still lists the case.
#   "replace": rule, evidence and note of one pinned entry are replaced (old rule and old note must match, or the build STOPS).
let f = joinpath(ROOT, "setaside_wire_jc.json")
    if isfile(f)
        J = JSON.parsefile(f)
        findx(o) = (xs = get(get(get(SETASIDE_WIRE, o["name"], Dict()), "cases", Dict()), o["record"], []); i = findfirst(x -> x isa AbstractDict && strip(string(get(x, "case", ""))) == o["case"], xs); (xs, i))
        for o in J["retire"]
            xs, i = findx(o); i === nothing && error("setaside_wire_jc.json: no wire entry for $(o["case"]) in $(o["record"]); refusing to retire")
            string(xs[i]["note"]) == o["old_note"] || error("setaside_wire_jc.json: the note of $(o["case"]) is no longer the recorded old text; refusing to retire")
            j = findfirst(e -> e.id == o["record"], FRESH_ALL); j === nothing && error("setaside_wire_jc.json: record $(o["record"]) is not a fresh record")
            occursin(o["case"], FRESH_ALL[j].gaps) && error("setaside_wire_jc.json: record $(o["record"]) still lists $(o["case"]) as unmatched; refusing to retire")
            deleteat!(xs, i)
        end
        for o in J["replace"]
            xs, i = findx(o); i === nothing && error("setaside_wire_jc.json: no wire entry for $(o["case"]) in $(o["record"]); refusing to replace")
            (string(xs[i]["note"]) == o["old_note"] && string(xs[i]["rule"]) == o["old_rule"]) || error("setaside_wire_jc.json: the rule or note of $(o["case"]) is no longer the recorded old text; refusing to replace")
            xs[i]["rule"] = o["rule"]; xs[i]["evidence"] = o["evidence"]; xs[i]["note"] = o["note"]
        end
    end
end
# 19 Dec 2026 (merge E): METAFOR_WIRE_ENTRIES=<file> writes every wire entry at this point (kind, name, record, case, rule) and <file>.records.tsv (record, cases, matched, names); and <file>.records.json (the records as read); with
# METAFOR_WIRE_ENTRIES_STOP=1 the run ends here. Used only by the scripts that find stale entries; it changes no label and no page.
let f = get(ENV, "METAFOR_WIRE_ENTRIES", "")
    if !isempty(f)
        open(f, "w") do io
            println(io, "kind\tname\trecord\tcase\trule")
            for (name, w) in SETASIDE_WIRE
                w isa AbstractDict || continue
                for (rid, xs) in get(w, "cases", Dict()), x in xs
                    x isa AbstractDict && println(io, join(("setaside", name, rid, strip(string(get(x, "case", ""))), string(get(x, "rule", ""))), '\t'))
                end
            end
            for (name, w) in NOISE_WIRE, (rid, cs) in get(w, "cases", Dict()), c in cs
                println(io, join(("noise", name, rid, string(c), ""), '\t'))
            end
        end
        open(f * ".records.tsv", "w") do io
            println(io, "record\tcases\tmatched\tnames")
            for e in FRESH_ALL
                c, q = ev_counts(e); println(io, join((e.id, c === nothing ? "" : string(c), q === nothing ? "" : string(q), join(vcat(e.names, e.loose), ",")), '\t'))
            end
        end
        open(f * ".records.json", "w") do io   # the records as the build reads them (after the wording rules), for the scripts that write a new record copy
            JSON.print(io, [Dict("id" => e.id, "title" => e.title, "names" => e.names, "loose" => e.loose, "rcases" => e.rcases, "julia" => e.julia, "gaps" => e.gaps, "source" => e.source, "note" => e.note, "lane" => get(FRESH_LANE, e.id, "")) for e in FRESH_ALL])
        end
        get(ENV, "METAFOR_WIRE_ENTRIES_STOP", "") == "1" && exit(0)
    end
end
# 19 Dec 2026 (merge E, owner ruling of 17 Dec 2026: stale entries are retired): setaside_wire_removals_e_19dec.json and noise_wire_removals_e_19dec.json drop entries of the pinned set-aside and noise wires
# for cases that match R in the rerun of their record (the pinned files are never edited). They are read here, before the removals of 16 and 17 Dec 2026, whose count checks then see the wire without them.
# The build STOPS if a file is unreadable, if an entry has no reason (noise: no summary_note) or no evidence file that exists, if the evidence table has no row "fail then match" for a removed case, if a
# removed case is not in the wire for that name and record, if the record is not a fresh record, if the record's own gap text still lists the removed case, or (checked after all removals, E_REMOVED below)
# if more entries are left for the name and record than the record has unmatched cases.
_e_idchar(c::Char) = isletter(c) || isdigit(c) || c in ('_', '=', '-', '/')
function _e_listed(cid::AbstractString, gaps::AbstractString)   # the case id stands in the gap text as a whole word
    for r in findall(cid, gaps)
        a = first(r) > firstindex(gaps) ? gaps[prevind(gaps, first(r))] : ' '
        b = last(r) < lastindex(gaps) ? gaps[nextind(gaps, last(r))] : ' '
        (_e_idchar(a) || a == '.' || _e_idchar(b)) || return true
    end
    false
end
const E_REMOVED = Set{Tuple{String,String}}()
for (f, kind) in ((joinpath(ROOT, "setaside_wire_removals_e_19dec.json"), :setaside), (joinpath(ROOT, "noise_wire_removals_e_19dec.json"), :noise))
    isfile(f) || continue
    bn = basename(f)
    J = try JSON.parsefile(f) catch err; error("$bn: cannot be read: $(sprint(showerror, err))") end
    haskey(J, "removals") || error("$bn: no \"removals\" key")
    for (name, w) in J["removals"]
        haskey(w, "reason") && !isempty(strip(string(w["reason"]))) || error("$bn: the entry for $name has no reason")
        kind == :noise && !(haskey(w, "summary_note") && !isempty(strip(string(w["summary_note"])))) && error("$bn: the entry for $name has no summary_note")
        ef = get(w, "evidence", []); (!isempty(ef) && all(e -> isfile(joinpath(ROOT, string(e))), ef)) || error("$bn: the entry for $name has no evidence file that exists")
        rows = Set{Tuple{String,String,String}}()
        for e in ef
            endswith(string(e), ".tsv") || continue
            for line in eachline(joinpath(ROOT, string(e)))
                (!isempty(line) && !startswith(line, "#") && !startswith(line, "name\t")) || continue
                g = split(line, '\t'); length(g) >= 7 && g[4] == "fail" && g[6] == "match" && push!(rows, (g[1], g[2], g[3]))
            end
        end
        kind == :noise && !haskey(NOISE_WIRE, name) && error("$bn: $name is not in the noise wire")
        for (rid, cs) in w["cases"]
            lst = kind == :noise ? get(NOISE_WIRE[name]["cases"], rid, nothing) : get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, nothing)
            lst === nothing && error("$bn: no wire entries for $name / $rid")
            j = findfirst(e -> e.id == rid, FRESH_ALL); j === nothing && error("$bn: record $rid is not a fresh record")
            for c in cs
                (name, rid, string(c)) in rows || error("$bn: the evidence table has no row 'fail then match' for $name / $rid / $c")
                i = kind == :noise ? findfirst(x -> string(x) == c, lst) : findfirst(x -> x isa AbstractDict && strip(string(get(x, "case", ""))) == c, lst)
                i === nothing && error("$bn: $c is not in the wire for $name / $rid")
                _e_listed(last(split(string(c), "::")), FRESH_ALL[j].gaps) && error("$bn: record $rid still lists $c as unmatched; refusing to retire")
                deleteat!(lst, i)
            end
            push!(E_REMOVED, (name, rid))
        end
        kind == :noise && (NOISE_WIRE[name]["summary"] = string(NOISE_WIRE[name]["summary"]) * " " * string(w["summary_note"]))
    end
end
# 19 Dec 2026 (review of merge E): the R1 entry of permutest.rma.ls::att was measured on earlier arithmetic and its note and table no longer
# describe this build, so it is withdrawn here (the pinned wire is not edited). This only makes the label stricter.
let lst = SETASIDE_WIRE["permutest"]["cases"]["argsweep_permutest_fresh"]
    i = findfirst(x -> x isa AbstractDict && strip(string(get(x, "case", ""))) == "permutest.rma.ls::att", lst)
    i === nothing && error("permutest.rma.ls::att is not in the set-aside wire; remove this withdrawal")
    deleteat!(lst, i)
end
# 20 Dec 2026 (lane jl-n-perm): two new R1 files, each with a ratio table measured on the current port values (20 seeds, relative 1e-12 jitter, live R). setaside_wire_r1_n_20dec.json puts permutest.rma.ls::att
# back; setaside_wire_r1_n_plot_20dec.json holds the two rows of plot.permutest. The build STOPS unless each file holds exactly its closed list of entries under rule R1 and every row of its
# r1-ratio-table.tsv has 20 seeds, a ratio of at least 1 and the verdict FOUND.
for (fn, want) in (("setaside_wire_r1_n_20dec.json", [("permutest", "argsweep_permutest_fresh", "permutest.rma.ls::att")]),
                   ("setaside_wire_r1_n_plot_20dec.json", [("plot_permutest", "argsweep_plot_permutest_fresh", "plot.permutest.rma.uni::QS"), ("plot_permutest", "argsweep_plot_permutest_fresh", "plot.permutest.rma.uni::alpha")]))
    f = joinpath(ROOT, fn)
    isfile(f) || continue
    ents = [(name, rid, x) for (name, w) in JSON.parsefile(f)["additions"] for (rid, xs) in w["cases"] for x in xs]
    (sort([(n, r, strip(string(x["case"]))) for (n, r, x) in ents]) == want && all(e -> e[3]["rule"] == "R1", ents)) || error("$fn: the file is for exactly these entries under rule R1: $want")
    for (name, rid, x) in ents
        all(k -> haskey(x, k) && !isempty(strip(string(x[k]))), ("case", "rule", "evidence", "note")) || error("$fn: an entry lacks case, rule, evidence or note")
        tabs = [string(e) for e in x["evidence"] if endswith(string(e), "r1-ratio-table.tsv")]
        length(tabs) == 1 && isfile(joinpath(ROOT, tabs[1])) || error("$fn: $(x["case"]) cites no r1-ratio-table.tsv that exists")
        nrow = 0
        for line in eachline(joinpath(ROOT, tabs[1]))
            g = split(line, '\t'); (length(g) >= 13 && g[1] == name && g[2] == rid && g[3] == strip(string(x["case"]))) || continue
            (length(split(g[12], ';')) == 20 && something(tryparse(Float64, g[9]), 0.0) >= 1.0 && startswith(g[13], "FOUND")) || error("$fn: the ratio table does not show R1 for $(x["case"]) element $(g[4]) (20 seeds, largest R move / gap at least 1)")
            nrow += 1
        end
        nrow > 0 || error("$fn: the ratio table has no row for $(x["case"])")
        lst = get!(get!(get!(SETASIDE_WIRE, name, Dict{String,Any}("cases" => Dict{String,Any}())), "cases", Dict{String,Any}()), rid, Any[])
        any(y -> y isa AbstractDict && strip(string(get(y, "case", ""))) == strip(string(x["case"])), lst) && error("$fn: $(x["case"]) is already in the wire for $rid")
        push!(lst, Dict{String,Any}(x))
    end
end
# 20 Dec 2026 (merge p100, lane jl-merge-p100): the wire files of lanes jl-p100-a (J1, J2) and jl-p100-ruled (owner rulings B2a, B2b, Q10 of 20 Dec 2026), the removals are read here, before the
# removals of 16 Dec 2026 (whose count checks must see the wire after the reruns), the additions after the removals of merge E. The pinned wires are never edited. The build STOPS if a file is not readable, if a file holds anything but its closed list, if an entry lacks its fields or
# an evidence file, if a removed case is still listed as unmatched by its record or has no row "fail then match" in its evidence table, if an added case is already wired, if an added case is not
# listed as unmatched by its record, or if an R1 entry's ratio table does not show 20 seeds, a ratio of at least 1 and FOUND.
const P100_TOUCHED = Set{Tuple{String,String}}()
let
    # (1) removals: stale entries whose case matches R in the rerun of 20 Dec 2026 (records under records/p100/rerun); the third and fourth files are this merge's own: rma/MV_long_two (it matched already in the published run and filled the place of the unwired failing case rma/S_ex14_hn in the count) and six entries of records with no unmatched case, found by the set check below
    for (fn, kind, want) in (("setaside_wire_p100_removals.json", :setaside, 17), ("noise_wire_p100_removals.json", :noise, 3), ("setaside_wire_jm_p100_removals.json", :setaside, 5), ("noise_wire_jm_p100_removals.json", :noise, 2))
        f = joinpath(ROOT, fn); isfile(f) || error("$fn: missing (merge p100)")
        J = try JSON.parsefile(f) catch err; error("$fn: cannot be read: $(sprint(showerror, err))") end
        haskey(J, "removals") || error("$fn: no \"removals\" key")
        n = 0
        for (name, w) in J["removals"]
            haskey(w, "reason") && !isempty(strip(string(w["reason"]))) || error("$fn: the entry for $name has no reason")
            kind == :noise && !(haskey(w, "summary_note") && !isempty(strip(string(w["summary_note"])))) && error("$fn: the entry for $name has no summary_note")
            ef = get(w, "evidence", []); (!isempty(ef) && all(e -> isfile(joinpath(ROOT, string(e))), ef)) || error("$fn: the entry for $name has no evidence file that exists")
            rows = Set{Tuple{String,String,String}}()
            for e in ef
                endswith(string(e), ".tsv") || continue
                for line in eachline(joinpath(ROOT, string(e)))
                    (!isempty(line) && !startswith(line, "#") && !startswith(line, "name\t")) || continue
                    g = split(line, '\t'); length(g) >= 7 && g[4] == "fail" && g[6] == "match" && push!(rows, (g[1], g[2], g[3]))
                end
            end
            kind == :noise && !haskey(NOISE_WIRE, name) && error("$fn: $name is not in the noise wire")
            for (rid, cs) in w["cases"]
                lst = kind == :noise ? get(NOISE_WIRE[name]["cases"], rid, nothing) : get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, nothing)
                lst === nothing && error("$fn: no wire entries for $name / $rid")
                j = findfirst(e -> e.id == rid, FRESH_ALL); j === nothing && error("$fn: record $rid is not a fresh record")
                for c in cs
                    (name, rid, string(c)) in rows || error("$fn: the evidence table has no row 'fail then match' for $name / $rid / $c")
                    i = kind == :noise ? findfirst(x -> string(x) == c, lst) : findfirst(x -> x isa AbstractDict && strip(string(get(x, "case", ""))) == c, lst)
                    i === nothing && error("$fn: $c is not in the wire for $name / $rid")
                    _e_listed(last(split(string(c), "::")), FRESH_ALL[j].gaps) && error("$fn: record $rid still lists $c as unmatched; refusing to retire")
                    deleteat!(lst, i); n += 1
                end
                push!(P100_TOUCHED, (name, rid))
            end
            kind == :noise && (NOISE_WIRE[name]["summary"] = string(NOISE_WIRE[name]["summary"]) * " " * string(w["summary_note"]))
        end
        n == want || error("$fn: $n removals read, $want expected (closed list)")
    end
end
# 20 Dec 2026 (merge p100): a noise summary is printed for the first time once its name is Measured (Rma: "Metafor.jl a26e4d0"); the site check wants a Julia commit marked "local commit".
# noise_wire.json is pinned, so the printed summary is reworded here.
for (_, w) in NOISE_WIRE
    w isa AbstractDict && haskey(w, "summary") && (w["summary"] = replace(string(w["summary"]), r"Metafor\.jl ([0-9a-f]{7})\b" => s"local commit \1"))
end
# 16 Dec 2026 (merge C, owner decision of 16 Dec 2026): setaside_wire_removals_glmm_16dec.json drops pinned set-aside entries whose case matches R in the rerun of its record (rma_glmm lane L2); the wire is never edited.
# The build STOPS if a removal names a case that is not in the wire at that point, if an entry has no reason or no evidence file, if the record is not a fresh record, or if, after the removals, the entries left for
# a name and record (set-aside and R noise, distinct case ids) are not exactly as many as the record's unmatched cases (so a case that still fails can not be dropped by mistake).
# 17 Dec 2026 (lane jl-jg2-16dec): the same block reads a second removals file, setaside_wire_removals_jg2_17dec.json (cases that match R in the rerun of the records on the merged tree; same stops, same owner ruling of 16 Dec 2026).
for f in (joinpath(ROOT, "setaside_wire_removals_glmm_16dec.json"), joinpath(ROOT, "setaside_wire_removals_jg2_17dec.json"))
    if isfile(f)
        for (name, w) in JSON.parsefile(f)["removals"]
            haskey(w, "reason") && !isempty(strip(string(w["reason"]))) || error("$(basename(f)): the entry for $name has no reason")
            ef = get(w, "evidence", []); (!isempty(ef) && all(e -> isfile(joinpath(ROOT, string(e))), ef)) || error("$(basename(f)): the entry for $name has no evidence file that exists")
            for (rid, cs) in w["cases"]
                lst = get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, nothing)
                lst === nothing && error("$(basename(f)): no wire entries for $name / $rid")
                for c in cs
                    i = findfirst(x -> x isa AbstractDict && strip(string(get(x, "case", ""))) == c, lst)
                    i === nothing && error("$(basename(f)): $c is not in the wire for $name / $rid")
                    deleteat!(lst, i)
                end
                j = findfirst(e -> e.id == rid, FRESH_ALL); j === nothing && error("$(basename(f)): record $rid is not a fresh record")
                cnt, pas = ev_counts(FRESH_ALL[j])
                nzl = (nw = get(NOISE_WIRE, name, nothing); nw === nothing ? [] : get(nw["cases"], rid, []))
                nleft = length(unique(vcat(String[strip(string(x["case"])) for x in lst if x isa AbstractDict], String[string(x) for x in nzl])))
                (cnt !== nothing && pas !== nothing && nleft == cnt - pas) || error("$(basename(f)): after the removals $name / $rid keeps $nleft wire entries but the record has $(cnt === nothing || pas === nothing ? "unknown" : string(cnt - pas)) unmatched cases; refusing")
            end
        end
    end
end
# 17 Dec 2026 (merge D): setaside_wire_removals_17dec.json drops the pinned set-aside entry of update / update_rma for update/G_bcg_UMFS-formula_ablat, which matches R since the source change of this merge (same housekeeping as
# the removals of 16 Dec 2026). The build STOPS if the file is unreadable, if an entry has no reason or no evidence file that exists, if the evidence table has no row "fail then match" for a removed case, if a removed case is not in the wire,
# if the record is not a fresh record. The count check (entries left = the record's unmatched cases) is made once for both removals of this merge, at the end of the noise removals just below.
let f = joinpath(ROOT, "setaside_wire_removals_17dec.json")
    if isfile(f)
        J = try JSON.parsefile(f) catch err; error("setaside_wire_removals_17dec.json: cannot be read: $(sprint(showerror, err))") end
        haskey(J, "removals") || error("setaside_wire_removals_17dec.json: no \"removals\" key")
        for (name, w) in J["removals"]
            haskey(w, "reason") && !isempty(strip(string(w["reason"]))) || error("setaside_wire_removals_17dec.json: the entry for $name has no reason")
            ef = get(w, "evidence", []); (!isempty(ef) && all(e -> isfile(joinpath(ROOT, string(e))), ef)) || error("setaside_wire_removals_17dec.json: the entry for $name has no evidence file that exists")
            rows = Set{Tuple{String,String,String}}()
            for e in ef, line in eachline(joinpath(ROOT, string(e)))
                (endswith(string(e), ".tsv") && !isempty(line) && !startswith(line, "#") && !startswith(line, "name\t")) || continue
                g = split(line, '\t'); length(g) >= 7 && g[4] == "fail" && g[6] == "match" && push!(rows, (g[1], g[2], g[3]))
            end
            for (rid, cs) in w["cases"]
                lst = get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, nothing)
                lst === nothing && error("setaside_wire_removals_17dec.json: no wire entries for $name / $rid")
                for c in cs
                    (name, rid, string(c)) in rows || error("setaside_wire_removals_17dec.json: the evidence table has no row 'fail then match' for $name / $rid / $c")
                    i = findfirst(x -> x isa AbstractDict && strip(string(get(x, "case", ""))) == c, lst)
                    i === nothing && error("setaside_wire_removals_17dec.json: $c is not in the wire for $name / $rid")
                    deleteat!(lst, i)
                end
                j = findfirst(e -> e.id == rid, FRESH_ALL); j === nothing && error("setaside_wire_removals_17dec.json: record $rid is not a fresh record")
            end
        end
    end
end
# 17 Dec 2026 (merge D, owner ruling of 17 Dec 2026): noise_wire_removals_17dec.json drops entries of the pinned noise_wire.json for cases that match R in the rerun of their record (the pinned file is never edited).
# The build STOPS if the file is unreadable, if an entry has no reason, no summary_note or no evidence file that exists, if a removed case is not in the noise wire for that name and record, if the evidence table (stale-noise-cases.tsv)
# has no row "fail then match" for a removed case, if the record is not a fresh record, or if, after the removals, the noise and set-aside entries left for the name and record are not exactly the record's unmatched cases.
let f = joinpath(ROOT, "noise_wire_removals_17dec.json")
    if isfile(f)
        J = try JSON.parsefile(f) catch err; error("noise_wire_removals_17dec.json: cannot be read: $(sprint(showerror, err))") end
        haskey(J, "removals") || error("noise_wire_removals_17dec.json: no \"removals\" key")
        for (name, w) in J["removals"]
            haskey(w, "reason") && !isempty(strip(string(w["reason"]))) || error("noise_wire_removals_17dec.json: the entry for $name has no reason")
            haskey(w, "summary_note") && !isempty(strip(string(w["summary_note"]))) || error("noise_wire_removals_17dec.json: the entry for $name has no summary_note")
            ef = get(w, "evidence", []); (!isempty(ef) && all(e -> isfile(joinpath(ROOT, string(e))), ef)) || error("noise_wire_removals_17dec.json: the entry for $name has no evidence file that exists")
            rows = Set{Tuple{String,String,String}}()
            for e in ef, line in eachline(joinpath(ROOT, string(e)))
                (endswith(string(e), ".tsv") && !isempty(line) && !startswith(line, "#") && !startswith(line, "name\t")) || continue
                g = split(line, '\t'); length(g) >= 7 && g[4] == "fail" && g[6] == "match" && push!(rows, (g[1], g[2], g[3]))
            end
            haskey(NOISE_WIRE, name) || error("noise_wire_removals_17dec.json: $name is not in the noise wire")
            for (rid, cs) in w["cases"]
                lst = get(NOISE_WIRE[name]["cases"], rid, nothing)
                lst === nothing && error("noise_wire_removals_17dec.json: no noise entries for $name / $rid")
                for c in cs
                    (name, rid, string(c)) in rows || error("noise_wire_removals_17dec.json: the evidence table has no row 'fail then match' for $name / $rid / $c")
                    i = findfirst(x -> string(x) == c, lst)
                    i === nothing && error("noise_wire_removals_17dec.json: $c is not in the noise wire for $name / $rid")
                    deleteat!(lst, i)
                end
                j = findfirst(e -> e.id == rid, FRESH_ALL); j === nothing && error("noise_wire_removals_17dec.json: record $rid is not a fresh record")
                cnt, pas = ev_counts(FRESH_ALL[j])
                nleft = length(unique(vcat(String[string(x) for x in lst], String[strip(string(x["case"])) for x in get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, []) if x isa AbstractDict])))
                (cnt !== nothing && pas !== nothing && nleft == cnt - pas) || error("noise_wire_removals_17dec.json: after the removals $name / $rid keeps $nleft wire entries but the record has $(cnt === nothing || pas === nothing ? "unknown" : string(cnt - pas)) unmatched cases; refusing")
            end
            NOISE_WIRE[name]["summary"] = string(NOISE_WIRE[name]["summary"]) * " " * string(w["summary_note"])
        end
    end
end
# 19 Dec 2026 (merge E): the count check of the removals of this merge, after every removals file was read: for each name and record touched, the entries left (set-aside and R noise, distinct case ids)
# must not be more than the record's unmatched cases (fewer is possible: an unmatched case that was never wired; the name then stays Partly).
for (name, rid) in E_REMOVED
    j = findfirst(e -> e.id == rid, FRESH_ALL); cnt, pas = ev_counts(FRESH_ALL[j])
    sa = String[strip(string(x["case"])) for x in get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, []) if x isa AbstractDict]
    nz = (nw = get(NOISE_WIRE, name, nothing); nw === nothing ? String[] : String[string(x) for x in get(nw["cases"], rid, [])])
    nleft = length(unique(vcat(sa, nz)))
    (cnt !== nothing && pas !== nothing && nleft <= cnt - pas) || error("removals of merge E: after the removals $name / $rid keeps $nleft wire entries but the record has $(cnt === nothing || pas === nothing ? "unknown" : string(cnt - pas)) unmatched cases; refusing")
end
# 20 Dec 2026 (merge p100): the additions of lanes jl-p100-a and jl-p100-ruled (owner rulings B2a, B2b, Q10 of 20 Dec 2026); the removals of this merge are read earlier, before the removals of 16 Dec 2026 (their count checks see the record after the reruns).
let
    # (2) additions, each file a closed list of (name, record, case) under the rules given
    for (fn, want, rules) in (("setaside_wire_p100_confint.json", [("confint", "argsweep_confint_fresh", "confint.rma.uni.selmodel::delta")], ("R1",)),
                              ("setaside_wire_ruled_b2_20dec.json", [("Rma", "Rma_fresh", "rma/GL_niel_cmel"), ("Rma", "Rma_fresh", "rma/GL_tzero_cmel"), ("SummaryGlmm", "SummaryGlmm_fresh", "summary/GL_niel_cmel"), ("SummaryGlmm", "SummaryGlmm_fresh", "summary/GL_tzero_cmel")], ("R2",)),
                              ("setaside_wire_ruled_cmel_summaryglmm_20dec.json", [("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/predict"), ("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/print"), ("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/summary"), ("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/vcov")], ("R2", "R4")),
                              ("setaside_wire_ruled_q10_20dec.json", [("robust", "robust_fresh", "M_assmod/CS/vcov=CR3")], ("R1",)))
        f = joinpath(ROOT, fn); isfile(f) || error("$fn: missing (merge p100)")
        J = try JSON.parsefile(f) catch err; error("$fn: cannot be read: $(sprint(showerror, err))") end
        ents = [(name, rid, x) for (name, w) in J["additions"] for (rid, xs) in w["cases"] for x in xs]
        (sort([(n, r, strip(string(x["case"]))) for (n, r, x) in ents]) == sort(want) && all(e -> string(e[3]["rule"]) in rules, ents)) || error("$fn: the file is for exactly these entries under rule(s) $(join(rules, ", ")): $want")
        for (name, rid, x) in ents
            all(k -> haskey(x, k) && !isempty(strip(string(x[k]))), ("case", "rule", "evidence", "note")) || error("$fn: an entry lacks case, rule, evidence or note")
            all(e -> isfile(joinpath(ROOT, string(e))), x["evidence"]) || error("$fn: an evidence file of $(x["case"]) does not exist")
            c = strip(string(x["case"]))
            j = findfirst(e -> e.id == rid, FRESH_ALL); j === nothing && error("$fn: record $rid is not a fresh record")
            (_e_listed(c, FRESH_ALL[j].gaps) || _e_listed(last(split(c, "::")), FRESH_ALL[j].gaps)) || error("$fn: record $rid does not list $c as unmatched; refusing to set it aside")
            if x["rule"] == "R1"
                tabs = [string(e) for e in x["evidence"] if endswith(string(e), "r1-ratio-table.tsv")]
                length(tabs) == 1 || error("$fn: $c cites no single r1-ratio-table.tsv")
                nrow = 0
                for line in eachline(joinpath(ROOT, tabs[1]))
                    g = split(line, '\t'); (length(g) >= 13 && g[1] == name && g[2] == rid && g[3] == c) || continue
                    (length(split(g[12], ';')) == 20 && something(tryparse(Float64, g[9]), 0.0) >= 1.0 && startswith(g[13], "FOUND")) || error("$fn: the ratio table does not show R1 for $c element $(g[4]) (20 seeds, largest R move / gap at least 1)")
                    nrow += 1
                end
                nrow > 0 || error("$fn: the ratio table has no row for $c")
            end
            lst = get!(get!(get!(SETASIDE_WIRE, name, Dict{String,Any}("cases" => Dict{String,Any}())), "cases", Dict{String,Any}()), rid, Any[])
            any(y -> y isa AbstractDict && strip(string(get(y, "case", ""))) == c, lst) && error("$fn: $c is already in the wire for $rid")
            nz = (nw = get(NOISE_WIRE, name, nothing); nw === nothing ? String[] : String[string(y) for y in get(nw["cases"], rid, [])])
            c in nz && error("$fn: $c is already in the noise wire for $name / $rid")
            y = Dict{String,Any}(x)
            # the note gives the value of the current Julia code; the record on the page holds the value of its own (earlier) run, so the integrator adds one sentence (the wire file is not edited)
            fn == "setaside_wire_p100_confint.json" && (y["note"] = string(y["note"]) * " The argument-sweep record shown on this page was measured on an earlier tree, where Julia returned NaN for this limit (R's own value is NA in seed 5); the entry rests on R's movement, which holds for either value.")
            push!(lst, y); push!(P100_TOUCHED, (name, rid))
        end
    end
end
# 20 Dec 2026 (merge p100): the wire entries of a name and record are compared as SETS with the cases the record lists as unmatched, not only counted (the count alone let a stale entry fill
# the place of an unwired failing case). For every name and record that this merge touched, and for every record read from records/p100 (the reruns of 20 Dec 2026), each wired case (set-aside
# or R noise) must be listed as unmatched in the record's gap text, and there must not be more distinct entries than unmatched cases. The build STOPS otherwise. For every other wired name and
# record the same comparison is written to wire-set-check.tsv in the build folder (a report only; entries there were measured on earlier records and are not judged by this merge).
const P100_RECORD_IDS = Set{String}()   # the records read from records/p100
# a wired case counts as unmatched if the record's gap text names it (as written, after "::", or in the argument-sweep spelling "function/argument" with (base) written as object),
# or if a result file of the reruns of 20 Dec 2026 (records/p100/rerun) has it, alone or after "<record>::", with pass false
const P100_FAILS = let s = Set{String}()
    for (r, _, fs) in walkdir(joinpath(ROOT, "records", "p100", "rerun")), f in fs
        (startswith(f, "results-") && endswith(f, ".json")) || continue
        C = get(JSON.parsefile(joinpath(r, f)), "cases", Dict())
        C isa AbstractDict || continue
        for (k, v) in C
            v isa AbstractDict && get(v, "pass", get(v, "passed", true)) == false && (push!(s, string(k)); occursin("::", string(k)) && push!(s, last(split(string(k), "::"))))
        end
    end
    s
end
_p100_unmatched(c, gaps) = _e_listed(c, gaps) || _e_listed(last(split(c, "::")), gaps) || _e_listed(replace(replace(c, "::(base)" => "/object"), "::" => "/"), gaps) || c in P100_FAILS
let
    for (id, p) in FRESH_SOURCE_FILE
        occursin(joinpath("records", "p100"), p) && push!(P100_RECORD_IDS, id)
    end
    rows = String[]; bad = String[]
    names = union(Set(keys(SETASIDE_WIRE)), Set(keys(NOISE_WIRE)))
    for name in sort(collect(names))
        rids = union(Set(keys(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()))), Set(keys(get(get(NOISE_WIRE, name, Dict()), "cases", Dict()))))
        for rid in sort(collect(rids))
            sa = String[strip(string(x["case"])) for x in get(get(get(SETASIDE_WIRE, name, Dict()), "cases", Dict()), rid, []) if x isa AbstractDict]
            nz = (nw = get(NOISE_WIRE, name, nothing); nw === nothing ? String[] : String[string(x) for x in get(nw["cases"], rid, [])])
            ids = unique(vcat(sa, nz)); isempty(ids) && continue
            j = findfirst(e -> e.id == rid, FRESH_ALL); j === nothing && continue      # an entry of an old (not fresh) record: not judged here
            cnt, pas = ev_counts(FRESH_ALL[j]); un = (cnt === nothing || pas === nothing) ? -1 : cnt - pas
            unl = [c for c in ids if !_p100_unmatched(c, FRESH_ALL[j].gaps)]
            judged = (name, rid) in P100_TOUCHED || rid in P100_RECORD_IDS
            push!(rows, join((name, rid, string(un), string(length(ids)), join(ids, ";"), join(unl, ";"), judged ? "judged" : "report"), '\t'))
            judged || continue
            isempty(unl) || push!(bad, "$name / $rid: wired case(s) $(join(unl, ", ")) not listed as unmatched by the record")
            un >= 0 && length(ids) > un && push!(bad, "$name / $rid: $(length(ids)) wire entries but $un unmatched cases")
        end
    end
    mkpath(BUILDDIR)
    open(joinpath(BUILDDIR, "wire-set-check.tsv"), "w") do io
        println(io, "name\trecord\tunmatched\twired\twired cases\twired cases not listed as unmatched\tstatus")
        foreach(r -> println(io, r), rows)
    end
    isempty(bad) || error("wire set check (merge p100): " * join(bad, "; "))
end
# 20 Dec 2026 (merge p100, owner ruling B1): comparison_identical_inputs_ruled_b1_20dec.json names two older cases (selmodel_fresh / S_negexppow/confint for selmodel and RmaUniSelmodel;
# profile_fits_fresh / S_halfnorm/profile for profile) that the new comparison with identical inputs (record selmodel_identical_inputs_fresh) would replace for the label. That is NOT a set-aside.
# In this build both older cases match R in the rerun of 20 Dec 2026 (records/p100/rerun/fits), so nothing is replaced: the new record is read as further evidence for the three names (it is
# fully matched, so it cannot weaken a label). The build STOPS if the file is not this closed list, if the new record is missing or not fully matched, if its own per-value record does not show
# every replacing case matched, or if an older case is still unmatched (a replacement would then be needed, and this build has no reader that counts one).
let f = joinpath(ROOT, "comparison_identical_inputs_ruled_b1_20dec.json")
    isfile(f) || error("comparison_identical_inputs_ruled_b1_20dec.json: missing (merge p100)")
    J = JSON.parsefile(f)
    want = [(["RmaUniSelmodel", "selmodel"], "selmodel_fresh", "S_negexppow/confint"), (["profile"], "profile_fits_fresh", "S_halfnorm/profile")]
    sort([(sort(String.(r["names"])), r["record"], r["case"]) for r in J["replacements"]]) == sort(want) || error("comparison_identical_inputs_ruled_b1_20dec.json: closed list violated")
    jn = findfirst(e -> e.id == J["new_record"], FRESH_ALL); jn === nothing && error("ruling B1: record $(J["new_record"]) not read")
    nr = FRESH_ALL[jn]; c, p = ev_counts(nr)
    (c !== nothing && c == p && strip(nr.gaps) == "none") || error("ruling B1: record $(nr.id) is not fully matched")
    rows = JSON.parsefile(joinpath(ROOT, "records", "ruled-p100", "b1-sel-identical-inputs", "record-sel-identical-inputs.json"))["rows"]
    res = JSON.parsefile(joinpath(ROOT, "records", "p100", "rerun", "fits", "results-jl-fits.json"))["cases"]
    for r in J["replacements"]
        for rc in r["replaced_by"]["cases"]
            rr = [x for x in rows if x["case"] == rc]
            (!isempty(rr) && all(x -> x["match"] == true, rr)) || error("ruling B1: case $rc of the new comparison is not matched in its per-value record")
        end
        all(e -> isfile(joinpath(ROOT, string(e))), r["evidence"]) || error("ruling B1: an evidence file of $(r["case"]) does not exist")
        j = findfirst(e -> e.id == r["record"], FRESH_ALL); j === nothing && error("ruling B1: record $(r["record"]) not read")
        listed = _e_listed(r["case"], FRESH_ALL[j].gaps)
        (!listed && get(get(res, r["case"], Dict()), "pass", false) == true) || error("ruling B1: $(r["case"]) is still unmatched in $(r["record"]); a replacement reader is needed and is not built in this merge")
        push!(FRESH_LOG, "ruling B1: $(r["case"]) of $(r["record"]) matches R in the rerun of 20 Dec 2026, so it is not replaced; $(nr.id) is read as further evidence for $(join(r["names"], ", "))")
    end
end
get(ENV, "METAFOR_P100_STOP", "") == "1" && (println("METAFOR_P100_STOP: the wiring of merge p100 was read without a stop; ending here"); exit(0))   # 20 Dec 2026 (merge p100): for the negative controls of the wiring only
# 16 Dec 2026 (L1b): setaside_wire.json itself is never edited (pinned). setaside_evidence_paths.json maps an old evidence path to a byte-identical copy under another name; only the path that is printed changes.
# 16 Dec 2026 (merge C): a second map, setaside_evidence_paths_c.json, is read the same way.
# 19 Dec 2026 (merge E): a third map, setaside_evidence_paths_e.json (permutest.md, printed for the first time now that permutest is Measured), is read the same way.
for f in (joinpath(ROOT, "setaside_evidence_paths.json"), joinpath(ROOT, "setaside_evidence_paths_c.json"), joinpath(ROOT, "setaside_evidence_paths_e.json"), joinpath(ROOT, "setaside_evidence_paths_n.json"), joinpath(ROOT, "setaside_evidence_paths_p100.json"))
    if isfile(f)
        pm = JSON.parsefile(f)["paths"]
        for (_, w) in SETASIDE_WIRE, (_, xs) in get(w, "cases", Dict()), x in (xs isa AbstractVector ? xs : [xs])
            x isa AbstractDict && haskey(x, "evidence") || continue
            e = x["evidence"]
            x["evidence"] = e isa AbstractVector ? Any[get(pm, string(p), p) for p in e] : get(pm, string(e), e)
        end
    end
end
# 20 Dec 2026 (merge G): setaside_evidence_paths_n.json also rewords listed phrases in the PRINTED note of the two jl-n-perm R1 files; the wire files are not edited.
let f = joinpath(ROOT, "setaside_evidence_paths_n.json")
    if isfile(f)
        nm = JSON.parsefile(f)["notes"]
        for (_, w) in SETASIDE_WIRE, (_, xs) in get(w, "cases", Dict()), x in (xs isa AbstractVector ? xs : [xs])
            x isa AbstractDict && haskey(x, "note") && occursin("Measured on 20 Dec 2026 with the current port values", x["note"]) || x isa AbstractDict && get(x, "case", "") in ("plot.permutest.rma.uni::alpha", "plot.permutest.rma.uni::QS") && haskey(x, "note") || continue
            x["note"] = replace(x["note"], (String(a) => String(b) for (a, b) in nm)...)
        end
    end
end
# 20 Dec 2026 (merge p100): setaside_evidence_paths_p100.json rewords listed phrases in the PRINTED note of the entries this merge adds (P100_TOUCHED); the wire files are not edited.
let f = joinpath(ROOT, "setaside_evidence_paths_p100.json")
    nm = JSON.parsefile(f)["notes"]
    for (name, w) in SETASIDE_WIRE, (rid, xs) in get(w, "cases", Dict()), x in (xs isa AbstractVector ? xs : [xs])
        (string(name), string(rid)) in P100_TOUCHED && x isa AbstractDict && haskey(x, "note") || continue
        x["note"] = replace(x["note"], (String(a) => String(b) for (a, b) in nm)...)
    end
end
const SETASIDE_RULES = Dict(   # rule => (plain words, shown in the label and the note; what the evidence file shows)
    "R1" => ("R unstable", "R's own result turns NA, jumps to another optimum, or moves by at least the gap between Julia and R when every non-integer input of the R call is changed by a random relative 1e-12 (seeds 1 to 20; seed 0 reproduces the stored R result), including at a parameter boundary. The evidence file gives R's value for each seed."),
    "R2" => ("R fault, not copied", "R itself stops with an error or misbehaves on this case, and Julia keeps the working behaviour instead of copying the fault. In one case (the ranef() call on a fixed-effect rma.mv fit) R returns NULL and Julia returns nothing as well; the comparison harness stores NULL as an empty list, so there is nothing to compare, and the case is set aside as a harness limit, not as a fault that Julia avoids. The evidence file gives R's output and why it is a fault of R."),
    "R3" => ("printed digit flip", "printed text that differs from R only by flips in the last printed digit, where every number behind the flipped text matches R within the record's tolerance or is shown to be R noise. The evidence file gives R's text and Julia's text side by side, and the numbers behind them."),
    "R4" => ("glmm optimiser end point", "an rma.glmm case where Julia's fit lies inside the spread of R's own lme4 end points across R's own optimiser settings (at least the default, bobyqa with a tight rhoend, Nelder_Mead with a tight tolerance, and nloptwrap), and that spread is larger than the gap between Julia and R. The evidence file gives R's value under each setting, Julia's value and the gap."),
    "R5" => ("deliberate difference", "the port differs from R on purpose and the difference is documented: a closed list of named cases only (Julia does not bundle four datasets that R lists, for source rights; the port names Julia and the Julia port in the text of the reporter where R names R and metafor; update() with evaluate = FALSE returns the call holding the argument values, where R returns a call of the argument names, because a Julia function is handed values and cannot know the names). The evidence file shows both outputs and the reason."),
    "R7" => ("R random numbers cannot be repeated", "a plot case whose call draws random numbers without a seed, so that R's value comes from R's own clock-seeded stream and no input reproduces it. It is shown by: the same call with a seed on both sides agrees with R (largest difference below 1e-9, three seeds), and 100 unseeded runs of R differ from each other by at least the gap while the mean of 100 unseeded runs of Julia lies inside R's range at every compared position. This rule is used for one case only, qqnorm.labelout of the record qqnorm_fresh (owner decision of 16 Dec 2026); the build and the check stop if it is used for any other case. The evidence file shows both sets of runs."))
const SETASIDE_ORDER = ["R1", "R2", "R3", "R4", "R5", "R7"]
const SETASIDE_WIRE_APPLIED = Dict{String,Vector{Tuple{String,Dict{String,Any}}}}()   # name => (record id, entry) for every set-aside case of its wired records
const SETASIDE_WARNED = Set{String}()
setaside_files(x) = (e = get(x, "evidence", nothing); String[string(f) for f in (e isa AbstractVector ? e : e === nothing ? [] : [e]) if !isempty(strip(string(f)))])
# an evidence path as shown on a page: relative to planning/w5, as the noise evidence is (the site's wording check rejects the text "planning/")
setaside_shown(f) = replace(string(f), r"^.*?planning/(?:w5/)?" => "")
# the valid set-aside entries of a name for one record (an invalid entry is a warning and is left out, so the record can not flip)
function setaside_entries(name::AbstractString, rid::AbstractString)
    w = get(SETASIDE_WIRE, name, nothing); w === nothing && return Dict{String,Any}[]
    xs = w isa AbstractDict ? get(get(w, "cases", Dict{String,Any}()), rid, nothing) : nothing
    xs === nothing && return Dict{String,Any}[]
    out = Dict{String,Any}[]
    for x in (xs isa AbstractVector ? xs : [xs])
        if x isa AbstractDict && !isempty(strip(string(get(x, "case", "")))) && haskey(SETASIDE_RULES, string(get(x, "rule", ""))) &&
           !isempty(setaside_files(x)) && !isempty(strip(string(get(x, "note", ""))))
            push!(out, Dict{String,Any}(x))
        else
            key = "$name|$rid|$x"
            key in SETASIDE_WARNED || (push!(SETASIDE_WARNED, key); warn!("setaside_wire.json: an entry for '$name', record '$rid', has no case, evidence or note, or a rule outside R1..R5, and does not count: $x"))
        end
    end
    out
end
# the failing cases of record r that are set aside for this name (R noise from noise_wire.json and the four rules from setaside_wire.json, distinct ids),
# or nothing when they are not exactly the record's unmatched cases or the record is weaker for another reason
function wire_record_ids(name::AbstractString, r::Ev)
    w = get(NOISE_WIRE, name, nothing); sa = setaside_entries(name, r.id)
    w === nothing && isempty(sa) && return nothing
    istr(r) && return nothing
    c, p = ev_counts(r)
    (c === nothing || p === nothing || p >= c) && return nothing
    (has_gaps(r) && !has_failures(r) && !is_limited(r) && has_tolerance(r) && isempty(count_conflict(r))) || return nothing
    nz = w === nothing ? nothing : get(w["cases"], r.id, nothing)
    nz === nothing && isempty(sa) && return nothing
    ids = unique(vcat(String[string(x) for x in something(nz, [])], String[strip(string(x["case"])) for x in sa]))
    length(ids) == c - p || return nothing
    ids
end
# "Measured; N failing cases set aside (reasons)": the label of a name with set-aside cases (N = all its set-aside cases, as in NAME_SETASIDE)
function setaside_wire_label(name::AbstractString)
    N = NAME_SETASIDE[name][1]; sw = SETASIDE_WIRE_APPLIED[name]
    nzof(rid) = (w = get(NOISE_WIRE, name, nothing); w === nothing ? String[] : String[string(x) for x in get(w["cases"], rid, [])])
    only = unique([(rid, strip(string(x["case"]))) for (rid, x) in sw if !(strip(string(x["case"])) in nzof(rid))])
    reasons = vcat(N > length(only) ? ["R noise"] : String[], [SETASIDE_RULES[r][1] for r in SETASIDE_ORDER if any(t -> string(t[2]["rule"]) == r, sw)])
    "Measured; $N failing case$(N == 1 ? "" : "s") set aside ($(join(reasons, ", ")))"
end
# the kind of a record for one name: Partly becomes Measured where the wire covers every unmatched case of the record
function ekind(name::AbstractString, r::Ev)
    k = group_kind(r)
    (k == :gaps && noise_set_aside(r) === nothing && wire_record_ids(name, r) !== nothing) ? :measured : k
end
function ev_kind(name::AbstractString, ev::Ev)
    k = ekind(name, ev)
    name in SCOPE_NAMES && !is_fresh(ev) && (k = weaker(k, :scope))   # not for a fresh record: it measures this function itself
    for s in get(SECOND_OF, name, Ev[]); k = weaker(k, ekind(name, s)); end   # a second fresh record of the same function: the weakest label wins
    haskey(TEXTKIND, name) && (k = weaker(k, TEXTKIND[name] == :none ? :scope : TEXTKIND[name]))
    if k == :measured      # cases set aside as R numerical noise: those of every record that covers the name, added
        sas = [(sa = noise_set_aside(r); sa !== nothing ? sa : (wi = wire_record_ids(name, r); wi === nothing || group_kind(r) != :gaps ? nothing : (length(wi), String[r.id * ": " * x for x in wi]))) for r in vcat(ev, get(SECOND_OF, name, Ev[]))]
        tot = sum((sa === nothing ? 0 : sa[1]) for sa in sas)
        tot > 0 ? (NAME_SETASIDE[name] = (tot, vcat([sa[2] for sa in sas if sa !== nothing]...))) : delete!(NAME_SETASIDE, name)
        wired = [r.id for r in vcat(ev, get(SECOND_OF, name, Ev[])) if noise_set_aside(r) === nothing && group_kind(r) == :gaps && wire_record_ids(name, r) !== nothing]
        isempty(wired) ? delete!(NOISE_WIRE_APPLIED, name) : (NOISE_WIRE_APPLIED[name] = (sum(length(wire_record_ids(name, r)) for r in vcat(ev, get(SECOND_OF, name, Ev[])) if r.id in wired), wired))
        sw = Tuple{String,Dict{String,Any}}[(rid, x) for rid in wired for x in setaside_entries(name, rid)]   # the set-aside cases of the wired records (owner's rules R1..R4)
        isempty(sw) ? delete!(SETASIDE_WIRE_APPLIED, name) : (SETASIDE_WIRE_APPLIED[name] = sw)
    else
        delete!(NOISE_WIRE_APPLIED, name); delete!(SETASIDE_WIRE_APPLIED, name)
    end
    k
end
# the visible note on the page of a wired noise name: one sentence for every name, then the figures of the evidence tables
function noise_wire_note(name::AbstractString)
    haskey(SETASIDE_WIRE_APPLIED, name) && return setaside_wire_note(name)
    w = NOISE_WIRE[name]; K, recs = NOISE_WIRE_APPLIED[name]
    cases = join(["<code>$(esc(r))</code>: " * join(["<code>$(esc(String(x)))</code>" for x in w["cases"][r]], ", ") for r in recs], "; ")
    ev = join(["<code>$(esc(String(x)))</code>" for x in w["evidence"]], ", ")
    "<div class=\"noise-note\" id=\"noise-note\"><p><strong>Measured; $K failing case$(K == 1 ? "" : "s") set aside as R noise</strong> (jitter test, evidence: $ev).</p>" *
    "<p>Test: every non-integer input of the R call was changed by a random relative 1e-12, with 10 to 20 seeds, in live R 5.3-4; a case is set aside only if R's own value moved by at least the recorded gap between Julia and R. Cases set aside: $cases. $(esc(String(w["summary"])))$(haskey(w, "supersedes") ? " " * esc(String(w["supersedes"])) : "")</p>" *
    "<p class=\"small\">The failing cases are listed in the group record above and are not removed from it; the group's own label is unchanged. Printed text, discrete outputs, errors and optimiser-boundary failures that R's own jitter does not reproduce are not set aside by this rule. Rule: Shinichi, 12 December 2026 (\"count R-noise names\"); a name is Measured only if every failing case in every record that covers it is shown to be R noise.</p></div>"
end
# the visible note of a name with cases set aside under the owner's four rules (and possibly R noise as well): every case, its rule in plain words,
# the note text and the evidence file; then each rule used, in plain words. The record is not edited and the group's own label is unchanged.
function setaside_wire_note(name::AbstractString)
    K, recs = NOISE_WIRE_APPLIED[name]; sw = SETASIDE_WIRE_APPLIED[name]
    w = get(NOISE_WIRE, name, nothing)
    nzrecs = w === nothing ? String[] : [r for r in recs if haskey(w["cases"], r)]
    io = IOBuffer()
    print(io, "<div class=\"noise-note setaside-note\" id=\"noise-note\"><p><strong>$(esc(setaside_wire_label(name)))</strong>. Of the failing cases of the record$(length(recs) == 1 ? "" : "s") ",
        join(["<code>$(esc(r))</code>" for r in recs], ", "), ", $K $(K == 1 ? "is" : "are") set aside here, each for the reason given below.</p>")
    if !isempty(nzrecs)
        cases = join(["<code>$(esc(r))</code>: " * join(["<code>$(esc(String(x)))</code>" for x in w["cases"][r]], ", ") for r in nzrecs], "; ")
        ev = join(["<code>$(esc(String(x)))</code>" for x in w["evidence"]], ", ")
        print(io, "<p><strong>R noise</strong> (jitter test, evidence: $ev). Every non-integer input of the R call was changed by a random relative 1e-12, with 10 to 20 seeds, in live R 5.3-4; a case is set aside only if R's own value moved by at least the recorded gap between Julia and R. Cases: $cases. $(esc(String(w["summary"])))$(haskey(w, "supersedes") ? " " * esc(String(w["supersedes"])) : "")</p>")
    end
    print(io, "<p>Set aside under the owner's rules of 12 December 2026:</p><ul class=\"setaside-cases\">")
    for (rid, x) in sw
        r = string(x["rule"])
        print(io, "<li><code>$(esc(rid))</code>: <code>$(esc(strip(string(x["case"]))))</code>: <strong>$(esc(SETASIDE_RULES[r][1]))</strong> (rule $r).$(r == "R2" && strip(string(x["case"])) == "V_fe/ranef" ? " R returns NULL; harness cannot compare." : "") $(esc(strip(string(x["note"])))) Evidence: ",
            join(["<code>$(esc(setaside_shown(f)))</code>" for f in setaside_files(x)], ", "), ".</li>")
    end
    print(io, "</ul><p class=\"small\">What each rule means: ", join(["<strong>$(esc(SETASIDE_RULES[r][1]))</strong> (rule $r): $(esc(SETASIDE_RULES[r][2]))" for r in SETASIDE_ORDER if any(t -> string(t[2]["rule"]) == r, sw)], " "), "</p>")
    print(io, "<p class=\"small\">The failing cases are listed in the group record above and are not removed from it; the group's own label is unchanged. A name is Measured only if every failing case in every record that covers it is set aside, as R noise or under one of these rules; any failing case that fits no rule keeps the name at Partly matches R. Rules: Shinichi, 12 December 2026 (\"count R-noise names\", and the four set-aside rules).</p></div>")
    String(take!(io))
end
# why a function's label differs from its group's label (shown on the function page)
function label_reason(name::AbstractString, ev::Ev)
    gk = group_kind(ev); k = KIND[name]
    k == gk && return ""
    haskey(SETASIDE_WIRE_APPLIED, name) && k == :measured && return "This function's label is higher than its group's because every failing case of every record that covers it is set aside, as R noise or under one of the owner's set-aside rules (see the note below); the group's own label above is unchanged."
    haskey(NOISE_WIRE_APPLIED, name) && k == :measured && return "This function's label is higher than its group's because every failing case of every record that covers it is set aside as R noise (see the note below); the group's own label above is unchanged."
    tk = haskey(TEXTKIND, name) ? (TEXTKIND[name] == :none ? :scope : TEXTKIND[name]) : gk
    if name in SCOPE_NAMES && !is_fresh(ev) && KIND_RANK[:scope] <= KIND_RANK[tk]
        return "This function's label is lower than its group's because " * rule_text(:scope)
    elseif (secw = reduce(weaker, [group_kind(s) for s in get(SECOND_OF, name, Ev[])]; init = gk); secw != gk && KIND_RANK[secw] <= KIND_RANK[tk])
        s = get(SECOND_OF, name, Ev[])[findfirst(s -> group_kind(s) == secw, get(SECOND_OF, name, Ev[]))]
        return "This function's label is lower than its group's because a second fresh record of the same function, <em>$(esc(s.title))</em>, has the label $(esc(STATUS_LABEL[secw])) ($(esc(matched_note(s)))). Where two records speak about one function, the more cautious label is shown (the rule above)."
    elseif haskey(TEXTSRC, name)
        rn, txt = TEXTSRC[name]
        why = Dict(:none => "says this function itself is not verified", :loose => "says it has no figures of its own", :unrec => "says its counts are not reconciled",
                   :gaps => "lists gaps for it", :recorded => "records no tolerance for it", :scope => "says only a group result exists")
        why = get(why, TEXTKIND[name], "gives a more cautious reading")
        return "This function's label is lower than its group's because its entry for R's <code>$(esc(rn))</code> on the <a href=\"../compared-with-r.html\">Compared with R</a> page $why (the extra source described under the rule). The entry records: \"$(esc(_xp_record_display(txt)))\""
    end
    ""
end
# one line for each name labelled No R counterpart: why there is nothing on the R side to compare (derived from the name map, not typed per name)
function norc_reason(e)
    n = e.name
    n == "rcall" && return "It is a Julia-only helper that builds or runs a call from R-style pieces; R has no function of this name."
    cls = nmget(n, "r_class")
    cls !== nothing && return "It is the Julia type for the R class $(cls); R has no function of this name, and the class itself has no values to compare apart from what the functions that return it already show."
    endswith(n, "Error") || n == "NotImplementedInPort" ? "It is an error type of this package; R reports errors as plain messages, so there is no R object of this kind." :
    n in DATA_TYPES ? "It is a container for data in this package (R uses an ordinary data frame, vector, factor, matrix or list for the same thing); there is no R function or output of this name." :
    e.istype ? "It is a result or helper type of this package that only exists on the Julia side; the functions that return it are compared with R under their own names." :
    "It is a Julia-only name; R has no function of this name."
end
const DOC_NOTES = Dict(
    "read_metadat" => "The help text above writes the file name as <code>dat.&lt;name&gt;.csv</code>. In practice the file must be called <code>dat.bcg.csv</code> for the name <code>\"dat.bcg\"</code> or <code>\"bcg\"</code> (the prefix <code>dat.</code> is added once if it is missing; it is not doubled), as in the examples. This was read from the source code, not tested on this site.",
    "qqnorm" => "Called with only a fit, qqnorm uses R's default <code>envelope = true</code>, which Julia does not implement, so the call ends in a not-implemented error. Use <code>qqnorm(fit; envelope = false)</code>.",
    "radial" => "Drawing check of 17 December 2026 (evidence: <code>records/evidence-17dec/jp-17dec/drawing/draw-check-output.txt</code> and <code>draw-results.json</code>): every recorded case of radial() that R draws was drawn with CairoMakie in the current Julia code (42 cases drawn; the 6 cases in which R stops have no figure), the number of panels equals the number of <code>plot()</code> calls R made in every drawn case, and no drawing failed; the stacked fractions and square roots in the axis labels are typeset (the item of 27 November that was listed as open). This is a drawing check of re-drawn figures, not a pixel comparison with R.",
    "plot_infl" => "Drawing check of 17 December 2026 (evidence: <code>records/evidence-17dec/jp-17dec/drawing/draw-check-output.txt</code> and <code>draw-results.json</code>): every recorded case of plot_infl() that R draws was drawn with CairoMakie in the current Julia code (24 cases drawn; the 5 cases in which R stops have no figure), the number of panels equals the number of <code>plot()</code> calls R made in every drawn case, and no drawing failed; the 8-panel layout of the default call is drawn as a 4 by 2 grid with titles, reference lines and limit lines. This is a drawing check of re-drawn figures, not a pixel comparison with R.",
    "labbe" => "Drawing check of 17 December 2026 (evidence: <code>records/evidence-17dec/jp-17dec/drawing/draw-check-output.txt</code> and <code>draw-results.json</code>): every recorded case of labbe() that R draws was drawn with CairoMakie in the current Julia code (49 cases drawn; the 8 cases in which R stops have no figure), the number of panels equals the number of <code>plot()</code> calls R made in every drawn case, and no drawing failed. This is a drawing check of re-drawn figures, not a pixel comparison with R. R's own legend fault, stated exactly: with an <code>lty</code> of length 3 or 4 and <code>legend = TRUE</code>, R builds its legend with an index that is longer than its four legend vectors, so R's legend entries are shifted (for lty of length 3 and ci = pi = FALSE, R lists the confidence-interval entry although ci is FALSE) or a fifth entry is NA. In 8 of the 13 live-R calls of the evidence table (record <code>labbe_lty_fresh</code>) the legend call differs from R's for that reason; the 5 other calls (lty of length 2, or no legend) equal R's. The 8 cases are set aside under rule R2 (owner ruling of 17 December 2026) and are listed on this page; Julia draws the entries that ci and pi ask for and does not copy R's fault.",
    "update" => "<code>update()</code> of an <code>rma.glmm</code> fit that has no moderators, called with a formula, now stops with R's message <code>formula expected</code> (R's <code>update.rma</code> passes the missing <code>mods</code> to <code>update.formula</code> unchecked). The older test file <code>runtests_j31_updfam.jl</code> (test folder) pins Julia's earlier message on that one assertion and now fails on it; it is left untouched, and the new copy <code>runtests_j31_updfam_jf16.jl</code> pins R's message and passes. User ruling of 17 December 2026 (chat): match R here and retire the earlier set-aside entry for this case; this reverses the earlier J31 choice.",
    "update_rma" => "<code>update()</code> of an <code>rma.glmm</code> fit that has no moderators, called with a formula, now stops with R's message <code>formula expected</code> (R's <code>update.rma</code> passes the missing <code>mods</code> to <code>update.formula</code> unchecked). The older test file <code>runtests_j31_updfam.jl</code> (test folder) pins Julia's earlier message on that one assertion and now fails on it; it is left untouched, and the new copy <code>runtests_j31_updfam_jf16.jl</code> pins R's message and passes. User ruling of 17 December 2026 (chat): match R here and retire the earlier set-aside entry for this case; this reverses the earlier J31 choice.",
)
glmm_notimpl() = (m = match(r"(\d+) not implemented", evold("glmm_methods").ev.julia); m === nothing ? "some" : m[1])
escalc_measures_run() = (m = match(r"(\d+) measures", evx("escalc_fresh").ev.rcases); m === nothing ? "some" : "$(m[1]) of 90")
fresh_infl_counts() = join(["$(replace(nm, "_" => ".")) $(evx(id).passes) of $(evx(id).cases)" for (nm, id) in (("hatvalues", "infl_hatvalues_fresh"), ("weights", "infl_weights_fresh"), ("rstandard", "infl_rstandard_fresh"), ("rstudent", "infl_rstudent_fresh"), ("cooks_distance", "infl_cooks_distance_fresh"), ("dfbetas", "infl_dfbetas_fresh"), ("influence", "infl_influence_fresh"), ("leave1out", "infl_leave1out_fresh"), ("cumul", "infl_cumul_fresh"))], "; ") * " cases matched"
selmodel_notported() = (m = match(r"(\d+) not ported", evold("selmodel").ev.gaps); m === nothing ? "some" : m[1])
evx(id) = (ev = evrec(id); (c, p) = ev_counts(ev); (cases = c, passes = p, ev = ev))
evold(id) = (ev = EVIDENCE_OLD[findfirst(e -> e.id == id, EVIDENCE_OLD)]; (c, p) = ev_counts(ev); (cases = c, passes = p, ev = ev))   # the old record, whatever replaced it
const GROUP_CAUTION = Dict(
    "rma_uni" => "Of the $(evx("rma_uni").cases) R cases, $(evx("rma_uni").passes) matched, so $(evx("rma_uni").cases - evx("rma_uni").passes) are unmatched. The gaps listed name several causes (a flat likelihood, measure GEN, and options that were not yet translated when the record was made: the identity link, optbeta, randhet and GENQM, which exist now) but do not say how many of the unmatched cases each one covers.",
    "profile_ls" => "Only $(evx("profile_ls").passes) of the $(evx("profile_ls").cases) cases matched. Julia's best fit is much worse than R's at extreme settings of the scale coefficient (see the gap text), so do not rely on this function; see Limitations.",
    "permutest_ls" => "Only $(evx("permutest_ls").passes) of the $(evx("permutest_ls").cases) cases matched, and the gap text gives how far the permutation p-values are off in the others; see Limitations.",
    "llplot" => "llplot with odds ratios differed from R by 1.3e-10 (relative) in the older record and by 1.3e-12 in a fresh independent check. The records give no tolerance for the plot comparisons, so it cannot be said whether this case is counted among the matched cases. 'Matched' here therefore does not mean every case was within any stated tolerance. The record also lists some R cases as R errors and does not say whether reproducing an R error counts as a match.",
    "funnel" => "funnel for a multilevel model (funnel.mv) matches R only when R's sigma2 (not the REML optimum) is held fixed. With a free fit the difference is 2.5e-8. The records give no tolerance for the plot comparisons.",
    "forest" => "forest.mods2 differs from R by 3.7e-11 (absolute) because R's own fit is ill-conditioned, and it is the one case counted as unmatched ($(evx("forest").passes) of $(evx("forest").cases) matched) in this record (it passes in the full run of 1 December). The records give no tolerance for the plot comparisons, so it is not clear why a difference this small counts as unmatched. Drawing a forest plot also needs the CairoMakie package (see Plots).",
    "qqnorm" => "The record of $(evx("qqnorm").passes) of $(evx("qqnorm").cases) matches is older than the envelope: in the 1 December ledger the default call (envelope=true, as in R) draws the envelope with R's random-number generator and smoother and equals R on 6 fresh cases (seeds 901 to 905, checked on an Apple-silicon Mac). On Linux R's own random normal and smoother differ in the last bits, so an envelope there can differ from R's at about 1e-8.",
    "plot_rma" => "qqplot=true is not implemented in Julia, although the record lists no unmatched case. Also, the records disagree on whether the multi-panel renderer is ready (see Plots).",
            "gosh" => "The records disagree on whether the multi-panel renderer is ready (see Plots). The random-subset option is implemented since this record (8 fresh random-subset runs equal R, the ledger of 1 December), and gosh is an exported function; the match recorded here was made through an internal helper of the earlier version.",
    "glmm" => "The Julia record gives its gaps in percent (0.4 to 3.7%, one case 21%). Julia's match counts have no recorded tolerance, so 'match' here may use a looser rule than 1e-4; the record does not say. A second record of the same R cases, with gap sizes written as fractions of R's value, is on the three-way comparison page (section 9).",
    "plot_profile" => "The recorded cases ($(evx("plot_profile").cases)) compare the data and shapes of the plot with R (the plot is re-drawn, not a pixel copy). They do not by themselves verify the profile computation behind it. The profile computation is recorded as matching R under profile.rma.uni and profile.rma.mv ($(evx("profile").passes) of $(evx("profile").cases) cases), but that record does not say these cases are the ones used for the plot. So the profile computation for plot.profile is not separately verified.",
    "selmodel" => "The number $(selmodel_notported()) in the gap text counts R test cases, not optimisers: $(evx("selmodel").cases) R cases were recorded and $(evx("selmodel").passes) matched, so $(evx("selmodel").cases - evx("selmodel").passes) did not. The record names three optimisers (Nelder-Mead, nlminb and stepcon) for these cases and does not say which case needs which. Since then Nelder-Mead and nlminb are available and stepcon is fitted (a translation of Rsolnp); in the 1 December ledger 210 of the $(evx("selmodel").cases) cases match and the 2 that do not are stale stepcon cases, because the old oracle was made without Rsolnp (a second person compared stepcon with new R runs, see the Limitations page). The Base functions page lists a Julia translation of R's general Nelder-Mead routine (optim); that row is about the routine that rma.mv can use, not about selmodel, so the two statements refer to different things.",
    "print" => (m = match(r"(\d+) exact, (\d+) ls within (\S+?)\)", evx("print").ev.julia); m === nothing ? "" :
        "The record gives two kinds of match: $(m[1]) texts exact and $(m[2]) location-scale (ls) texts within $(m[3]). The Tolerance column shows the looser value, $(m[3]), which covers all the matched texts; the exact ones are also within it."),
    "profile" => "These $(evx("profile").cases) cases cover the profile computation. The plot made from a profile (plot.profile) is a separate record of $(evx("plot_profile").cases) cases; see that entry.",
)
# One story for fitstats and its siblings (logLik, deviance, AIC, BIC, nobs, df_residual): the same three facts on every page.
const FITSTATS_FAMILY = ["fitstats", "logLik", "deviance", "AIC", "BIC", "nobs", "df_residual", "fitted"]
const R50_FITSTATS = "R 5.3-4 cross-check, simulated data: a separate check against R metafor 5.3-4 on simulated data (a re-run of an earlier check against 5.0-1; the R results of the two versions are identical) ran the fit-statistics checks; 80 of 83 passed in Julia. The 3 failures are df_residual for rma.mv fits (2 checks; the rma.mv result lacks a field it needs) and one fitted value of an rma.mv ML fit (2.9e-8 relative, kept as a failure). The df_residual failure is fixed since this check (JLFIX14; df_residual of rma.mv fits equals R's on 6 fresh fits, second-person check). The cross-check does not say which of these functions each passing check covers, and it does not change the label, which comes from the recorded test groups."
function fitstats_story(n)
    ex = n in ("logLik", "AIC") ? "$n was compared with R metafor 5.3-4 at full precision in one worked example only (Examples: pooling the BCG trials, one rma.uni REML fit)." :
         n in ("BIC", "deviance") ? "$n is printed in the summary text of one worked example (Examples: pooling the BCG trials), but that example records no comparison row for it." :
         n == "fitstats" ? "fitstats itself is not called in the worked examples. Of the fit statistics, logLik and AIC were compared with R metafor 5.3-4 at full precision in one worked example only (Examples: pooling the BCG trials); BIC and deviance are printed there but not compared." :
         "$n is not used in the worked examples."
    ex * " In the recorded test reports, logLik, deviance, AIC, BIC, nobs, df_residual and fitted are group members that are not itemised. " * R50_FITSTATS
end
const NAME_CAUTION = Dict(
    "vif" => "The only gap recorded for this group is the vif reestimate=TRUE cases on rma.mv. They belong to vif itself and are NOT VERIFIED, and no other vif case is itemised, so vif has no verified result of its own. The help text shown above covers only one of its methods (the one for rma.glmm fits).",
    "hatvalues" => "Note for rma.mv: older records disagreed (one listed rma.mv among its 446 cases, another as not done). The 1 December ledger lists hatvalues for rma.mv as Done; reestimate=TRUE needs a looser tolerance (rtol 1e-4, gap 2.7e-5).",
    "ranef" => "For rma.mv fits the older records disagree (one lists ranef among the tested result methods, while the project notes list it as not done). In the 1 December ledger ranef of rma.mv fits equals R on 7 fresh fits (R argument, two-term models, GEN, GDIAG, spatial, gcd; second-person check), except that for GEN fits the layout differs from R's list of data frames.",
    (n => fitstats_story(n) for n in FITSTATS_FAMILY)...,
)
# wording fixes for recorded text (no number is changed)
function rw(s)
    s = string(s)
    s = replace(s, "match R on arm64 only" => "were compared with R on one arm64 machine only (other machines were not measured)")
    s = replace(s, "on the same arm64 machine only" => "on one arm64 machine only (other machines were not measured)")
    s = replace(s, r"ucminf is not (?:ported|implemented)" => "R's ucminf routine is not translated (the rma_mv help says the name is accepted and run through a BFGS substitute, so results can differ from R's)")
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

kind_counts_html() = join(["<strong>$(count(==(k), values(KIND)))</strong> $(esc(STATUS_LABEL[k]))" for k in (:measured, :recorded, :gaps, :trtest, :unrec, :scope, :loose, :none, :norc)], "; ")
# the headline sentence: Measured of the names that have an R counterpart, the No R counterpart names apart (check.jl pins it)
function headline_html()
    nh = count(==(:norc), values(KIND))
    "$(count(==(:measured), values(KIND))) of $(length(KIND) - nh) comparable names are Measured, plus $(nh) Julia helpers with no R counterpart. Set-asides apply and are listed on each function's page."
end
# every tolerance recorded in the rows, computed from the same tol_tokens as the Tolerance column (so the two always agree)
function tolerance_list()
    items = ["<a href=\"#$(esc(ev.id))\"><strong>$(esc(ev.title))</strong></a> ($(esc(join(tol_tokens(ev), "; "))))" for ev in EVIDENCE if has_tolerance(ev)]
    "<span id=\"tol-list\">" * (isempty(items) ? "none" : join(items, "; ")) * "</span>."
end
function case_tolerance_list()
    items = ["<a href=\"#$(esc(ev.id))\"><strong>$(esc(ev.title))</strong></a> ($(esc(join(case_tol_tokens(ev), "; "))))" for ev in EVIDENCE if !isempty(case_tol_tokens(ev))]
    "<span id=\"casetol-list\">" * (isempty(items) ? "none" : join(items, "; ")) * "</span>."
end
const UNBACKED_NOTE = "The causes named in the gap text (for example an optimiser stopping early, an exact Hessian, or Julia being closer to the exact value) are the report's own explanations. This site shows no check of them, so read them as unconfirmed."
unbacked(ev::Ev) = any(p -> occursin(p, ev.gaps), UNBACKED)

function ev_block(ev::Ev, name::AbstractString = "")
    gaps = isempty(ev.gaps) ? "none recorded in the report" : esc(rw(ev.gaps))
    s = """<dl class="ev">
<dt>Group</dt><dd>$(esc(ev.title))</dd>
<dt>R reference cases</dt><dd>$(esc(ev.rcases))</dd>
<dt>Matched by Julia</dt><dd>$(esc(ev.julia))</dd>
<dt>Unmatched, measured gap</dt><dd>$(gaps)</dd>
<dt>Tolerance recorded</dt><dd>$(esc(tol_cell(ev)))</dd>
<dt>Source</dt><dd><code>$(esc(ev.source))</code></dd>
</dl>"""
    cc = count_conflict(ev)
    isempty(cc) || (s *= "\n<p class=\"notice\"><strong>$(esc(NOT_RECONCILED))</strong> $(esc(cc))</p>")
    unbacked(ev) && (s *= "\n<p class=\"notice\">$(esc(UNBACKED_NOTE))</p>")
    isempty(ambig_note(ev)) || (s *= "\n<p class=\"notice\">$(esc(ambig_note(ev)))</p>")
    isempty(case_tol_tokens(ev)) || (s *= "\n<p class=\"note\">The tolerance $(esc(join(case_tol_tokens(ev), "; "))) is written in the gap line, so it applies to the cases named there, not to the whole group.</p>")
    for sec in get(SECOND_OF, name, Ev[])
        sec.id == ev.id && continue
        s *= "\n<p class=\"notice\">A second fresh record covers this function too: $(esc(sec.title)) ($(esc(matched_note(sec))); label $(esc(STATUS_LABEL[group_kind(sec)]))). Its figures are in the note below. The most cautious label of the records is the one shown for this function.</p>"
    end
    isempty(group_caution(ev)) || (s *= "\n<p class=\"notice\">$(esc(group_caution(ev)))</p>")
    haskey(NAME_CAUTION, name) && !(name == "vif" && is_fresh(ev)) && (s *= "\n<p class=\"notice\">$(esc(NAME_CAUTION[name]))</p>")
    if !isempty(ev.note)
        if occursin("InfluenceFamily", ev.note)
            name in INFLUENCE_NAMES && (s *= "\n<p class=\"note\">$(esc(INFLUENCE_NOTE))</p>")
        else
            s *= "\n<p class=\"note\">$(esc(ev.note))</p>"
        end
    end
    s
end

# ---------------------------------------------------------------- cross-version block (data: shared/cross.json, built by shared/build_cross.py)
const CROSS = let f = joinpath(SHARED, "cross.json"); isfile(f) ? JSON.parsefile(f) : nothing; end

# The Julia status words in the shared table's detail line come from an older rule; recompute them from the one policy here.
function jl_group_label(title)
    i = findfirst(e -> e.title == title, EVIDENCE)
    i !== nothing && return klabel(group_kind(EVIDENCE[i]), EVIDENCE[i].id)
    haskey(OLD_TITLE_FRESH, title) || return nothing      # an old group that fresh records replaced: the weakest label among them
    evs = [evrec(id) for id in OLD_TITLE_FRESH[title]]; ks = [group_kind(e) for e in evs]; k = reduce(weaker, ks)
    klabel(k, evs[findfirst(==(k), ks)].id)
end
relabel_detail(detail, jl) = jl === nothing ? string(detail) : replace(string(detail), r"Julia is [^.]*\." => "Julia is $(jl).")

function rec_cells(r)
    r === nothing && return ("(no export)", "", "", "", "")
    (r["status_label"], r["group"], r["rcases"], r["result"], r["gaps"])
end

# A row that pairs a Python data type with a Julia function group: its "Status differs" comes from the pairing, not from the numbers
type_pairing(p) = startswith(string(p["flag_detail"]), "Status differs") && all(n -> isuppercase(first(strip(n))), split(string(p["names"]), ","))
shown_flag(p) = type_pairing(p) ? "TYPE PAIRING" : string(p["flag"])
function cross_table_html()
    io = IOBuffer()
    println(io, "<h2>Python and Julia compared</h2>")
    CROSS === nothing && (println(io, "<p class=\"note\">shared/cross.json is not built yet.</p>"); return String(take!(io)))
    npairs = length(CROSS["pairs"]); nd = count(p -> shown_flag(p) == "DIFFER", CROSS["pairs"]); nt = count(type_pairing, CROSS["pairs"]); nn = count(p -> p["flag"] == "NOT COMPARABLE", CROSS["pairs"]); nsm = count(p -> p["flag"] == "SAME", CROSS["pairs"])
    println(io, "<p>One row per pair of test groups that describe the same R function(s) in the Python and Julia packages. Both are compared with the same R metafor 5.3-4 (pinned commit 0031b3e). Rows are marked DIFFER wherever the two reports give different numbers; nothing is averaged or smoothed. The same table is on the Python site. Pairs: $npairs. Of these, $nd are marked DIFFER, $nn are NOT COMPARABLE (the two reports cannot be compared by number) and $nsm are marked SAME. Another $nt rows are marked TYPE PAIRING: they pair a Python data type (such as Escalc or RmaMv) with a Julia function group, so the two statuses describe different kinds of thing; they are not counted as DIFFER. These counts are computed from the table below.</p>")
    println(io, "<p class=\"notice\"><strong>What DIFFER and SAME mean.</strong> DIFFER means the two reports give different counts or figures. Often the two test suites simply count cases differently (a difference of one or two is of this kind); that alone is not evidence that the two packages return different answers. In the comparison of 3 and 4 December 2026 each package was run against its own newly written set of R calls. The two sets were written separately and have no case in common, so the case counts differ in almost every row; such a row shows two separate results against R, not a difference between the two packages. SAME means only that the two recorded counts are equal. It does not mean the two reports describe the same set of functions, the same tolerance, or the same test environment, and it does not mean the match is good: read the status, the group and the detail line in the same row. Where the two reports divide the functions into different groups, a DIFFER can come from the different groupings alone. Also, a count of R cases that includes cases counted under other groups (as in the utilities row) cannot be compared with a narrower count. $(esc(NOT_RECONCILED)) Every row marked DIFFER or NOT COMPARABLE is marked this way (a TYPE PAIRING row is marked as a pairing instead), and none of these counts is a match count.</p>")
    println(io, "<table class=\"ref\"><thead><tr><th>Python group</th><th>Julia group</th><th>R cases (Py / Jl)</th><th>Matched (Py / Jl)</th><th>Numbers</th></tr></thead><tbody>")
    for p in CROSS["pairs"]
        println(io, "<tr><td>", esc(p["py_group"]), "<br><span class=\"small\">", esc(p["names"]), "</span></td><td>", esc(p["jl_group"]), "</td><td>", esc(p["py_rcases"]), "<br>", esc(p["jl_rcases"]), "</td><td>", esc(p["py_result"]), "<br>", esc(p["jl_result"]), "</td><td><strong>", esc(shown_flag(p)), "</strong><br><span class=\"small\">", esc(relabel_py(relabel_detail(p["flag_detail"], jl_group_label(p["jl_group"])))), "</span>", (type_pairing(p) ? "<br><span class=\"small\">A data type paired with a function group: not a difference in the numbers.</span>" : p["flag"] != "SAME" ? "<br><span class=\"small\"><strong>Counts not reconciled.</strong></span>" : ""), (occursin(r"[1-9]\d* fail", string(p["py_result"])) ? "<br><span class=\"small\">The Python record lists failing assertions; read it before taking SAME as agreement.</span>" : ""), "</td></tr>")
    end
    println(io, "</tbody></table>")
    String(take!(io))
end

# the shared detail line names the Python status in the old wording; show the policy label instead
relabel_py(detail) = replace(string(detail), "Python is NOT VERIFIED against R" => "Python is Not verified", "Python is Measured against R (group result)" => "Python has a group result")

# ---------------------------------------------------------------- "Same function elsewhere" box (data: content-shared/_tools/function-links.json, addresses: site-links.json)
# Every function page (and every R help-topic page) ends with this box: R's own page for the function (Wolfgang Viechtbauer's
# pkgdown site, the CRAN manual, metafor-project.org), and a link to the same function in the Python version. Nothing else on
# the page names the Python version. Links are public addresses, or the local ones with METAFOR_LINKS_MODE=local.
# topics that the CRAN manual (search.r-project.org) does not have (404, checked 2026-12-02): R's own pkgdown page is the link
const NO_CRAN_MANUAL = Set(["cmicalc", "deltamethod", "hettest", "methods.deltamethod", "methods.vcovmat", "pairmat", "predict.matreg", "print.deltamethod", "se"])
function same_elsewhere_html(path::String, name::String, istype::Bool; topic = nothing)
    fl = function_links(); sl = site_links(); pyb = site_base("python", sl)
    names = get(fl["by_page"]["julia"], path, String[])
    li = String[]; notes = Tuple{String,String}[]
    if !isempty(names)
        es = [fl["by_r_name"][n] for n in names]
        for rd in sort(unique([string(e["rd"]) for e in es if e["rd"] !== nothing]))
            e = first(x for x in es if x["rd"] == rd)
            push!(li, "<li>R metafor: <a href=\"$(esc(e["r"]["reference"]))\"><code>$(esc(rd))</code></a> ($(rd in NO_CRAN_MANUAL ? "" : "<a href=\"$(esc(e["r"]["cran_manual"]))\">CRAN manual</a>; ")<a href=\"$(esc(e["r"]["metafor_project"]))\">metafor-project.org</a>)</li>")
        end
        seen = String[]
        for e in es
            o = e["python"]
            (o["path"] === nothing || o["path"] in seen) && continue
            push!(seen, o["path"])
            push!(li, "<li>Python: <a class=\"xport\" href=\"$(esc(pyb * o["path"]))\"><code>$(esc(splitext(basename(o["path"]))[1]))</code></a></li>")
        end
        isempty(seen) && push!(li, "<li>Python: <a class=\"xport\" href=\"$(esc(pyb))reference/index.html\">the reference index of the Python version</a></li>")
        for e in es, x in e["r_issues"]
            # the entry heading of POSSIBLE-R-ISSUES, without its working prefix ("NEW (final audit, ...): ") and working tag at the end (" (core)", " (note, Julia fix round 4)")
            t = replace(string(x["title"]), r"^NEW \([^)]*\):\s*" => "", r"\s*\([^()]*\)\s*$" => "")
            any(n -> n[1] == t, notes) && continue
            push!(notes, (t, x["url"] === nothing ? "" : string(x["url"])))
        end
    else
        rn = something(nmget(name, "r_names"), String[])
        t = topic === nothing ? primary_topic(name) : topic
        if t !== nothing
            push!(li, "<li>R metafor help page: <a href=\"https://wviechtb.github.io/metafor/reference/$(esc(t)).html\"><code>$(esc(t))</code></a> (<a href=\"$(esc(sl["r"]["metafor_project"]))\">metafor-project.org</a>)</li>")
        else
            push!(li, "<li>R metafor has no function of this name$(isempty(rn) ? "" : " (" * esc(join(first(rn, 3), ", ")) * ")"): it is a Julia-side $(istype ? "type" : "helper"). R metafor: <a href=\"$(esc(sl["r"]["metafor_project"]))\">metafor-project.org</a>.</li>")
        end
        push!(li, "<li>Python: <a class=\"xport\" href=\"$(esc(pyb))reference/index.html\">the reference index of the Python version</a></li>")
    end
    out = "<h2 id=\"same-function-elsewhere\">Same function elsewhere</h2><div class=\"same-elsewhere\"><ul>" * join(li) * "</ul>"
    for (t, u) in notes
        out *= "<p class=\"note-on-r\"><strong>Note on R:</strong> " * esc(t) * (isempty(u) ? "" : " (<a href=\"$(esc(u))\">details</a>)") * "</p>"
    end
    out * "</div>"
end

# ---------------------------------------------------------------- function pages
# a type of the package that the translated Value text says the function returns ("An T ...", "<fn> returns an T")
# must be one that the function can return (by inference; skipped where inference says nothing useful)
function value_types_check(fn, t)
    txt = string(something(RD[t]["value"]["summary"], ""))
    f = getfield(M, Symbol(fn))
    rts = filter(r -> r !== Union{}, try Base.return_types(f) catch; Any[] end)
    (isempty(rts) || any(r -> r === Any || r isa Union && Any in Base.uniontypes(r), rts)) && return
    own = get(TOPIC_OWNERS, t, String[])
    claims = vcat((!isempty(own) && own[1] == fn) ? [m.captures[1] for m in eachmatch(r"^\s*An? ([A-Z][A-Za-z0-9]+)\b", txt)] : String[],
                  [m.captures[2] for m in eachmatch(r"\b([A-Za-z_][A-Za-z0-9_]*) returns an? ([A-Z][A-Za-z0-9]+)\b", txt) if m.captures[1] == fn])
    for c in claims
        T = Symbol(c); (isdefined(M, T) && T in names(M)) || continue
        TT = getfield(M, T); TT isa Type || continue
        ok(r) = r <: TT || TT <: r || (r isa Union && any(u -> u <: TT || TT <: u, Base.uniontypes(r)))
        any(ok, rts) || warn!("$fn: the Value text of topic $t says it returns $T, but $fn returns $(join(unique(string.(rts)), ", ")) (inferred)")
    end
end
# first sentence of the docstring's first paragraph, as the one-line summary of a page without an R help topic
function doc_summary(doc)
    doc === nothing && return ""
    m = match(r"<p>(.*?)</p>"s, doc); m === nothing && return ""
    x = strip(replace(m.captures[1], r"\s+" => " "))
    i = findfirst(r"(?<=[a-z0-9)\]])\. ", x)
    x = i === nothing ? x : x[1:first(i)]
    length(replace(x, r"<[^>]+>" => "")) > 240 ? "" : x
end
# ---- pages of exported generic names that have no R help topic of their own (plot, sigma, tail, formula): what the
# function does, in our own words, and where the full help text is. Without this the page is a signature and nothing else.
const STUB_TEXT = Dict(
    "plot" => "<p><code>plot(x)</code> draws the standard picture for the object it is given. For a fitted model from <a href=\"rma_uni.html\"><code>rma_uni</code></a>, <a href=\"rma_mh.html\"><code>rma_mh</code></a> or <a href=\"rma_peto.html\"><code>rma_peto</code></a> this is an overview of four panels (a forest plot, a funnel plot, and two diagnostic plots that depend on whether the model has moderators); the panels and the arguments are described under <a href=\"plot_rma.html\"><code>plot_rma</code></a>. Other objects are passed on to their own plot function, and that page has the help text:</p>" *
        "<ul><li>a multilevel or multivariate fit: <a href=\"plot_rma_mv.html\"><code>plot_rma_mv</code></a>; a fit from <code>rma_glmm</code>: <a href=\"plot_rma_glmm.html\"><code>plot_rma_glmm</code></a> (both tell you that no such plot exists, as R does)</li>" *
        "<li>a selection model: <a href=\"plot_selmodel.html\"><code>plot_selmodel</code></a> (the estimated selection function)</li>" *
        "<li>a cumulative meta-analysis: <a href=\"plot_cumul.html\"><code>plot_cumul</code></a></li>" *
        "<li>influence diagnostics: <a href=\"plot_infl.html\"><code>plot_infl</code></a></li>" *
        "<li>a permutation test: <a href=\"plot_permutest.html\"><code>plot_permutest</code></a></li>" *
        "<li>a GOSH analysis: <a href=\"plot_gosh.html\"><code>plot_gosh</code></a></li>" *
        "<li>simulated variance inflation factors: <a href=\"plot_vif.html\"><code>plot_vif</code></a></li>" *
        "<li>a likelihood profile: <a href=\"plot_profile.html\"><code>plot_profile</code></a></li></ul>" *
        "<p>Drawing needs the plotting package CairoMakie; without it the function returns the numbers that position the plot. The long signature at the top lists the keywords of all of these methods together; which ones apply depends on the object.</p>",
    "sigma" => "<p><code>sigma(x)</code> returns the residual standard deviation of a <a href=\"matreg.html\"><code>matreg</code></a> fit, that is, the square root of the estimated error variance of the regression. It is defined when the fit was made from a correlation or covariance matrix together with a sample size (<code>n</code>); a fit made with a variance-covariance matrix of the correlations (<code>V</code>) has no residual variance and gives no value. With <code>REML=true</code> (the default) the error variance is divided by the residual degrees of freedom, with <code>REML=false</code> by the sample size. The extractor functions for matreg results, with an example, are on the page <a href=\"AIC.html\">methods for matreg results</a>; <a href=\"matreg_sigma.html\"><code>matreg_sigma</code></a> is the same function under its long name.</p>",
    "tail" => "<p><code>tail(x, n)</code> returns the last <code>n</code> rows of a result table (6 when <code>n</code> is not given). It works on the row-wise results that functions such as <a href=\"predict.html\"><code>predict</code></a>, <a href=\"blup.html\"><code>blup</code></a>, <a href=\"leave1out.html\"><code>leave1out</code></a> and <a href=\"rstandard.html\"><code>rstandard</code></a> return. A negative <code>n</code> drops that many rows from the start and keeps the rest. Its counterpart for the first rows is <a href=\"head.html\"><code>head</code></a>; the help text and an example for both are on the page of <a href=\"head_list_rma.html\"><code>head_list_rma</code></a>.</p>",
    "formula" => "<p><code>formula(x)</code> returns the model formula stored in a fitted model. For fits from <code>rma_uni</code> and <code>rma_mv</code>, <code>type</code> chooses which one: <code>\"mods\"</code> (the default) gives the moderator formula, <code>\"yi\"</code> the formula that was given as the first argument of the fit, and <code>\"scale\"</code> the scale formula of a location-scale model. When the model was fitted without that kind of formula the result is <code>nothing</code>. For a fit from <code>rma_glmm</code> the moderator formula is returned. The full help text, with R's example, is on the page of <a href=\"formula_rma.html\"><code>formula_rma</code></a>.</p>")
const STUB_ARGS = Dict(
    ("sigma", "x") => "A fit returned by matreg.", ("sigma", "REML") => "Whether the error variance is divided by the residual degrees of freedom (true) or by the sample size (false).",
    ("formula", "x") => "A fitted model.", ("formula", "type") => "Which formula to return: \"mods\", \"yi\" or \"scale\".",
    ("tail", "x") => "A row-wise result table.", ("tail", "n") => "Number of rows to keep (default 6); a negative value drops that many rows from the start.",
    ("plot", "x") => "The object to plot: a fitted model or one of the result objects listed above.")
# ---- a page is named after a Julia function, but carries one R help topic only. The same function also works on
# other kinds of objects, and R documents those on other help topics: the page says so at the top, with links.
const OTHER_OBJECTS = Dict(
    "coef" => [("results of matreg", "methods.matreg"), ("results of deltamethod", "methods.deltamethod"), ("permutation tests", "coef.permutest.rma.uni")],
    "vcov" => [("results of matreg", "methods.matreg"), ("results of deltamethod", "methods.deltamethod")],
    "confint" => [("results of matreg", "methods.matreg"), ("tables of confidence intervals as data frames", "methods.confint.rma")],
    "predict" => [("results of matreg", "predict.matreg")],
    "logLik" => [("results of matreg", "methods.matreg")],
    "AIC" => [("fitted meta-analysis models (rma fits)", "fitstats")], "BIC" => [("fitted meta-analysis models (rma fits)", "fitstats")],
    "cooks_distance" => [("multilevel and multivariate fits (rma_mv)", "influence.rma.mv")],
    "dfbetas" => [("multilevel and multivariate fits (rma_mv)", "influence.rma.mv")],
    "hatvalues" => [("multilevel and multivariate fits (rma_mv)", "influence.rma.mv")],
    "rstandard" => [("multilevel and multivariate fits (rma_mv)", "influence.rma.mv")],
    "forest" => [("an overview of the forest functions", "forest"), ("plain estimates and variances", "forest.default"), ("cumulative meta-analyses", "forest.cumul.rma")],
    "as_data_frame_list_confint" => [("the confidence intervals themselves", "confint.rma")],
    "anova_list" => [("how these tables are printed", "print.anova.rma")])
function other_objects_box(name, t)
    xs = Tuple{String,String}[(l, s) for (l, s) in get(OTHER_OBJECTS, name, Tuple{String,String}[]) if haskey(RD, s) && s != t]
    for s in get(SECONDARY_OF, name, String[]); (s == t || any(x -> x[2] == s, xs)) || push!(xs, (lowercasefirst(string(RD[s]["title"])), s)); end
    isempty(xs) && return ""
    "<p class=\"notice other-objects\">This page is the help text for <code>$(esc(name))</code> as R describes it on its help page <code>$(esc(t))</code>. For other kinds of objects the help text is on another page: " *
        join(["$(esc(l)): <a href=\"$(topic_file(s))\"><code>$(esc(s))</code></a>" for (l, s) in xs], "; ") * ".</p>"
end
# reference page -> its page in the Plots gallery
const PLOT_GALLERY = Dict("forest" => "forest", "funnel" => "funnel", "radial" => "radial", "labbe" => "labbe", "baujat" => "baujat", "qqnorm" => "qqnorm", "regplot" => "regplot",
    "plot_gosh" => "gosh", "plot_infl" => "influence", "plot_cumul" => "cumul", "plot_profile" => "profile", "plot_rma" => "plotrma")
function function_page!(e::Export, refs, prim, status, ev, section)
    CUR_REF_PAGE[] = "reference/" * fname(e.name, e.istype)
    io = IOBuffer()
    kindlabel = e.istype ? "Type" : "Function"
    t = e.isfun ? primary_topic(e.name) : nothing
    println(io, "<p class=\"crumb\"><a href=\"index.html\">Reference</a> / $(kindlabel)</p>")
    println(io, "<h1><code>", esc(e.name), "</code></h1>")
    haskey(PLOT_GALLERY, e.name) && println(io, "<p class=\"small\">Worked figures drawn with this function, in Julia and in R: <a href=\"../plots/$(PLOT_GALLERY[e.name]).html\">the $(esc(e.name)) page of the Plots gallery</a>.</p>")
    t === nothing || println(io, "<p class=\"small r-link-line\">R's own page for this function: <a href=\"https://wviechtb.github.io/metafor/reference/$(esc(t)).html\">$(esc(t)) on the metafor reference site</a>.</p>")
    # first, as in a Julia manual: the docstring header (name, kind, source link), the Julia signature and a one-line summary
    ul = e.isfun ? usage_lines([e.name]) : String[]
    sigtxt = e.isfun ? join(esc.(ul), "\n") : esc(e.typeinfo)
    summary = t !== nothing ? esc(RD[t]["title"]) : plain(doc_summary(e.doc))
    su = source_url(e.name)
    println(io, raw!("<article class=\"docstring docstring-lead\"><header class=\"docstring-header\"><a class=\"docstring-binding\" id=\"Metafor." * esc(e.name) * "\" href=\"#Metafor." * esc(e.name) * "\"><code>Metafor." * esc(e.name) * "</code></a><span class=\"docstring-category\">" * kindlabel * "</span>" *
        (su === nothing ? "" : publish_build() ? "<span class=\"docstring-source\">" * replace(su, "@@SRCLINK" => "@@SRCTEXT") * "</span>" : "<a class=\"docstring-source\" href=\"" * su * "\" title=\"The definition in the package source on GitHub\">source</a>") * "</header><div class=\"docstring-body\">" *
        (isempty(sigtxt) ? (e.isfun && t === nothing ? "<p>No method signature other than the keyword-only stub was found in the module.</p>" : "") : "<pre class=\"sig\" id=\"julia-methods\">" * sigtxt * "</pre>") *
        (isempty(summary) ? "" : "<p class=\"lead docstring-summary\">" * summary * "</p>") * "</div></article>"))
    # pages with an R help topic: R's sections first, then everything this site adds in one box (Notes for Julia users)
    nb = IOBuffer(); out = t === nothing ? io : nb
    # what a new reader needs comes first (4 Dec 2026; before, pages with an R help topic had it at the end, under Notes for Julia users):
    # the plain-words box and, where one is written, the table of the arguments most people use
    t === nothing && haskey(STUB_TEXT, e.name) && println(io, raw!("<div class=\"plainbox stub-text\">" * STUB_TEXT[e.name] * "</div>"))
    haskey(FUNC_INTRO, e.name) && println(io, "<div class=\"plainbox\"><p><strong>In plain words.</strong> ", FUNC_INTRO[e.name], "</p>", common_args_html(e.name), "</div>")
    t === nothing || print(io, raw!(other_objects_box(e.name, t)))
    if t !== nothing
        # the R help page of this function, in R's order (R text as translated; not passed through the wording filter)
        rn = unique([r.rname for r in refs])
        shown = join(["<code>$(esc(x))</code>" for x in first(rn, 12)], ", ") * (length(rn) > 12 ? " and $(length(rn) - 12) more" : "")
        sec = get(SECONDARY_OF, e.name, String[])
        others = filter(!=(e.name), get(TOPIC_OWNERS, t, String[]))
        println(nb, "<p class=\"small\">R help topic <code>", esc(t), "</code> (R metafor 5.3-4), translated for Julia", isempty(rn) ? "" : "; R name(s): " * shown,
            ". R's own page: <a href=\"https://wviechtb.github.io/metafor/reference/", esc(t), ".html\">wviechtb.github.io/metafor</a> (an outside website, not checked automatically).",
            section in (JULIA_SECTION[1], UNPLACED_SECTION[1], DATA_SECTION[1]) ? "" : " Section: <a href=\"index.html#$(slug(section))\">$(esc(section))</a>.",
            isempty(others) ? "" : " The same help topic also describes " * join(["<a href=\"$(fname(o, false))\"><code>$(esc(o))</code></a>" for o in others], ", ") * ".",
            isempty(sec) ? "" : " This function is also described on R's help topic" * (length(sec) > 1 ? "s " : " ") * join(["<a href=\"$(topic_file(s))\"><code>$(esc(s))</code></a>" for s in sec], ", ") * ".", "</p>")
        value_types_check(e.name, t)
        if t in SHARED_TOPICS
            println(io, "<p>R describes this function on the shared help page <a href=\"$(topic_file(t))#$(esc(e.name))\"><code>$(esc(t))</code></a>, together with the other $(length(get(TOPIC_OWNERS, t, String[])) - 1) functions of the same family. The full help text (value, details, examples) is there.</p>")
            println(io, "<h2>Arguments</h2><p class=\"small\">The arguments of the Julia methods above.</p>", args_table(nothing, [e.name]))
        else
        rs, extra = rd_sections(t, [e.name], ""; julia_sig_shown = !isempty(ul))
        println(io, raw!(rs)); print(nb, raw!(extra))
        end
    else
        if e.isfun
            println(io, "<h2>Arguments</h2><p class=\"small\">The arguments of the Julia methods above. See the help text below for what they mean.</p>", args_table(nothing, [e.name]))
        end
    end
    println(out, t === nothing ? "<h2>Documentation</h2>" : "<h2>Help text in the Julia package</h2>")
    if e.doc === nothing
        println(out, "<p class=\"note\">This name has no built-in help text (docstring) yet.</p>")
    else
        println(out, t === nothing ? "" : "<p class=\"small\">The docstring of the Julia function, which you get with <code>?$(esc(e.name))</code> in Julia.</p>", "<article class=\"docstring\"><header class=\"docstring-header\"><a class=\"docstring-binding\" href=\"#Metafor.", esc(e.name), "\"><code>Metafor.", esc(e.name), "</code></a><span class=\"docstring-category\">", kindlabel, "</span></header><div class=\"docstring-body\">", e.doc, "</div></article>")
    end
    haskey(DOC_NOTES, e.name) && println(out, "<p class=\"note\"><strong>Note.</strong> ", DOC_NOTES[e.name], "</p>")
    if t === nothing
        println(out, "<h2>R metafor</h2>")
        if isempty(refs)
            if e.isfun
                println(out, "<p class=\"note\"><strong>No R help page: this is a Julia-only helper.</strong>", !haskey(NAMEMAP, e.name) ? " The shared name map does not list this name yet." : "", " You rarely call it directly.</p>")
            elseif nmget(e.name, "r_class") !== nothing
                println(out, "<p>Julia type for the R class <code>", esc(nmget(e.name, "r_class")), "</code>. There is no R function of this name.</p>")
            elseif !haskey(NAMEMAP, e.name)
                println(out, "<p>The shared name map does not list this name yet, so its R counterpart is not known to this build.</p>")
            else
                println(out, "<p>No R function of this name. This is a name that exists only on the Julia side (a result container or a helper). You rarely use it directly.</p>")
            end
        else
            rn = unique([r.rname for r in refs])
            shown = join(["<code>$(esc(x))</code>" for x in first(rn, 12)], ", ") * (length(rn) > 12 ? " and $(length(rn) - 12) more" : "")
            println(out, "<p>R name(s): ", shown, ".</p>")
            println(out, "<p>R's own help page for <code>", esc(prim.rd), "</code>: <a href=\"https://wviechtb.github.io/metafor/reference/", esc(prim.rd), ".html\">wviechtb.github.io/metafor</a> (an outside website, not checked automatically).</p>")
            println(out, "<p>pkgdown section: <a href=\"index.html#$(slug(section))\">$(esc(section))</a> (R metafor <code>_pkgdown.yml</code>, pinned commit 0031b3e).</p>")
        end
        println(out, "<p>R metafor is by Wolfgang Viechtbauer, GPL (>= 2). The Julia version translates it and may differ in defaults and options; see Limitations.</p>")
    end
    println(out, "<h2>Compared with R</h2>")
    if status == :measured
        kind = KIND[e.name]; gk = group_kind(ev)
        gtxt(k) = (k == :unrec ? rule_text(k) * " " * NOT_RECONCILED * " The details are below." : rule_text(k)) * (k == :gaps ? " Here: " * join(step2_reasons(ev), "; ") * "." : "")
        why = kind == gk ? "This label follows from the figures of the group below" * esc((kind == :gaps && !isempty(step2_reasons(ev)) ? "; here: " * join(step2_reasons(ev), "; ") : "") * (kind == :unrec ? ". " * NOT_RECONCILED : "")) * ". The labels are explained in the key at the top of the Reference index." :
            "The group's figures below give the group label $(esc(klabel(gk, ev.id))) ($(esc(gtxt(gk)))) $(label_reason(e.name, ev))"
        allm = (cp = ev_counts(ev); cp[1] !== nothing && cp[2] !== nothing && cp[2] >= cp[1])
        lowered = kind != :gaps ? "" : kind != gk ? "; the group's own label is $(klabel(gk, ev.id)), and this function's label is lower for the reason given next" :
            (allm && !isempty(step2_reasons(ev))) ? "; every recorded case matched, and the label comes from: " * join(step2_reasons(ev), "; ") : ""
        println(out, statusbox(kind, "<p><strong>Status: $(nbadge(e.name))</strong>$(kind == :gaps ? " ($(esc(matched_note(ev))) for the group$(esc(lowered)))" : ""). $why (<a href=\"index.html#label-key\">Key to the labels</a> on the Reference index; <a href=\"../verification.html#how-to-read\">the full rule</a> on the Verification page.) This is the same label as on the Reference index, the Compared with R page and the Verification page.</p>"))
        e.name in MV_RORDER_NAMES && println(out, mv_rorder_notice_html())
        e.name in GLMM_RORDER_NAMES && println(out, glmm_rorder_notice_html())
        e.name in LS_RORDER_NAMES && println(out, ls_rorder_notice_html())
        e.name in SEL_RORDER_NAMES && println(out, sel_rorder_notice_html())
        println(out, ev_block(ev, e.name))
        nn = length(ev.names) + length(ev.loose)
        println(out, "<p class=\"note\">", nn == 1 ? "These are the figures of the group above, and this is the only name in that group." : "These figures are for the whole group of $nn names tested together (the Group line above); they are not a count for this function alone.", " See <a href=\"../verification.html#$(ev.id)\">this group on the Verification page</a>.</p>")
        if kind == :measured && haskey(NOISE_WIRE_APPLIED, e.name)
            println(out, noise_wire_note(e.name))
        end
        if kind == :gaps && haskey(NOISE_NOTES, e.name)
            nz = NOISE_NOTES[e.name]
            println(out, "<div class=\"noise-note\" id=\"noise-note\"><p><strong>Differs from R only within R's own run-to-run noise.</strong> ", esc(nz["text"]), "</p><p class=\"small\">", esc(nz["record"]), " This note is evidence only: it does not change the label above, and the name is still counted as Partly matches R.</p></div>")
        end
    elseif status == :loose
        println(out, statusbox(status, "<p><strong>Status: $(badge(:loose))</strong>.</p>"))
        println(out, ev_block(ev, e.name))
        println(out, "<p class=\"note\">This name is listed as a member of the group above (the group has $(length(ev.names) + length(ev.loose)) names), but the report gives it no figures of its own. Read the group figures as context, not as a claim about this function.</p>")
    elseif status == :norc
        println(out, statusbox(status, "<p><strong>Status: $(badge(:norc))</strong>. There is no R function or R behaviour of this name to compare, and no record compares it. $(esc(norc_reason(e)))</p>"))
    else
        println(out, statusbox(status, "<p><strong>Status: $(badge(:none))</strong>. No comparison with R is on record for this name. It does not mean the function is wrong; it means nobody has checked.</p>" * (haskey(NV_NOTES, e.name) ? "<p>" * esc(NV_NOTES[e.name]) * "</p>" : "")))
    end
    print(out, same_elsewhere_html("reference/" * fname(e.name, e.istype), e.name, e.istype))
    t === nothing || println(io, julia_notes(String(take!(nb))))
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
    ("Publication-bias and sensitivity helpers", "regtest is a regression test for funnel-plot asymmetry. Its result is a <code>RegtestResult</code>, which works like a lookup table (a Julia dictionary) in which each value is read by the name R uses, such as \"pval\". The numbers are rounded to four decimals here for readability.",
     raw"""rt = regtest(fit)
(zval = round(rt["zval"]; digits=4), pval = round(rt["pval"]; digits=4))"""),
    ("A forest plot layout", "forest(fit) is meant to draw a forest plot. Drawing needs the separate plotting package CairoMakie (run using CairoMakie first; install it once with Pkg.add(\"CairoMakie\") in the same project). CairoMakie was not available when this page was built, so the call returned only the numbers that position the plot (axis limits, row positions, labels), and printed the warning shown below. The warning is expected here; it is not an error. The semicolon at the end of the first line stops Julia from printing the whole layout, which is long.",
     raw"""layout = forest(fit);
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

# Rewrites of the example records' prose for this site (the records describe R, Python and Julia together). Order matters.
const EX_JL_RULES = Pair{Any,Any}[
    r" Python: load_metadat\([^)]*\)\." => "",
    r"load_metadat\([^)]*\) in Python or (read_metadat\([^)]*\)) in Julia" => s"\1",
    "with load_metadat (Python) or read_metadat (Julia)" => "with read_metadat",
    "In Python and Julia, first write" => "In Julia, first write",
    "For Python and Julia, export it" => "For Julia, export it",
    "the same control used in the R, Python and Julia code above" => "the same control used in the R and Julia code above",
    "no control argument is needed in the Python or Julia code" => "no control argument is needed in the Julia code",
    "The R, Python and Julia values were all computed with default rma() control settings, and the Python and Julia numbers were recomputed" => "The R and Julia values were all computed with default rma() control settings, and the Julia numbers were recomputed",
    r"Python [0-9.e-]+, in the Q row of leave1out\(res, cluster=alloc\) \(.*?is [0-9.e-]+\); Julia " => "Julia ",
    r"Python ([0-9.e-]+), Julia ([0-9.e-]+)" => s"Julia \2",
    "; Python and R 5.0-1 omit that column" => "; R 5.0-1 omits that column",
    "Python str() and Julia display() reproduce" => "Julia display() reproduces",
    "so the Python, Julia and R code on this page all use the default control" => "so the Julia and R code on this page both use the default control",
    r"Python differs by [^;]*; Julia differs by" => "Julia differs by",
    r" Python and Julia differ from each other by at most [0-9.e-]+ over all quantities\." => "",
    "in both languages, and then" => "in Julia, and then",
    "The Python and Julia blocks were run exactly as shown and their output is pasted unchanged." => "The Julia block was run exactly as shown and its output is pasted unchanged.",
    "the Python and Julia values agree with the reference" => "the Julia values agree with the reference",
    "Python and Julia emit a warning" => "Julia emits a warning",
    "Python and Julia agree with R metafor 5.3-4" => "Julia agrees with R metafor 5.3-4",
    r"([0-9.e-]+) \(Python\) and ([0-9.e-]+) \(Julia\)" => s"\2",
    "return a dict-like object (Python) or Dict{String,Any} (Julia)" => "return a Dict{String,Any}",
    "The printed output from metafor for Python and metafor for Julia equals" => "The printed output from metafor for Julia equals",
    "The Python and Julia text output is identical" => "The Julia text output is identical",
    "and the numbers agree to within 2.8e-13" => "and the numbers agree to within 2.8e-13",
    "Python and Julia use the same control as the R reference" => "Julia uses the same control as the R reference",
    "in all three languages" => "in R and in Julia",
    "for transf=exp in all three (" => "for transf=exp in R and Julia (",
]
ex_julia_text(s) = (for (a, b) in EX_JL_RULES; s = replace(s, a => b); end; s)
function load_examples()
    out = Dict{String,Any}[]
    for id in EXORDER
        f = joinpath(EXDIR, id * ".json")
        if !isfile(f); warn!("example spec missing: $f"); continue; end
        d = JSON.parsefile(f)
        d["id"] == id || warn!("example $f has id $(d["id"])")
        for (k, v) in d   # this site shows Julia and R only: the record's text about the Python version is rewritten or left out
            (v isa AbstractString && !occursin("python", k) && !endswith(k, "_code") && !endswith(k, "_output")) || continue
            d[k] = ex_julia_text(v)
            occursin(r"\bPython\b", d[k]) && warn!("example $id, field $k: text about the Python version left after ex_julia_text: add a rule")
        end
        for r in get(d, "comparison", []), (k, v) in r   # notes in the comparison rows
            (v isa AbstractString && !occursin("python", k)) && (r[k] = ex_julia_text(v))
        end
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

# lesson pages (Julia only): drop the sentences of the Data paragraph that tell the reader to export from R or to load in Python
function data_para_julia(t)
    sents = split(strip(t), r"(?<=[.)])\s+(?=[A-Z])")
    keep = [x for x in sents if !occursin(r"write\.csv|^In R,|^Python:|library\(metadat\)", x)]
    isempty(keep) ? t : join(keep, " ")
end
function example_page!(d; evidence::Bool = false)
    io = IOBuffer()
    meas = example_policy(d)[1] == :measured
    id = d["id"]
    plain_title, what, glkeys = get(EXPLAIN, id, (d["title"], "", String[]))
    evidence ? println(io, "<p class=\"crumb\"><a href=\"../../examples/index.html\">Examples</a> / <a href=\"../../examples/$(id).html\">$(esc(plain_title))</a> / numbers checked against R</p>") :
               println(io, "<p class=\"crumb\"><a href=\"index.html\">Examples</a></p>")
    println(io, "<h1>", evidence ? "Numbers checked against R: " : "", esc(plain_title), "</h1>")
    if evidence
        println(io, "<p>This page is for readers who want to see how closely metafor for Julia matches R. The lesson <a href=\"../../examples/$(id).html\">$(esc(plain_title))</a> shows the Julia code and output; this page adds the R code, the R output and the comparison table.</p>")
    else
        nums = [r["abs_diff_julia"] for r in d["comparison"] if get(r, "abs_diff_julia", nothing) isa Real]
        println(io, "<p class=\"check-badge\">", isempty(nums) ? "Not yet compared with R metafor 5.3-4." : (meas ? "Checked" : "Partly checked") * " against R metafor 5.3-4: $(length(nums)) values, largest difference $(@sprintf("%.1e", maximum(nums))).", " <a href=\"../r-check/examples/$(id).html\">Details</a></p>")
    end
    println(io, "<p class=\"small\">Technical title: ", esc(d["title"]), "</p>")
    println(io, "<p>", exbadge(d), "</p>")
    isempty(what) || println(io, "<div class=\"plainbox\"><p><strong>In plain words.</strong> ", esc(what), "</p><p><strong>Terms used on this page.</strong></p>", glossary(evidence ? glkeys : [k for k in glkeys if !occursin("R value", GL[k])]), "</div>")
    println(io, "<p class=\"lead\">", esc(d["intro"]), "</p>")
    evidence && println(io, "<p>R functions: <code>", esc(d["r_functions"]), "</code></p>")
    println(io, "<h2>Data</h2><p>", esc(evidence ? d["data_access"] : data_para_julia(d["data_access"])), "</p>")
    println(io, "<p class=\"note\">No dataset rows are shown or bundled on this site. The code loads the data the way you would, and only results are shown. The export steps are explained once under <a href=\"$(evidence ? "../../examples/" : "")index.html#getting-the-data\">Getting the data</a> on the Examples page.</p>")
    println(io, "<h2>Julia code</h2><pre class=\"code\">", esc(evidence ? d["julia_code"] : replace(d["julia_code"], r"[ \t]*# CSV written in R:[^\n]*" => "")), "</pre>")
    evidence && println(io, "<h2>R code</h2><pre class=\"code\">", esc(d["r_code"]), "</pre>")
    evidence && haskey(CODENOTE, id) && println(io, "<p class=\"gloss\">", CODENOTE[id], "</p>")
    println(io, "<h2>Output</h2>")
    evidence && println(io, "<h3>Julia</h3>")
    println(io, "<pre class=\"out\">", esc(d["julia_output"]), "</pre>")
    evidence && println(io, "<h3>R</h3><p class=\"small\">", esc(get(d, "r_output_label", "R text as recorded in the example file; read the Status section for what version produced it")), "</p><pre class=\"out\">", esc(d["r_output"]), "</pre>")
    rd = reading(d)
    isempty(rd) || println(io, "<h2>Reading this</h2><p class=\"reading\">", esc(rd), "</p>")
    if !evidence
        println(io, "<p class=\"small\"><a href=\"../r-check/examples/$(id).html\">How these numbers compare with R</a></p>")
        println(io, "<p class=\"small\">Metafor.jl is GPL-2.0-only. metafor is by Wolfgang Viechtbauer (GPL (>= 2)); see the notice at the foot of the page.</p>")
        write_page!("examples/$(d["id"]).html", plain_title, String(take!(io)); root = "../", verbatim = true)
        return
    end
    println(io, "<h2>Comparison with R</h2>")
    cols = ["quantity", "julia", "r", "abs_diff_julia", "r_provenance"]   # this site shows Julia and R only (the record keeps Python too)
    extra = String[]
    for r in d["comparison"], k in keys(r); (k in cols || k in extra || occursin("python", k)) || push!(extra, k); end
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
    println(io, "<p class=\"small\">Metafor.jl is GPL-2.0-only. metafor is by Wolfgang Viechtbauer (GPL (>= 2)); see the notice at the foot of the page.</p>")
    write_page!("r-check/examples/$(d["id"]).html", "Numbers checked against R: $(plain_title)", String(take!(io)); root = "../../", verbatim = true)
    push!(EXAMPLE_EVIDENCE, (id = id, title = plain_title))
end
const EXAMPLE_EVIDENCE = NamedTuple{(:id, :title), Tuple{String,String}}[]

function examples_pages!()
    exs = load_examples()
    io = IOBuffer()
    println(io, "<h1>Examples</h1>")
    println(io, "<p class=\"lead\">Worked examples for metafor for Julia. Each page shows the Julia code, the output it prints and a short note on how to read it.</p>")
    println(io, "<p>A badge under each title says how the numbers were checked against R metafor 5.3-4 and links to the <a href=\"../r-check/index.html\">R checks</a>, where the R code, the R output and the comparison table are. A page is marked <strong>measured</strong> only when every row has a full-precision R metafor 5.3-4 value, the R code was run on 5.3-4 itself, and nothing is listed as NOT VERIFIED; otherwise it is marked <strong>partly measured</strong>, and the Status section of its R check page lists the reasons. $(esc(NV_DEF))</p>")
    println(io, "<h2 id=\"getting-the-data\">Getting the data</h2>")
    println(io, "<div class=\"notice\"><p><strong>Before you can run an example you need R once.</strong> The package's own data folder (the default folder of read_metadat) is not yet part of the repository, and Julia cannot fetch the datasets by itself, so each example may need a CSV file exported from R's metadat package (R is free, from r-project.org; then <code>install.packages(\"metadat\")</code> in R). If you do not use R at all, the <a href=\"../getting-started.html\">Getting started</a> page runs from start to finish with numbers typed into the code and needs no data file; the examples can still be read for their output and their comparison with R.</p></div><p>Only Getting started uses numbers typed on the page itself. The examples below use datasets from R's metadat package. The pages show outputs recorded earlier; to regenerate an example yourself you need R with the metadat package installed (to export the data file) as well as Julia.</p>")
    println(io, "<p>Whether datasets are shipped with the package is not decided yet (read_metadat reads the package's data folder by default, but that folder is not yet part of the repository). The pages use datasets from R's metadat package (for example <code>dat.bcg</code>). Export a dataset once from R, then load the CSV file in Julia:</p><pre class=\"code\">write.csv(metadat::dat.bcg, \"export/dat.bcg.csv\", row.names = FALSE)   # in R, once\nbcg = read_metadat(\"dat.bcg\"; dir = \"export\")                            # in Julia</pre><p class=\"small\">The Julia code on every page starts with <code>using Metafor</code>; that works when Julia was started with <code>julia --project=.</code> inside the project folder (see <a href=\"../getting-started.html\">Getting started</a>), and not from other folders. Some pages use a different folder name (for example metadat-csv); any folder works as long as the code and the CSV file agree. read_metadat is this package's function for reading such a CSV file; metadat is R's package of datasets.</p>")
    println(io, "<table class=\"ref\"><thead><tr><th>Example</th><th>Status</th></tr></thead><tbody>")
    for d in exs
        pt = get(EXPLAIN, d["id"], (d["title"], "", String[]))[1]
        println(io, "<tr><td><a href=\"$(d["id"]).html\">$(esc(pt))</a><br><span class=\"small\">$(esc(d["title"]))</span></td><td>$(exbadge(d))</td></tr>")
    end
    println(io, "</tbody></table>")
    write_page!("examples/index.html", "Examples", String(take!(io)); root = "../")
    for d in exs; example_page!(d); example_page!(d; evidence = true); end
    length(exs)
end


# ---------------------------------------------------------------- label summary (for the integration report; also METAFOR_LABELS_ONLY=1 stops after it)
# One file, labels-summary.json, in the build folder: the label of every exported name, and for every record (displayed, or folded into
# another record) its label, its counts and the reasons it can not read Measured. Computed with the same functions as the pages.
function write_label_summary(exports, measured, loose)
    labelof(k, gid = nothing) = klabel(k, gid)
    names = Dict{String,Any}()
    for e in exports
        haskey(KIND, e.name) || continue
        ev = haskey(measured, e.name) ? measured[e.name] : get(loose, e.name, nothing)
        names[e.name] = Dict("kind" => string(KIND[e.name]), "label" => glabel(e.name), "group_id" => ev === nothing ? "" : ev.id,
                             "also_in" => [s.id for s in get(SECOND_OF, e.name, Ev[])], "set_aside" => KIND[e.name] == :measured && haskey(NAME_SETASIDE, e.name) ? NAME_SETASIDE[e.name][1] : 0,
                             "noise_wired" => KIND[e.name] == :measured && haskey(NOISE_WIRE_APPLIED, e.name) ? NOISE_WIRE_APPLIED[e.name][2] : String[])
        # the records in noise_wired are those flipped by noise and set-aside cases together; the set-aside cases themselves (owner's rules R1..R4), only when there are any
        KIND[e.name] == :measured && haskey(SETASIDE_WIRE_APPLIED, e.name) &&
            (names[e.name]["setaside_wired"] = [Dict("record" => rid, "case" => strip(string(x["case"])), "rule" => string(x["rule"]), "rule_words" => SETASIDE_RULES[string(x["rule"])][1],
                                                     "evidence" => setaside_files(x), "note" => strip(string(x["note"]))) for (rid, x) in SETASIDE_WIRE_APPLIED[e.name]])
    end
    counts = Dict(string(k) => count(v -> v["kind"] == string(k), values(names)) for k in keys(KIND_RANK))
    function grow(ev::Ev, shown::Bool)
        c, p = ev_counts(ev); cc = count_conflict(ev); k = group_kind(ev)
        reasons = String[]
        isempty(cc) || push!(reasons, "counts do not add up: " * cc)
        (c !== nothing && p !== nothing && p > c) && push!(reasons, "matched ($p) is larger than the R case count ($c)")
        (c === nothing || p === nothing) && !istr(ev) && push!(reasons, "no matched-of-cases count can be read from the record")
        !has_tolerance(ev) && !istr(ev) && push!(reasons, "no tolerance token (rtol X, within X or exact, rtol 0 and atol 0) in the R cases or Result text")
        viol = !istr(ev) && k == :measured && !isempty(reasons)
        viol && warn!("record $(ev.id) reads Measured although: " * join(reasons, "; "))
        Dict("id" => ev.id, "title" => ev.title, "fresh" => ev.id in FRESH_IDS || haskey(FRESH_LANE, ev.id), "displayed" => shown, "lane" => get(FRESH_LANE, ev.id, ""),
             "source_file" => get(FRESH_SOURCE_FILE, ev.id, ""), "kind" => string(k), "label" => klabel(k, ev.id), "cases" => c, "passes" => p,
             "tolerance" => join(tol_tokens(ev), "; "), "case_tolerance" => join(case_tol_tokens(ev), "; "), "has_gaps" => has_gaps(ev),
             "set_aside" => (sa = noise_set_aside(ev); sa === nothing ? 0 : sa[1]), "set_aside_ids" => (sa = noise_set_aside(ev); sa === nothing ? String[] : sa[2]),
             "n_names" => length(ev.names) + length(ev.loose), "reasons_not_measured" => reasons, "count_caveat" => (c === nothing || p === nothing) ? "" : count_caveat(ev.rcases, ev.julia, ev.gaps))
    end
    groups = Any[grow(ev, true) for ev in EVIDENCE]
    shown = Set(ev.id for ev in EVIDENCE)
    for ev in FRESH_ALL; ev.id in shown || push!(groups, grow(ev, false)); end
    summ = Dict("counts" => counts, "total_names" => length(names), "names" => names, "groups" => groups, "fresh_log" => FRESH_LOG, "warnings" => WARNINGS,
                "records_root" => W5, "build_date" => BUILD_DATE)
    mkpath(BUILDDIR)
    open(joinpath(BUILDDIR, "labels-summary.json"), "w") do f; JSON.print(f, summ, 1); end
    open(joinpath(BUILDDIR, "fresh-wiring.txt"), "w") do f; for l in FRESH_LOG; println(f, l); end; end
    println("labels: ", join(["$(STATUS_LABEL[k]) $(counts[string(k)])" for k in sort(collect(keys(KIND_RANK)); by = k -> -KIND_RANK[k])], "; "), " (", length(names), " names)")
    nothing
end

# ---------------------------------------------------------------- main
function main()
    get(ENV, "METAFOR_LABELS_ONLY", "") == "1" || rm(BUILD; recursive = true, force = true)   # a labels-only run writes no page and must not empty the site folder
    mkpath(joinpath(BUILD, "assets")); mkpath(joinpath(BUILD, "reference")); mkpath(joinpath(BUILD, "news")); mkpath(joinpath(BUILD, "examples")); mkpath(joinpath(BUILD, "analyses"))

    exports = collect_exports()
    append!(EXPORT_NAMES, [e.name for e in exports])
    nfun = count(e -> e.isfun, exports); ntype = count(e -> e.istype, exports); ndoc = count(e -> e.doc !== nothing, exports)
    _unused, fun_rows = load_contract()
    isempty(RD) && warn!("no R help topics found in $RDDIR")
    isdir(RMAN) || warn!("R man folder not found: $RMAN (set METAFOR_RMAN)")
    naug = augment_namemap!(exports)
    assign_topics!(exports)
    NTR[] = tr_evidence!()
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
    chk == sort([e.name for e in exports]) || note!("shared/exports-jl.txt differs from the exports of this build; refresh shared/exports-jl.txt and run shared/build_shared.py")
    sec_of = Dict{String,String}()
    prim_of = Dict{String,Any}(); refs_of = Dict{String,Vector{RRef}}()
    for e in exports
        refs = r_refs(e.name); refs_of[e.name] = refs
        prim_of[e.name] = primary(e.name, refs)
        s = get(NAMEMAP, e.name, nothing)
        sec_of[e.name] = e.name in DATA_TYPES ? DATA_SECTION[1] : s === nothing ? UNPLACED_SECTION[1] : s["section"] === nothing ? JULIA_SECTION[1] : string(s["section"])
    end

    # function pages
    nmeas = 0; nloose = 0; nnv = 0; nnorc = 0
    status_of = Dict{String,Symbol}()
    # wording-based label of each Compared with R entry, folded into the one label per Julia name (extra_pages.jl)
    for ce in _xp_load_comparison()
        ce["native_name"] === nothing && continue
        k = _xp_text_kind(string(ce["match_with_R"]))
        # an old entry whose names ALL have a fresh record no longer lowers them (it records the 27 November comparison); it stays on the page
        nat = [c for c in _xp_natives(string(ce["native_name"])) if haskey(measured, c)]
        if !isempty(nat) && all(c -> is_fresh(measured[c]), nat)
            push!(SUPERSEDED_ENTRIES, string(ce["r_name"])); continue
        end
        for c in _xp_natives(string(ce["native_name"]))
            if !haskey(TEXTKIND, c) || KIND_RANK[k] < KIND_RANK[TEXTKIND[c]]
                TEXTKIND[c] = k; TEXTSRC[c] = (string(ce["r_name"]), _xp(string(ce["match_with_R"])))
            end
        end
    end
    if get(ENV, "METAFOR_LABELS_ONLY", "") == "1"      # labels only: no page is written
        for e in exports
            st = haskey(measured, e.name) ? :measured : haskey(loose, e.name) ? :loose : isempty(refs_of[e.name]) ? :norc : :none
            ev = st == :measured ? measured[e.name] : st == :loose ? loose[e.name] : nothing
            KIND[e.name] = st == :measured ? ev_kind(e.name, ev) : st
        end
        write_label_summary(exports, measured, loose)
        isempty(WARNINGS) || (println(stderr, "\n", length(WARNINGS), " warning(s)."); exit(1))
        return
    end
    for e in exports
        st = haskey(measured, e.name) ? :measured : haskey(loose, e.name) ? :loose : isempty(refs_of[e.name]) ? :norc : :none
        status_of[e.name] = st
        st == :measured ? (nmeas += 1) : st == :loose ? (nloose += 1) : st == :norc ? (nnorc += 1) : (nnv += 1)
        ev = st == :measured ? measured[e.name] : st == :loose ? loose[e.name] : nothing
        KIND[e.name] = st == :measured ? ev_kind(e.name, ev) : st
        body = function_page!(e, refs_of[e.name], prim_of[e.name], st, ev, sec_of[e.name])
        write_mixed!("reference/" * fname(e.name, e.istype), e.name, body; root = "../")
    end
    # R help topics that no exported function has as its main topic get a page of their own
    standalone = sort([t for t in keys(RD) if isempty(get(TOPIC_OWNERS, t, String[])) || t in SHARED_TOPICS])
    for t in standalone; topic_page!(t); end
    # the R code of each reference example and the calls it makes: one R check page for each reference page that has them
    for (pg, e) in sort(collect(REF_EVIDENCE); by = first)
        isempty(strip(e.body)) && continue
        ttl = PAGE_TITLES[pg]
        write_page!("r-check/" * pg, "R example and calls: " * ttl,
            "<p class=\"crumb\"><a href=\"../index.html\">R checks</a> / " * esc(ttl) * "</p><h1>R example and calls: <code>" * esc(ttl) * "</code></h1>" *
            "<p>This page is for readers who want to see how the Julia example on <a href=\"../../$(pg)\">the reference page of <code>" * esc(ttl) * "</code></a> relates to R's own example. The reference page shows the Julia example and what it prints; this page shows R's example code and counts the calls in R's example and in the Julia version.</p>" *
            e.body * "<p><a href=\"../../$(pg)\">Back to the reference page: " * esc(ttl) * "</a></p>" * CS_LICENCE; root = "../../", verbatim = true)
        push!(RCHECK_PAGES, (path = "r-check/" * pg, title = ttl, lesson = pg, kind = "reference", stats = nothing))
    end

    # reference index
    io = IOBuffer()
    println(io, "<h1>Reference</h1>")
    println(io, "<p class=\"small r-link-line\">R's own documentation: <a href=\"https://wviechtb.github.io/metafor/reference/index.html\">every R function, one page each</a> (Wolfgang Viechtbauer's site).</p>")
    println(io, "<p>Every function and result type in the package ($(length(exports)) in all: $(nfun) functions and $(ntype) types, of which $(count(e -> e.name in DATA_TYPES, exports)) are data types listed last), grouped as in R's metafor documentation. Click a name to see how to call it. Each name is listed once, in the section of its main R topic; a section near the end holds names that have no R counterpart, and the last section, Data types, holds the building blocks that hold your data.</p>")
    println(io, "<p class=\"headline-count\">", headline_html(), "</p>")
    println(io, "<details id=\"label-key\" open><summary>Key to the Status labels</summary>", label_key_html(), "<p class=\"small\">A function gets the label of the group it was tested in, or a more cautious one. The Status column uses one rule on every page; the full rule is on the <a href=\"../verification.html#how-to-read\">Verification</a> page.</p></details>")
    println(io, "<p>The section counts below can differ from those on the <a href=\"../compared-with-r.html\">Compared with R</a> page because the two pages count different things: this page counts Julia names, once each, in the section of their main R topic; that page has one entry per R function, and methods for one result type, such as <code>forest.rma</code>, are separate entries.</p>")
    toc = String[]
    for (title, desc, _) in vcat(SECTIONS, [JULIA_SECTION, DATA_SECTION], any(==(UNPLACED_SECTION[1]), values(sec_of)) ? [UNPLACED_SECTION] : Tuple{String,String,Vector{String}}[])
        items = [e for e in exports if sec_of[e.name] == title]
        isempty(items) && continue
        push!(toc, "<li><a href=\"#$(slug(title))\">$(esc(title))</a> ($(length(items)))</li>")
    end
    println(io, "<ul class=\"toc-list\">", join(toc, "\n"), "</ul>")
    for (title, desc, _) in vcat(SECTIONS, [JULIA_SECTION, DATA_SECTION], any(==(UNPLACED_SECTION[1]), values(sec_of)) ? [UNPLACED_SECTION] : Tuple{String,String,Vector{String}}[])
        items = [e for e in exports if sec_of[e.name] == title]
        isempty(items) && continue
        println(io, "<h2 id=\"$(slug(title))\">$(esc(title))</h2><p>$(esc(desc))</p>")
        isjl = title == JULIA_SECTION[1] || title == DATA_SECTION[1]
        isjl && println(io, "<details><summary>Show the $(length(items)) $(title == DATA_SECTION[1] ? "data types" : "helpers and result types") (you rarely call these directly)</summary>")
        println(io, "<table class=\"ref\"><thead><tr><th>Name</th><th>R name</th><th>Status</th></tr></thead><tbody>")
        for e in items
            refs = refs_of[e.name]
            rn = isempty(refs) ? (!haskey(NAMEMAP, e.name) ? "not known yet" : nmget(e.name, "r_class") !== nothing ? "class " * nmget(e.name, "r_class") : "no R equivalent") : first(unique([r.rname for r in refs]), 3) |> x -> join(x, ", ") * (length(unique([r.rname for r in refs])) > 3 ? ", ..." : "")
            println(io, "<tr><td><a href=\"$(fname(e.name, e.istype))\"><code>$(esc(e.name))</code></a>$(e.istype ? " <span class=\"tag\">type</span>" : "")</td><td>$(esc(rn))</td><td>$(nbadge(e.name))</td></tr>")
        end
        println(io, "</tbody></table>")
        isjl && println(io, "</details>")
    end
    println(io, "<h2 id=\"r-help-topics\">R help topics</h2><p>All $(length(RD)) help topics of R metafor 5.3-4, translated for Julia, with the page that shows each one. A topic is shown on the page of the Julia function it mainly describes; $(length(standalone)) topics that no exported function has as its main topic have a page of their own.</p>")
    println(io, "<table class=\"ref topics\"><thead><tr><th>Topic</th><th>Title</th><th>Shown on</th></tr></thead><tbody>")
    for t in sort(collect(keys(RD)))
        o = get(TOPIC_OWNERS, t, String[])
        println(io, "<tr><td class=\"topic\"><a href=\"$(topic_file(t))\">$(esc(t))</a></td><td>$(esc(RD[t]["title"]))</td><td>$(isempty(o) ? "its own page" : "<code>" * esc(o[1]) * "</code>")</td></tr>")
    end
    println(io, "</tbody></table>")
    println(io, "<h2>How this page was built</h2>")
    println(io, "<p class=\"note\">Section mapping source: $(esc(PKG["source"])); <code>_pkgdown.yml</code> sha256 <code>$(esc(first(PKG["yml_sha256"], 12)))</code>, topics resolved to Rd files through the <code>\\alias{}</code> entries of the pinned <code>man/*.Rd</code>. Not independently checked against GitHub (no network use).</p>")
    write_page!("reference/index.html", "Reference", String(take!(io)); root = "../")

    # verification page
    io = IOBuffer()
    println(io, "<h1>Verification against R</h1>")
    nfresh = count(is_fresh, EVIDENCE); nfreshnames = count(n -> haskey(measured, n) && is_fresh(measured[n]), [e.name for e in exports])
    unrec_eg = (i = findfirst(e -> group_kind(e) == :unrec && !endswith(e.title, RESIDUAL_SUFFIX), EVIDENCE); i === nothing ? "" : (let ev = EVIDENCE[i], (c, p) = ev_counts(ev); c === nothing || p === nothing ? "" : " (for example, for $(ev.title), $(p) passes are recorded against $(c) R cases)" end))
    println(io, "<p class=\"lead\">We ran the same inputs through R's metafor (version 5.3-4) and through this package, and compared the answers.</p>")
    println(io, mv_rorder_notice_html())
    println(io, glmm_rorder_notice_html())
    println(io, ls_rorder_notice_html())
    println(io, sel_rorder_notice_html())
    println(io, "<p>Each row of the large table below is one group of functions that were tested together: how many R cases were run, how many matched, and what did not match. Every one of the $(length(exports)) names in the package then gets one label from its group's figures, by one rule. The small table here counts the names per label.</p>")
    println(io, "<p class=\"headline-count\">", headline_html(), "</p>")
    println(io, label_key_html(counts = true))
    println(io, "<p class=\"small\">A name that belongs to a compared group is not thereby shown to agree with R; read its label. The three folded parts below give the detail.</p>")
    println(io, "<details id=\"why-different-numbers\"><summary>Why this page and \"How closely we match R\" show different numbers</summary><p>The two pages count different things. \"How closely we match R\" counts the 279 names that R metafor exports, one row each, and marks a name Done when an independent reviewer ran it against R 5.3-4 and found that it agreed (268 of 279). This page counts the $(length(exports)) named items that metafor for Julia exports (functions, result types and data types), and gives each the weakest label that the stored test reports allow. Most of those reports date from 27 November and record results for whole groups of functions, with a case count, a tolerance and a pass count; $(nfresh) groups (covering $(nfreshnames) names) were measured again against R 5.3-4 on 3 and 4 December, with a case count, a tolerance and the unmatched cases listed for each group. A name can therefore be Done on \"How closely we match R\" and still read \"Partly matches R\" or \"Not verified\" here: the reviewer's check is not written into these reports, or the counts in the report do not add up$(unrec_eg). \"Not verified\" here means that no stored report covers the name; it does not mean the name was not checked, and it does not mean it is wrong. Several labels (Recorded comparison, counts not reconciled; Group result only; Group member, not itemised) say how much of a group's record reaches a single name, not that the name disagrees with R. Where the two pages differ, \"How closely we match R\" was reviewed name by name on 2 December, while this page records group-level test reports (dated 27 November, and 3 and 4 December for the groups measured again).</p></details>")
    println(io, "<details id=\"where-figures\"><summary>Where the figures come from, and what was not measured again</summary><p>We ran the same inputs through R's metafor (version 5.3-4, pinned commit 0031b3e) and through this package, and compared the answers. Each row below is one group of functions tested together. The figures in the R test cases, Result, gap and Tolerance columns are quoted from the project's verification reports of 2026-11-27 and, for the groups measured again, of 2026-12-03 and 2026-12-04. The Status is not quoted: it is derived from those figures by the one rule below. Read each row on its own: its figures are for that group, not for every function in the package. Nothing was re-measured when this site was built, $(TR_RUNS === nothing ? "with no exception." : "with one exception: the rows whose group starts with \"Translation tests\" give one run, on $(TR_RUNS["run_date"]), of the translation test files that compare new functions with stored R 5.3-4 output. Those files count test assertions, not R cases, and the run used the working copy of the code while it was still being changed.") One older figure is quoted on the Limitations page and has no row of its own here: a second set of the influence functions, which is not exported, matched R in $(evold("influence_family").passes) of $(evold("influence_family").cases) cases in the record of 27 November. The exported influence functions have their own rows below.</p></details>")
    # 14 Dec 2026: the linear-algebra library (BLAS). Only measured or recorded facts; the counts are computed from the records shown on this site.
    let blas_text(ev) = join((ev.rcases, ev.julia, ev.gaps, ev.source, ev.note), " "),
        nrec = length(EVIDENCE),
        njv = count(ev -> occursin(r"Julia 1\.\d+\.\d+", blas_text(ev)), EVIDENCE),
        libs = join(unique([basename(l.libname) for l in LinearAlgebra.BLAS.get_config().loaded_libs]), ", "),
        ilp = any(l -> l.interface == :ilp64, LinearAlgebra.BLAS.get_config().loaded_libs) ? "64-bit integer interface" : "32-bit integer interface"
        println(io, "<details id=\"blas\"><summary>Reference values and the linear-algebra library (BLAS)</summary>",
            "<p>The R reference values were computed with R 4.6.0 (24 April 2026) and metafor 5.3-4 on macOS arm64. On that machine R's BLAS is Apple's vecLib (R's <code>sessionInfo()</code> names <code>libBLAS.dylib</code> in the vecLib framework of Apple's Accelerate), and its LAPACK is the library that R bundles (<code>libRlapack</code>, LAPACK 3.12.1). This was read from R on 14 December 2026 on the machine that built this site; the stored reference results do not each record it.</p>",
            "<p>Julia, in the environment that built this site (Julia $(VERSION), $(Sys.ARCH), $(Sys.isapple() ? "macOS" : string(Sys.KERNEL))), links <code>", esc(libs), "</code> ($(ilp)) through <code>libblastrampoline</code>; <code>LinearAlgebra.LAPACK.version()</code> reports $(LinearAlgebra.LAPACK.version()). ", (occursin(r"veclib|accelerate"i, libs) ? "" : "That is not Apple's vecLib, so on this machine R and Julia use different BLAS libraries, and Julia's is not R's build or call path."), "</p>",
            "<p>The comparison records do not say which BLAS Julia used when the comparisons were run: of the $(nrec) records on this site, $(njv) name a Julia version, and none gives a BLAS setting for the Julia side. The only record text that names a BLAS at all is the note on <a href=\"reference/deltamethod.html\"><code>deltamethod</code></a> (the zero-variance cases), which says of R's rounding residue: \"which R gets from solve() through Apple Accelerate as 0x1.8p-55 instead of 0\" and \"it is a property of that BLAS and compiler, not of metafor\". The notes of the matreg records give two runs of one case, matreg with <code>nearpd = TRUE</code>: on the Mac where the R values were produced (arm64, Julia 1.13.4) the relative gap to R is 6.56e-10, and on a Linux x86_64 machine (Julia 1.12.6) it is 1.04e-8. Those notes put the difference down to the LAPACK build (the eigen routine) of each platform. No run changed only the library, so this is a possible cause, not a confirmed one.</p>",
            "<p>None of the Julia-against-R comparisons on this site was repeated with another BLAS on either side, so the effect of the library on these comparisons has not been measured. (The page <a href=\"three-way.html\">R, Python and Julia compared</a> reports a different measurement, made for the other version of metafor, not for Julia: for rma.mv fits, R compared with itself on a different BLAS gets 78 of 86.) Last-bit differences in matrix products and solves are possible. That is a possible cause, not a confirmed cause of any single gap on this site. That page also says that the claim of bitwise agreement for nlminb assumes R linked to its reference BLAS, and that with vecLib R's own nlminb result differs in the last bits. Both are recorded: the R reference values here were computed with vecLib, and R with vecLib is the ground truth throughout. The stored R values are not recomputed with another BLAS, and Julia's values are not adjusted to follow one.</p></details>")
    end
    println(io, "<details id=\"how-to-read\"><summary>How to read the table: the columns, the tolerances and the full rule for the labels</summary><div class=\"notice\"><p><strong>How to read the table.</strong></p><ul>",
        "<li><strong>R test cases</strong> are the inputs run through R. <strong>Matched</strong> means the report records Julia's answer as agreeing with R's.</li>",
        "<li><strong>Tolerance</strong> (written rtol) is the largest relative difference from R that is accepted: 1e-4 means 0.01%. The Tolerance column shows the group's tolerance as the R test cases or Result column states it (\"rtol X\", \"within X\", or \"exact, rtol 0 and atol 0\" where the comparison requires equality, as for printed text), or \"not recorded\". Where it says not recorded, the row says nothing about how close the agreement is for the group. A size of a difference, such as \"up to 9e-4\", is a gap, not a tolerance. A number in brackets next to a count without a word saying what it is, such as the (1e-10) of vcalc and matreg, is not read as a tolerance either: the record does not say whether it is a tolerance or the largest difference found, or whether it is relative or absolute. Different groups use different tolerances, so \"matched\" does not mean one common tolerance. The group tolerances recorded in the rows are: $(tolerance_list()) No other row records a group tolerance. A tolerance written in the gap column applies only to the cases named there (an override for those cases); the Tolerance column shows it after the group value, marked \"for the cases named in the gap column only\", and it does not count as the group's tolerance. These per-case tolerances are: $(case_tolerance_list())</li>",
        "<li><strong>Status</strong> is the label from the one rule used on every page of this site, computed from the row's own columns. $(esc(NOT_RECONCILED)) Where a name in the row has a weaker label of its own, the row says so. The rule:" * rule_html(badge) * "</li>",
        "<li><strong>Unmatched, measured gap</strong> lists the cases that did not match, with the size of the difference.</li>",
        "<li><strong>Re-run</strong> means the test suite was run again when the report was written; <strong>report only</strong> means the figure is as reported and was not re-run.</li></ul></div></details>")
    println(io, "<table class=\"ref verif\"><thead><tr><th>Group</th><th>Status</th><th>R test cases</th><th>Result for Julia</th><th>Unmatched, measured gap</th><th>Tolerance</th><th>Where the figure comes from</th></tr></thead><tbody>")
    for ev in EVIDENCE
        allnames = filter(n -> !(n in DATA_TYPES), vcat(ev.names, ev.loose))   # data types are listed under Reference > Data types
        ownnames = vcat(ev.names, ev.loose)   # but a data type with a label of its own is named in the two lists below, like any other name, so that its page and this row agree
        names = join(first(allnames, 8), ", ")
        more = length(allnames) > 8 ? ", ..." : ""
        gk = group_kind(ev)
        weakernames = sort([n for n in ownnames if haskey(KIND, n) && ((KIND[n] != gk && KIND_RANK[KIND[n]] < KIND_RANK[gk]) ||
                                                                    (gk == :measured && KIND[n] == :measured && glabel(n) != klabel(gk, ev.id)))])   # also a Measured name whose label counts cases set aside in a second record that this row does not show
        wn = isempty(weakernames) ? "" : "<br><span class=\"small\">Weaker label of their own ($(length(weakernames))): " * join(["<a href=\"reference/$(fname(n, any(e -> e.name == n && e.istype, exports)))\"><code>$(esc(n))</code></a> ($(esc(glabel(n))))" for n in weakernames], ", ") * ".</span>"
        noisenames = sort([n for n in ownnames if haskey(NOISE_WIRE_APPLIED, n) && haskey(KIND, n) && KIND[n] == :measured && gk != :measured])   # 12 Dec 2026: a name whose failing cases are all set aside as R noise reads Measured while the group row stays as recorded
        isempty(noisenames) || (wn *= "<br><span class=\"small\">Measured with the failing cases set aside $(any(n -> haskey(SETASIDE_WIRE_APPLIED, n), noisenames) ? "(as R noise, or under the owner's set-aside rules of 12 December 2026: R unstable, R fault not copied, printed digit flip, glmm optimiser end point; each case and its rule are on the function's page)" : "as R noise"), a label of their own ($(length(noisenames))): " * join(["<a href=\"reference/$(fname(n, any(e -> e.name == n && e.istype, exports)))\"><code>$(esc(n))</code></a> ($(esc(glabel(n))))" for n in noisenames], ", ") * ".</span>")
        cc = count_conflict(ev)
        println(io, "<tr id=\"$(esc(ev.id))\" $(rule_attrs(ev))><td><strong>$(esc(ev.title))</strong><br><span class=\"small\">$(esc(names * more))</span></td><td>$(badge(gk, ev.id))$(gk == :gaps ? " <span class=\"small matched-note\">($(esc(matched_note(ev))))</span>" : "")$(let sa = noise_set_aside(ev); sa === nothing ? "" : "<br><span class=\"small setaside-note\">Set aside as R numerical noise ($(sa[1])): " * join(["<code>$(esc(i))</code>" for i in sa[2]], ", ") * ".</span>" end)$(wn)</td><td class=\"rcases\">$(esc(ev.rcases))</td><td class=\"result\">$(esc(ev.julia))$(isempty(cc) ? "" : "<br><strong>" * esc(NOT_RECONCILED) * "</strong> " * esc(cc))$(isempty(group_caution(ev)) ? "" : "<br><span class=\"small\">" * esc(group_caution(ev)) * "</span>")$(isempty(ambig_note(ev)) ? "" : "<br><span class=\"small\">" * esc(ambig_note(ev)) * "</span>")</td><td class=\"gapcell\">$(isempty(ev.gaps) ? "none recorded" : esc(rw(ev.gaps)))$(unbacked(ev) ? "<br><span class=\"small\">" * esc(UNBACKED_NOTE) * "</span>" : "")</td><td class=\"tolcell\">$(esc(tol_cell(ev)))</td><td class=\"srccell\">$(esc(ev.source))</td></tr>")
    end
    println(io, "</tbody></table>")
    println(io, "<p>The record of the same R cases in the other version of metafor, group by group, is on <a href=\"three-way.html#9-evidence-groups-the-python-record-beside-the-julia-record\">R, Python and Julia compared</a> (section 9).</p>")
    norcs = [e for e in exports if status_of[e.name] == :norc]
    println(io, "<h2 id=\"no-r-counterpart\">Names with no R counterpart</h2><p>These $(length(norcs)) names are labelled <strong>No R counterpart</strong>: R has no function and no behaviour of this name that could be compared (a type, a constant, a loader or a helper that exists only in Julia), and no record compares them. They are listed apart because this is not a degree of agreement with R, and it does not mean the name was left unchecked for want of effort. Each line gives the reason.</p><ul class=\"cols norc-list\">")
    for e in norcs; println(io, "<li><a href=\"reference/$(fname(e.name, e.istype))\"><code>$(esc(e.name))</code></a>: $(esc(norc_reason(e)))</li>"); end
    println(io, "</ul>")
    nnv_types = count(e -> e.name in DATA_TYPES && status_of[e.name] == :none, exports)
    if !any(e -> status_of[e.name] == :none, exports)
        println(io, "<h2>Names not yet compared with R</h2><p>No name is in this state at present: every name that no record compares has no R counterpart, and is listed above. <strong>Not verified</strong> remains the label for a name that has an R counterpart but no recorded comparison. ", esc(NV_DEF), "</p>")
    else
        println(io, "<h2>Names not yet compared with R</h2><p>These are <strong>Not verified</strong>: ", esc(NV_DEF), nnv_types > 0 ? " The $(nnv_types) data types that are also not yet compared are not repeated here; their status badges are in the Data types section of the <a href=\"reference/index.html#data-types\">Reference</a>." : "", "</p><ul class=\"cols\">")
        for e in exports
            (status_of[e.name] == :none && !(e.name in DATA_TYPES)) && println(io, "<li><a href=\"reference/$(fname(e.name, e.istype))\"><code>$(esc(e.name))</code></a></li>")
        end
        println(io, "</ul>")

    end
    write_page!("verification.html", "Verification", String(take!(io)))

    # plots
    io = IOBuffer()
    plot_pages!(write_page!, Set(e.name for e in exports))
    println(io, plot_gallery_html(""))
    println(io, "<p>Two separate questions apply to every plot function. (1) Does the recorded graphics-call trace (the list of drawing steps) match R's? Each row below ends with its tolerance. Where it says \"not recorded\" (the older records of 27 November; some plot notes mention a tolerance, but the group rows do not state it), 'matched' means the record says the traces matched, not that they matched within a stated tolerance. The rows measured again on 3 and 4 December state a tolerance, and there 'matched' means within it. Cases that the cautions in the status column name as differing from R (for example llplot with odds ratios, 1.3e-10, and a free funnel.mv fit, 2.5e-8) are not shown to be inside any tolerance. The older records also do not say whether reproducing an R error counts as a match; in the records of 3 and 4 December an R error counts as matched when Julia stops with the same message. (2) Does the function draw a figure? The Julia figures on this page were drawn with CairoMakie (version 0.15.17) in a separate project environment, and each Julia figure was viewed next to the R figure. Each plot page lists the differences seen. The figures are re-draws, not pixel copies of R. The smoke calls in the table below run in the documentation build environment, which does not load CairoMakie, so there <code>forest()</code> returns the plot layout only and a warning says so (see Getting started).</p>")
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
            ev = measured[n]; nbadge(n) * "<br><a href=\"verification.html#$(ev.id)\">$(esc(ev.julia))</a> (R cases: $(esc(ev.rcases)))" *
                "<br><span class=\"small\"><strong>Unmatched, measured gap:</strong> $(isempty(ev.gaps) ? "none recorded" : esc(rw(ev.gaps)))$(unbacked(ev) ? " " * esc(chop(UNBACKED_NOTE)) : ""). <strong>Tolerance:</strong> $(esc(tol_cell(ev))).</span>" *
                (isempty(group_caution(ev)) ? "" : "<br><span class=\"small\"><strong>Limits.</strong> $(esc(group_caution(ev)))</span>")
        else
            badge(:none)
        end
        sm = n in ("forest", "forest_trace", "funnel", "funnel_trace", "radial", "baujat", "qqnorm", "plot_rma") ? smoke(n, smokefit) : "Not called here (needs inputs this page does not build)."
        println(io, "<tr><td><a href=\"reference/$(fname(n, false))\"><code>$(esc(n))</code></a></td><td>$(esc(join(something(nmget(n, "r_names"), String[]), ", ")))</td><td>$(res)</td><td>$(sm)</td></tr>")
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
    println(io, "<p class=\"small r-link-line\">R's own documentation: <a href=\"https://wviechtb.github.io/metafor/reference/index.html\">every R function, one page each</a> (Wolfgang Viechtbauer's site).</p>")
    first_cmd = "rma_uni([-0.5, -0.9, -1.2, -0.3, -0.7, -0.4], [0.05, 0.08, 0.1, 0.06, 0.04, 0.07]; method=\"REML\")"   # step 4 below; its output is produced here, by the same call
    first_out = rstrip(sprint(show, MIME"text/plain"(), Core.eval(Main.Metafor, Meta.parse(first_cmd))))
    println(io, """<div class="notice"><p><strong>This is an early preview, and the source code is not published yet.</strong> Publication is pending. A clone or download of the public repository does not contain the code this site describes, so the commands on this page do not work there. The package is also not on Julia's package registry, so <code>Pkg.add("Metafor")</code> does not work, and there is no one-line install.</p><p>The commands below show what a reader who has a copy of the project folder (the folder that contains <code>Project.toml</code> and <code>src/Metafor.jl</code>) would run. The outputs shown on this page were produced from the developers' working copy, with Julia $(VERSION).</p></div>""")
    println(io, "<h2>Before you start: run it from a terminal</h2>")
    println(io, """<p>Every command on this page is run in a terminal that is <strong>inside the project folder</strong>. From any other folder the commands fail.</p>
<ol>
<li>Install Julia (from julialang.org) so that the command <code>julia</code> works in your terminal.</li>
<li>Go into the project folder. Replace <code>path/to/Metafor.jl</code> with the place where your copy of the folder is:
<pre class="code shell">cd path/to/Metafor.jl</pre>
Then check that the terminal is in the right folder:
<pre class="code shell">julia --project=. -e 'println(isfile("src/Metafor.jl"))'</pre>
<p class="small">Expected output:</p><pre class="out">true</pre>
<p class="small">If this prints <code>false</code>, or if a later command stops with <code>No such file or directory</code> and a path that ends in <code>src/Metafor.jl</code>, the terminal is in the wrong folder. Go into the project folder with <code>cd</code> and run the check again.</p></li>
<li>One-time set-up: download the packages that Metafor depends on.
<pre class="code shell">julia --project=. -e 'using Pkg; Pkg.instantiate()'</pre></li>
<li>Run a first model. This loads the package from your folder, fits a random-effects model to six invented studies and prints it in R's layout:
<pre class="code shell">julia --project=. -e 'include("src/Metafor.jl"); using .Metafor; display($(esc(first_cmd)))'</pre>
<p class="small">Output (of the same call, run when this page was built):</p><pre class="out">$(esc(first_out))</pre></li>
</ol>
<p class="small">To work interactively, start <code>julia --project=.</code> in the project folder and type the lines of the sections below one after another. In these pages <code>include("src/Metafor.jl")</code> reads the package source from your folder, and <code>using .Metafor</code> (with the dot in front of Metafor) makes its functions available. The Examples and Reference pages write <code>using Metafor</code> (no dot) instead. That works only when Julia was started with <code>julia --project=.</code> inside the project folder (Metafor loaded that way on the build machine); from any other folder it fails, because the package is not installed. Both forms load the same code.</p>""")
    println(io, "<p>Every block below, apart from loading the package, was run when this page was built, so the output is the package's real output on the day of the build. These are invented numbers, so there is no R comparison for them; the R comparisons are on the <a href=\"verification.html\">Verification</a> page and in the <a href=\"examples/index.html\">Examples</a>.</p>")
    for (title, text, code, output) in results
        println(io, "<h2>$(esc(title))</h2><p>$(startswith(text, "This loads") || occursin("<code>", text) ? text : esc(text))</p><pre class=\"code\">$(esc(code))</pre>")
        println(io, "<p class=\"small\">Output:</p><pre class=\"out\">$(esc(output))</pre>")
        title == "A forest plot layout" && println(io, "<p>With CairoMakie loaded, the same fit draws the figure. This is the figure that code produces (drawn once when the page was written):</p><pre class=\"code\">using CairoMakie\nforest(fit; file = \"forest.png\")</pre><p><img src=\"assets/getting-started-forest.png\" alt=\"Forest plot of the six invented studies and the random-effects estimate, drawn by forest(fit) in Julia\" style=\"max-width:100%\"></p>")
        haskey(READING, title) && println(io, "<p class=\"reading\"><strong>Reading this.</strong> ", READING[title], "</p>")
    end
    cp(joinpath(ROOT, "assets", "getting-started-forest.png"), joinpath(BUILD, "assets", "getting-started-forest.png"); force = true)
    write_page!("getting-started.html", "Getting started", String(take!(io)))

    # examples
    nex = examples_pages!()

    # analyses, function map, features, tips, cheat sheet (from content-shared)
    ncontent = content_pages!(write_page!, BUILD, warn!)
    # section 9 of the three-way page: the evidence groups of the two versions side by side (shared/cross.json)
    haskey(PAGES_RAW, "three-way.html") && (PAGES_RAW["three-way.html"] = replace(PAGES_RAW["three-way.html"], THREE_WAY_EVIDENCE =>
        replace(plain(cross_table_html()), "<h2>Python and Julia compared</h2>" => "<h2 id=\"9-evidence-groups-the-python-record-beside-the-julia-record\">9. Evidence groups: the Python record beside the Julia record</h2>")))
    println("content pages: ", ncontent)

    # news
    news_pages!()
    # pointers both ways between pages that overlap, and the superseded note
    let pairs = [("plots/gosh.html", "plots/gosh-plot.html"), ("plots/labbe.html", "plots/labbe-plot.html"), ("plots/orchard.html", "plots/forest-plot-orchard-style.html"),
                 ("notes/model-selection-with-glmulti.html", "notes/model-selection-with-glmulti-and-mumin.html"), ("plots/funnel.html", "plots/funnel-plot-with-limit-estimate.html"),
                 ("plots/funnel.html", "analyses/funnel-asymmetry-magnesium.html"), ("updates.html", "news.html")]
        see(from, to) = "<p class=\"small see-also\">See also the other page on this topic: <a href=\"" * relpath(to, dirname(from) == "" ? "." : dirname(from)) * "\">" * esc(PAGE_TITLES[to]) * "</a>" * (PAGE_TITLES[to] == PAGE_TITLES[from] ? " (a second worked example)" : "") * ".</p>"
        for (a, b) in pairs, (x, y) in ((a, b), (b, a))
            (haskey(PAGES_RAW, x) && haskey(PAGES_RAW, y)) || (warn!("see-also pair missing: $x / $y"); continue)
            PAGES_RAW[x] = replace(PAGES_RAW[x], "</h1>" => "</h1>" * see(x, y); count = 1)
        end
        old, new = "notes/rma-vs-lm-and-lme.html", "notes/rma-vs-lm-lme-lmer.html"
        if haskey(PAGES_RAW, old) && haskey(PAGES_RAW, new)
            PAGES_RAW[old] = replace(PAGES_RAW[old], "</h1>" => "</h1><div class=\"notice\"><p><strong>This note is superseded.</strong> Please use <a href=\"rma-vs-lm-lme-lmer.html\">" * esc(PAGE_TITLES[new]) * "</a>.</p></div><script>setTimeout(function(){location.replace(\"rma-vs-lm-lme-lmer.html\")}, 4000)</script>"; count = 1)
        end
    end

    # home
    home!(exports, nfun, ntype, ndoc, nmeas, nloose, nnv)

    # assets
    isfile(PYCSS) && cp(PYCSS, joinpath(ROOT, "assets", "site.css"); force = true)
    isfile(joinpath(ROOT, "assets", "site.css")) || warn!("assets/site.css missing and the Python builder's file does not exist: $PYCSS")
    cp(joinpath(ROOT, "assets", "site.css"), joinpath(BUILD, "assets", "site.css"); force = true)
    cp(joinpath(ROOT, "assets", "extra.css"), joinpath(BUILD, "assets", "extra.css"); force = true)
    cp(joinpath(ROOT, "assets", "documenter-like.css"), joinpath(BUILD, "assets", "documenter-like.css"); force = true)   # the stylesheet the pages use
    cp(joinpath(ROOT, "assets", "copy-code.js"), joinpath(BUILD, "assets", "copy-code.js"); force = true)   # copy buttons on code blocks (every page loads it)
    stylesource = isfile(PYCSS) ? "copied from the Python builder ($PYCSS)" : "vendored copy docs-port/assets/site.css (Python builder file not found at build time)"

    tree = nav_tree()
    build_note = "Generated on $(BUILD_DATE) with Julia $(VERSION) by this site's own generator script (it does not use Documenter.jl)."
    SITE_URL = rstrip(get(ENV, "METAFOR_SITE_URL", "https://itchyshin.github.io/Metafor.jl"), '/')
    for (p, body0) in PAGES_RAW
        body = public_words(p, body0)
        PAGES[p] = local_commits_html(superscripts_html(fill_src_links(page_shell(PAGE_TITLES[p], body, tree, p; notice = banner("../"^count(==('/'), p)), footer = SITE_FOOTER, build_note = build_note))))
        # evidence pages are indexed: a canonical link in the head, no noindex
        (startswith(p, "r-check/") || p == "index.html") && (PAGES[p] = replace(PAGES[p], "</head>" => "<link rel=\"canonical\" href=\"$(SITE_URL)/$(p)\">\n</head>"; count = 1))
    end
    write(joinpath(BUILD, "sitemap.xml"), "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<urlset xmlns=\"http://www.sitemaps.org/schemas/sitemap/0.9\">\n" * join(["<url><loc>$(SITE_URL)/$(p)</loc></url>\n" for p in sort(collect(keys(PAGES)))]) * "</urlset>\n")
    write(joinpath(BUILD, "assets", "search-index.js"), search_index_js(tree))
    for (p, h) in PAGES
        out = joinpath(BUILD, p); mkpath(dirname(out)); write(out, h)
    end
    ebn = Dict{String,Any}()
    for e in exports
        st = status_of[e.name]
        ev = st == :measured ? measured[e.name] : st == :loose ? loose[e.name] : nothing
        ebn[e.name] = ev === nothing ? Dict("status" => string(st), "status_label" => STATUS_LABEL[st], "group" => "", "group_id" => "", "rcases" => "", "result" => "", "gaps" => "", "who" => "", "source_tag" => "", "lines" => String[]) :
            Dict("status" => string(st), "status_label" => glabel(e.name), "group" => ev.title, "group_id" => ev.id, "rcases" => ev.rcases, "result" => ev.julia, "gaps" => ev.gaps, "who" => "", "source_tag" => ev.source, "lines" => String[])
    end
    open(joinpath(BUILDDIR, "evidence-by-name.json"), "w") do f; JSON.print(f, ebn, 1); end
    write_label_summary(exports, measured, loose)
    open(joinpath(BUILDDIR, "exports.tsv"), "w") do f
        for e in exports; println(f, e.name, "\t", "reference/", fname(e.name, e.istype), "\t", e.isfun ? "function" : e.istype ? "type" : "other", "\t", something(e.isfun ? primary_topic(e.name) : nothing, "")); end
    end
    open(joinpath(BUILDDIR, "topics.tsv"), "w") do f
        for t in sort(collect(keys(RD))); println(f, t, "\t", "reference/", topic_file(t)); end
    end
    # names of the package that are aliases of exported types (e.g. RmaAny = Union{...}): Usage may show them
    open(joinpath(BUILDDIR, "type-aliases.txt"), "w") do f
        for n in names(M; all = true)
            isdefined(M, n) || continue; v = getfield(M, n)
            startswith(string(n), "#") && continue
            try (v isa Type && !(n in names(M)) && (v isa Union || nameof(v) != n)) && println(f, n) catch; end
        end
    end
    # the live signatures, for check.jl (it compares every Arguments table with them)
    open(joinpath(BUILDDIR, "live-args.json"), "w") do f
        JSON.print(f, Dict(n => Dict("args" => [Dict("name" => a.name, "kind" => string(a.kind), "default" => a.default) for d in ds for a in d.args if !is_internal(a.name)],
                                     "kwkeys" => unique([k for d in ds for k in d.kwkeys if !is_internal(k)]),
                                     "usage" => [usage_line(n, d) for d in ds]) for (n, ds) in LIVE), 1)
    end
    unique!(CONTRADICTIONS)
    for c in CONTRADICTIONS; warn!("argument marked not available but present in the live signature: " * c); end
    for (key, _, _) in vcat(POLISH_RULES, POLISH_GENERIC)   # a wording rule that matches nothing has gone stale
        get(POLISH_HITS, key, 0) == 0 && warn!("polish rule never matched: " * first(key, 80))
    end
    println("pages written: ", length(PAGES), " (examples: ", nex, ")")
    nwith = count(e -> e.isfun && primary_topic(e.name) !== nothing, exports)
    println("R help topics: ", length(RD), " rendered (", length(RD) - length(standalone), " on function pages, ", length(standalone), " on pages of their own); functions with a topic: ", nwith, ", without: ", nfun - nwith, "; R names filled in from the help pages: ", naug)
    println("functions without a topic: ", join(sort([e.name for e in exports if e.isfun && primary_topic(e.name) === nothing]), ", "))
    println("exports: ", length(exports), " (functions ", nfun, ", types ", ntype, "); with docstring: ", ndoc, "; without: ", length(exports) - ndoc)
    println("evidence: measured ", nmeas, ", group member not itemised ", nloose, ", NOT VERIFIED ", nnv, ", NO R COUNTERPART ", nnorc)
    println("stylesheet: ", stylesource)
    open(joinpath(BUILDDIR, "gen-summary.txt"), "w") do f
        println(f, "pages ", length(PAGES)); println(f, "exports ", length(exports)); println(f, "functions ", nfun); println(f, "types ", ntype)
        println(f, "docstrings ", ndoc); println(f, "measured ", nmeas); println(f, "loose ", nloose); println(f, "notverified ", nnv); println(f, "norcounterpart ", nnorc)
        println(f, "stylesheet ", stylesource); println(f, "warnings ", length(WARNINGS)); println(f, "notes ", length(BUILD_NOTES))
        for w in BUILD_NOTES; println(f, "NOTE ", w); end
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
    println(io, "<div class=\"notice\"><p><strong>Not available is not Not verified.</strong> Not available means the feature does not exist in Julia yet; Not verified means it exists but no comparison with R is on record.</p></div>")
    # each item: (what is different, what this means for you, original wording)
    sections = [
        ("Location-scale models (rma.ls) and R's optimiser", "Location-scale models let the heterogeneity, and not only the average effect, depend on moderators. R fits them with an optimiser called nlminb.", [
            ("For location-scale models, one scale coefficient in a test case differs a lot from R: -37.2 in Julia against -24.2 in R.",
             "In that case R's optimiser stops on a flat likelihood (the data hardly distinguish between nearby settings), so the two answers differ; the report does not say which is closer to the truth. Until this is resolved, check any rma.ls result against R. The identity link, optbeta and randhet are available with the default optimiser nlminb and agree with R on fresh test cases; with other optimisers they raise a not-implemented error. This case is from an older record than the translation of nlminb, and boundary fits where R's nlminb stops and Julia converges remain open.",
             "rma.ls: alpha2 -37.2 vs R -24.2 (relative 0.54); R's nlminb stops on a flat likelihood (older record). Since then: link identity, optbeta and randhet are implemented and were checked against fresh R output (24 calls, JLFIX12-VERIFY)."),
            ("For location-scale models, the upper confidence limit of one scale coefficient is 2.3535 in Julia and 2.3114 in R (about 1.8% apart).",
             "The difference is small, but intervals from rma.ls may not match R exactly.",
             "confint for rma.ls ML/REML: upper bound 2.3535 vs R 2.3114 (relative 1.8e-2)."),
            ("Permutation tests and likelihood profiles for location-scale models match R less closely: permutation p-values are up to 14% off ($(evx("permutest_ls").passes) of $(evx("permutest_ls").cases) test cases matched), and for profiles the older record had $(evold("profile_ls").passes) of $(evold("profile_ls").cases) cases matched, with one log-likelihood of -70.2 against R's -22.5 at an extreme setting; a fresh run of 4 December matched $(evx("profile_ls").passes) of $(evx("profile_ls").cases) cases (the default grid built from the numerical standard error can differ from R's by about 2e-4; every case with an explicit grid matched).",
             "Do not rely on permutest or profile for rma.ls without checking against R.",
             "permutest.rma.ls: p-values up to 14% off. profile.rma.ls: log-likelihood -70.2 vs R -22.5 at extreme alpha."),
            ("R's optimiser nlminb has been rewritten in Julia (30 November) and equals R's bit for bit on 2,344 test problems; rma_mv and the location-scale models use it by default, and selmodel can use it.",
             "Results can still differ from R's where R's own result depends on the last bits of the objective: when nlminb stops with singular or false convergence (code 7 or 8) in rma_mv, Julia retries with another optimiser and warns, where R may stop with an error.",
             "The Julia translation of nlminb (the routine DRMNF of the Fortran library that R's nlminb() calls) was added on 2026-11-30; it closes the gaps of the earlier optimiser. Deliberate difference (COMPATIBILITY.md): codes 7 and 8 in rma_mv."),
            ("Confidence intervals of type GENQ and the GENQM estimator use a translation of the farebrother algorithm of the R package CompQuadForm, which could not be compared with R (CompQuadForm is not installed in the R used).",
             "They run, but nobody has checked them against R; treat GENQM results as not verified.",
             "Translation of CompQuadForm::farebrother in src/port/rma_uni.jl; GENQM could not be run in R (JLFIX6-VERIFY, JLFIX7-VERIFY).")]),
        ("Multilevel and multivariate models (rma.mv)", "", [
            ("In the older record multilevel model fits agreed with R in most full-fit test cases ($(evold("rma_mv").passes) of $(evold("rma_mv").cases) matched)$(evx("rma_mv").ev.id == "rma_mv" ? "" : "; a fresh run of 4 December matched $(evx("rma_mv").passes) of $(evx("rma_mv").cases) cases (fits and the result methods applied to them; the cases that did not match are listed on the Verification page)"). The older report gives relative differences (fractions of R's value) in p-values and tau^2 (the between-study variance) where R's optimiser stops short; the sizes are in the details below. $(has_tolerance(evx("rma_mv").ev) ? "The fresh run records its tolerance, $(tol_cell(evx("rma_mv").ev)) (Verification page); the older record gives none, so its figures such as 9e-4 are sizes of differences, not tolerances." : "No tolerance is recorded for rma_mv (the Tolerance column on the Verification page says not recorded); the figures such as 9e-4 are sizes of differences, not tolerances.")",
             "A relative difference of 9e-4 in a p-value of 0.05 is about 0.00005 in absolute terms. That only matters if the p-value sits right at a cut-off such as 0.05, but it does mean results are not guaranteed to match R digit for digit.",
             "Full fits agree with R to 1e-6 to 1e-4 in p-values and tau2 where R's nlminb stops short; berkey and kon optimizer cases up to 9e-4 in p-values."),
            ("Some spatial and unstructured-covariance multilevel models either fail to converge or reach a different answer than R.",
             "If you use rma_mv with spatial structures or some unstructured covariance structures, compare with R and expect a convergence error in some cases. The default optimiser nlminb and R's own optim methods (Nelder-Mead, BFGS and CG) are translations of R's routines; every other optimiser name in the rma_mv help (for example ucminf, dfoptim, BB) is accepted but runs a BFGS substitute with a Newton polish, so asking for ucminf works but does not run R's ucminf, and results can differ from R's. A spatial fit where R stops with 'convergence = 1' stops in Julia with a message that lacks those words.",
             "sp-SPGAU and two-UN-HCS differ because R stops at a worse optimum; the Julia port raises a convergence error on two-UN-HCS. sp-SPLIN: R's nlminb fails and Julia errors like R. ucminf is not ported."),
            ("The printed text of an rma_mv result equals R's for every structure, including struct=\"GEN\" (random slopes), GDIAG and the spatial structures (6 fresh fits, also with digits=3). Two things differ for GEN fits: predict() returns prediction-interval bounds where R returns none, and ranef() has another layout than R's list of data frames. Phylogenetic structures are not available (R 5.3-4 has them commented out). Older notes listed hatvalues for rma_mv as not done; the 1 December ledger lists it as Done (reestimate=TRUE needs rtol 1e-4).",
             "You can fit multilevel models and print them as in R. If your model needs a phylogenetic structure, use R for now. hatvalues on rma_mv fits is listed as Done in the 1 December ledger (older records disagreed).",
             "Open (current ledger): GEN predict intervals and ranef layout, real sparse algebra, optbeta with cvvc, interaction() in random, optimisers other than nlminb and R's optim methods; vccon, optbeta, lambda1/lambda2, nearpd, restart and beta= are ported and verified; print of GEN, GDIAG and spatial fits verified (JLFIX14-VERIFY)."),
            ("rma_mv does not implement phylogenetic structures, interaction() and other calls in random (only factor() works), or optbeta together with cvvc. The arguments optbeta, vccon, lambda1, lambda2, nearpd, restart and beta are ported and agree with R on fresh cases.",
             "If you need a phylogenetic structure, use R for now.",
             "ledger: optbeta, vccon, nearpd, restart, lambda1/lambda2 verified (JLFIX12-VERIFY); the docstring of rma_mv was corrected in JLFIX14 (it now lists them as available and names phylogenetic structures and calls other than factor() in random as not implemented)."),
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
            ("Measures RR, RD, PR and PLN work and agree with R within 1.1e-7 on fresh fits; two small differences remain for CM.EL and RD (below). Of the older test cases for the methods, $(glmm_notimpl()) were recorded as not implemented (update(), study labels and support for the emmeans package, called emmprep); update() and emmprep() work since (update() is compared with R field by field; emmprep() with emmeans() has its own comparison, where one case differs, from the rma.glmm fit itself). The older cases on study labels were not run again.",
             "You can call update() on a Julia rma_glmm fit, and emmprep() followed by emmeans() (the reference grid and marginal means only; no contrasts). RR, RD, PR and PLN (marked experimental in R) were compared with R on fresh fits. The standardised moderator of an RD fit is computed as R's scale() does, so the warnings equal R's (for R's reference BLAS). Two differences remain: (a) CM.EL fitted by maximum likelihood is fragile when the heterogeneity is near zero: for dat.hahn2001, dat.nissen2007 and dat.hine1989 Julia and R differ in whether the fit stops, and R itself differs between a Mac and an x86-64 Linux machine; (b) for RD with an integer moderator on dat.dorn2007 Julia gives one extra warning from its mixed-model engine that R does not give. The warning that the standard errors of a CM.EL maximum-likelihood fit look unusually small or large is issued as in R.",
             "RR, RD, PR and PLN work (9 fresh fits within 1.1e-7 of R; JLFIX12-VERIFY); the CM.EL ML warning and the scale() of the moderator are fixed and independently verified (JLFIX14-VERIFY); open: CM.EL ML near tau2 = 0, dorn2007 extra lme4 warning. For the methods, 36 older cases were recorded as not implemented (update, labels, the emmprep class); update and emmprep work since.")]),
        ("Selection models, permutation tests, robust standard errors and bias tests", "", [
            ("Selection-model fits (selmodel) can use type=\"stepcon\" (a translation of Rsolnp); the optimizers nloptr, alabama and constrOptim.nl are not available. Only numDeriv is used for the Hessian. The older record (27 November, with $(evold("selmodel").cases) test cases; the Verification page now shows the fresh run instead) counted $(selmodel_notported()) of them as not available because it also listed Nelder-Mead and nlminb, which are available since; the 1 December ledger counts 2 (the stepcon cases, whose old oracle was made without Rsolnp; stepcon is fitted since JLFIX15).",
             "The other cases of that older record are matched in the ledger (all but those 2).$(evx("selmodel").ev.id == "selmodel" ? "" : " A fresh run of 4 December, with other cases, matched $(evx("selmodel").passes) of $(evx("selmodel").cases); the cases that did not match are listed on the Verification page.") With subset= the standard error of beta can differ from R's by about 1.5e-4 relative; a check showed that R's own Hessian is unstable there.",
             "selmodel: type stepcon is fitted since JLFIX15 (Rsolnp translation; ridge fits can differ from R by up to 1.6e-2, R is unstable there); nloptr, alabama and constrOptim.nl are not available."),
            ("In one robust-variance test case the matrix is almost singular (it cannot be reliably inverted). R reports an error there, and Julia's check lands on a slightly different value.",
             "This is one unusual test case, and the two behave slightly differently there.",
             "robust: one rcond tie on a singular matrix (CR3 case) is reproduced as a different error threshold."),
            ("as.data.frame for vif results has no Julia version.",
             "Use vif(table = true) to get the table.",
             "as.data.frame.vif.rma has no Julia version; vif(table=true) gives the table (diagnostics export notes)."),
            ("These have no comparison with R yet (NOT VERIFIED): the printed text of robust, selmodel and trimfill results; confint for selection-model fits; and the profile options pred, blup and time. (The printed text of rma.mv and matreg results is available and counted Done in the 1 December ledger.)",
             "Where the feature exists, it may well be right, but nobody has checked it against R.",
             "Older record: not covered by any oracle: print and summary text for rma.mv, matreg, robust, selmodel and trimfill; confint.rma.uni.selmodel; profile options pred, blup and time. Since then rma.mv, matreg and confint.rma.uni.selmodel were compared with R and are Done.")]),
        ("Effect sizes and helpers", "", [
            ("Assigning a column of an escalc() result into a DataFrame (df.yi = x.yi) stores a copy. A CategoricalArray column keeps its level order, which is used like the levels of an R factor; an ordered one gets polynomial contrasts.",
             "Changing or sorting the DataFrame does not change the escalc result. One known limit: a CategoricalArray column assigned that way is still shared, so changing it in place also changes the source.",
             "Behaviour of the working copy of 8 December 2026, checked by tests of this package that were run with CategoricalArrays installed; the limit is open."),
            ("The tetrachoric correlation (RTET) agrees with R to about 0.000000002 on an Apple-silicon (arm64) Mac, and the comparison was only made on that kind of machine.",
             "R on that hardware uses a combined multiply-and-add instruction, and the Julia code copies it. On other computers (Intel, Windows) the answers may differ in the last digits; that was not measured. On the machine tested the difference is far below anything that would change a conclusion.",
             "RTET agrees with R to 2e-9, on the same arm64 machine only. R on arm64 uses fused multiply-adds and the tetrachoric and conv_2x2 ports mirror them."),
            ("conv.fivenum methods qe, bc, mln and blue (estmeansd, metaBLUE) are translated and were compared with R. Methods qe, bc and mln are in the optional add-on package MetaforEstmeansd, which must be loaded; blue needs no add-on.",
             "blue, bc and mln agree to 4e-15, qe to 6.8e-8 (relative).",
             "conv.fivenum qe/bc/mln/blue translated; blue/bc/mln to 4e-15, qe to 6.8e-8 (JLFIX15-VERIFY)."),
            ("The fresh reference run of escalc covers $(escalc_measures_run()) of the effect-size measures the Julia version accepts, with the option variants listed on the Verification page. The older record covered about 40 of 90 measures.",
             "The measures that were not run have no comparison with R yet.",
             "Fresh run of 4 December 2026: $(evx("escalc_fresh").ev.rcases). Older record: MORNING.md describes escalc coverage as 'about 40 of 90 measures'."),
            ("For matreg (regression from a correlation matrix), print, summary, confint and predict are available as matreg_print, matreg_summary, matreg_confint and matreg_predict (and by show at the console). They were not in the first record and are counted Done in the 1 December ledger.",
             "Use them as you would in R; the AIC and BIC functions are called matreg_AIC and matreg_BIC.",
             "matreg: print, summary, confint and predict were not ported in the older record; they are ported now (Done in the 1 December ledger).")]),
        ("Fit statistics", "", [
            ("df_residual of rma_mv fits equals R's, also with beta= (k minus the number of estimated coefficients; checked on 6 fresh fits). In the older R 5.3-4 cross-check on simulated data it had failed in 2 checks because the result lacked a field it needed; that is fixed. One fitted value of an rma_mv ML fit differs from R at about 1e-10 relative.",
             "You can use df_residual for multilevel models.",
             "Older R 5.3-4 cross-check (simulated data): 3 failures, df_residual for rma.mv fits (2 checks) and one fitted value of an rma.mv ML fit (2.9e-8 relative). Fixed since (JLFIX14, JLFIX14-VERIFY); the fitted-value difference is about 1e-10 in the full run."),
            ("AIC accepts R's argument k (the penalty per parameter) but does not use it: the penalty is always 2, as the AIC help text says.",
             "AIC(fit; k = ...) with any other k does not give R's result. For a penalty of log(n) per parameter use BIC, or compute the value yourself from logLik.",
             "AIC help text: k: accepted for compatibility with R but not used; the penalty is always 2.")]),
        ("Plots", "", [
            ("The reports record that Julia's plot code makes the same sequence of drawing steps as R. No finished figure was compared with R's on this site, and nothing here was re-measured.",
             "Do not assume a Julia plot looks like R's. The picture is re-drawn, not copied pixel by pixel, and no figure has been compared by eye or by pixels.",
             "The comparison with R is of recorded graphics-call traces, not of pixels. Rendering is a re-draw."),
            ("Two plot calculations differ from R by about 1e-10 (1.3e-10 for llplot with odds ratios and 3.7e-11 for forest.mods2; the older records give no tolerance for the plot comparisons, so it is not stated whether either counts as matched; the plot groups measured again on 3 and 4 December state their tolerance on the Verification page); a free funnel of a multilevel model differs by 2.5e-8. The envelope of normal Q-Q plots (qqnorm) and random-subset GOSH plots are available since these records were made.",
             "The tiny differences are unlikely to matter for a picture. qqnorm(fit) draws R's default envelope with R's random-number generator (checked on 6 fresh cases on an Apple-silicon Mac; on Linux the last bits of R's own random normal and smoother differ, about 1e-8), and gosh draws random subsets as R does (8 fresh runs equal R).",
             "llplot OR: 1.3e-10 (BiasedUrn rounding in R; 1.3e-12 in a later fresh check). forest.mods2: 3.7e-11 absolute (R's own fit is ill-conditioned). qqnorm envelope=TRUE and gosh random subsets were not ported in the older records and are ported since (second-person checks, 1 December ledger)."),
            ("Two reports disagreed on whether the multi-panel plots and the radial plot are ready: the plot notes said they were fixed on 2026-11-27, but a later summary still listed them as not ready to ship. A drawing check of 2026-12-17 settles it for radial() and plot_infl(): every recorded case that R draws is also drawn in Julia (radial 42 cases, plot_infl 24 cases, labbe 49 cases), the number of panels equals the number of plot() calls R made, and the stacked-fraction labels of radial are typeset. The check is a drawing check of re-drawn figures, not a pixel comparison with R. plot_rma() and gosh() were not part of this check: their labels rest on fresh records that compare the graphics calls only, and the 2026-11-27 conflict was not examined for them.",
             "radial() and plot_infl() are no longer listed as unfinished; their figures are re-drawn, not copied pixel by pixel. No drawing check has been made for plot_rma() and gosh(); their pages show the label of their records, which compare graphics calls and not finished figures (see the Plots page).",
             "The Julia multi-panel renderer and radial plot were reported as fixed (2026-11-27) and, in a later summary, as not yet ready to ship. Drawing check of 2026-12-17 (CairoMakie, every non-error recorded case of radial, plot_infl and labbe): all draw, panels equal R's plot() calls, stacked-fraction labels typeset (owner ruling of 2026-12-17: the carried limit of radial and plot_infl is lifted). plot_rma and gosh were not part of the check.")]),
        ("Influence functions (outlier and leave-one-out checks)", "", [
            ("There are two versions of the influence functions (leave1out, hatvalues, rstandard, rstudent, influence, cooks_distance and dfbetas). The ones you get under these names are the earlier versions. A newer set matched R in $(evold("influence_family").passes) of $(evold("influence_family").cases) test cases in an older record, but it is not exported, so that older match says nothing about what you get when you call these names. A fresh run of 4 December compared the exported functions themselves with R 5.3-4: $(fresh_infl_counts()). Not every case matched; the unmatched cases are listed on the Verification page.",
             "The exported functions are now measured against R by their own groups (the Verification page lists them, with the cases that differ: for example, fits with an uncentred year moderator, where the differences are between about 1e-9 and 1e-7 and R's own result is poorly conditioned, and calls with na.action = na.fail, where R stops with an internal error and Julia does not). The one worked example on record is also the leave1out BCG example on the Examples page, which agrees with R to about $(@sprintf("%.0e", maxdiff(JSON.parsefile(joinpath(ROOT, "examples", "leave1out-bcg.json"))))) (its largest recorded absolute difference). If you use these diagnostics to find outliers, read the unmatched cases for your kind of model, especially rma_mv. Which set becomes the default is still undecided.",
             "Julia exports the first set of leave1out, hatvalues, rstandard, rstudent, influence, cooks_distance and dfbetas (written with the univariate models). The second set (446 of 446 against R in the older record, written with the other diagnostics) is in the unexported InfluenceFamily module. The second set was chosen; Julia's switch to it was rolled back because plot.infl and older tests read results shaped like the first set. Decision still open. Fresh run of the exported functions: 4 December 2026."),
            ("In the newer set, the study ids of a model fitted on a subset of studies come out wrong (1, 2, 3 where 1, 3, 4 are expected), and the notes list a print method for leave1out results as missing (the leave1out example on this site does print a table).",
             "Check the ids when you use influence diagnostics on a subset fit.",
             "In the second set, the influence ids for a subset fit are wrong (got 1,2,3, want 1,3,4), and there is no print method for leave1out results.")]),
        ("Known differences from R: seeds, one R fault and one badly scaled model", "Three cases where the same call gives another number than you might expect from R, with the reason. The second and third were checked by independent recalculation against exact arithmetic (4 December 2026).", [
            ("Seeding a permutation test: set_seed(s) followed by permutest(x) and permutest(x; seed = s) draw different permutations. R does the same: set.seed(s); permutest(x) and permutest(x, seed = s) differ from each other.",
             "To reproduce R's set.seed(s); permutest(x), call set_seed(s) and then permutest(x). To reproduce R's permutest(x, seed = s), call permutest(x; seed = s). The reason is in R: permutest first draws one runif() value from the current stream to make a seed, and with seed = s it then re-seeds with s, so the two forms start from different seeds. Julia follows both paths with its own copy of R's generator. Checked side by side on the BCG data (rma with moderator ablat, 1000 permutations, s = 1234): the p-values of the moderator test are 0.011 for the first form and 0.005 for the second, in R 5.3-4 and in Julia alike. An AbstractRNG passed as rng uses Julia's own generator and does not reproduce R's draws. With neither set_seed nor seed, the stream is seeded from the clock, as in R, so the result is not reproducible.",
             "R: permutest.rma.uni draws seed <- as.integer(runif(1) * 2e9) before it looks at the seed argument. Julia: set_seed (R's Mersenne-Twister, seed scrambling and Rejection sampling) and the seed keyword of permutest. Side-by-side run of 4 December 2026, R metafor 5.3-4: set.seed(1234); permutest(res) gives QMp 0.011, permutest(res, seed = 1234) gives QMp 0.005; Julia gives the same two values."),
            ("The Wald-type test for heterogeneity of rma.glmm with model CM.EL: R's default value is an R fault, and Julia does not copy it. On the BCG data R prints 268.45; the exact value is 163.0895, and Julia returns 163.0895.",
             "R computes this statistic from a Hessian obtained by numerical differentiation (numDeriv, with metafor's setting r = 16). For coefficients close to zero that setting gives a step of about 5e-8, which is too small, so the Hessian is noisy. R's value even changes with the order of the studies (from 177.6 to 275.0 on the same data). With control = list(hessianCtrl = list(r = 4)) R gives 163.0902, and with r = 2 it gives 163.0895. If you compare a Julia CM.EL fit with R, set hessianCtrl in R as above first; Julia should be compared with R at r = 4. On the Verification page this case is still counted as not matched, because that record compares with R's default call; no status label was changed.",
             "Independent check of 4 December 2026 (scripts cmel_hess.R and cmel_indep.R; R 4.6.0, metafor 5.3-4, numDeriv 2016.8-1.1): exact analytic Hessian and a 256-bit finite-difference Hessian both give 163.0894 to 163.0895; R default (r = 16) 268.4537; r = 4 163.0902; r = 2 163.0895; study order changes R's default value between 177.6 and 275.0."),
            ("A meta-regression on ablat and year with year not centred (BCG data) is badly scaled: the condition number of X'WX is about 2.8e11 for a fixed-effect fit and 2.2e11 with REML weights, in R and in Julia alike (the design matrix X itself: 4.96e5). Results therefore differ between R and Julia in the last digits.",
             "Centre year (for example year minus its mean) before fitting, in Julia and in R; the model is then better scaled and the intercept refers to the mean year. Without centring: measured against an exact reference computed with 100 digits, for fixed-effect and DL fits Julia is closer to the exact answer than R on predictions, confidence-interval bounds and hat values (the largest relative error in R is 3.4e-10 for predictions and 1.9e-9 for upper confidence bounds; in Julia 2.2e-11 and 1.3e-10, about 15 times smaller). This does not hold for REML fits: there R is nearest to exact on coefficients and variances, and Julia reproduces R's rounding. Julia itself carries an error of up to about 2e-10 on bounds that lie near zero. Two plot cases with this model (a forest polygon and a regplot polygon, DL fits) sit just above the 1e-9 tolerance on the Verification page and stay counted as not matched; no tolerance was changed.",
             "Independent check of 4 December 2026 (exact reference with 100-digit arithmetic). Condition number of X'WX: about 2.8e11 (FE weights), 2.2e11 (REML weights); of X: 4.96e5. FE and DL fits, largest relative error against exact: R 3.4e-10 (pred), 1.9e-9 (ci.ub); Julia 2.2e-11 and 1.3e-10. REML: R nearest on coefficients and variances; Julia reproduces R's rounding.")]),
        ("Project status", "", [
            ("The project's internal release checklist has not been signed off, and many of the check scripts for it are not written yet.",
             "This is a developer checklist. It means the package has not yet passed its own release checks, which is why this is an early preview.",
             "No release gate is marked met and many gate scripts are unwritten (MORNING.md section 1)."),
            ("Some of the automated tests only report a total number of failures, not which tests failed, so the counts quoted for the univariate-model methods and print output could not be itemised.",
             "Those counts come from the project's notes rather than from a test run that can be listed line by line.",
             "Several Julia suites print aggregate failures, so the counts for the univariate-model methods and print output come from the developers' own reports only."),
            ("Some early tests still check that a feature is \"not implemented\" when it now is, and three diagnostics test files need updating.",
             "These are developer to-do items about the tests; they do not change results you compute.",
             "Some older tests still assert 'not implemented' for things now implemented; three Julia test files for the diagnostics need updating to the merged layout."),
            ("Whether datasets are shipped is not decided yet: the default data folder of read_metadat is not part of the repository, and dataset licences are not yet settled.",
             "You export a dataset from R yourself and load it with read_metadat (see the Examples page).",
             "Whether datasets are shipped is not decided yet. Dataset licences are unresolved (MORNING.md section 8). read_metadat loads a CSV export that the user supplies."),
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
    println(io, "<h2>Changelog</h2><p>This package has not been released yet; these are development notes, dated from the project's records. What you can do now: fit random- and mixed-effects models, compute effect sizes, get forest-plot layouts, fit multilevel models and run bias tests (see <a href=\"getting-started.html\">Getting started</a>). What does not work yet is on the <a href=\"limitations.html\">Limitations</a> page.</p>")
    println(io, """<ul>
<li><strong>2026-11-26 (night).</strong> The first five groups of work wrote the Julia code and reference test suites: effect sizes and reshape, univariate models and result methods, plots, diagnostics, bias, robust, profile, selmodel and permutest, rma.mv, vcalc and matreg.</li>
<li><strong>2026-11-27.</strong> The second to sixth groups of work were merged into <code>Metafor.jl</code>, giving 205 exported names at the time of the merge (the current build has $(NEXPORTS[])). The sixth group added rma.glmm methods, utilities and the dataset loader.</li>
<li><strong>2026-11-27.</strong> Plots: the plot notes say the Julia renderer now lays out multi-panel plots and that the radial plot was fixed except for stacked fractions. A later project summary still lists the multi-panel figures and the radial plot as not ready to ship. The two statements conflict, and this site cannot settle which is right; treat these plots as unconfirmed (see <a href="plots.html">Plots</a>). Settled for <code>radial()</code> and <code>plot_infl()</code> on 2026-12-17 (entry below); not examined for <code>plot_rma()</code> and <code>gosh()</code>.</li>
<li><strong>2026-12-17.</strong> Plots: a drawing check settles the 2026-11-27 conflict for <code>radial()</code> and <code>plot_infl()</code> (every recorded case that R draws is drawn in Julia, the panels equal R's <code>plot()</code> calls, the stacked-fraction labels of radial are typeset; a drawing check, not a pixel comparison). They are no longer listed as unconfirmed; <code>plot_rma()</code> and <code>gosh()</code> were not part of the check (their pages show the label of their records, which compare graphics calls only). <code>labbe()</code>: R's own legend fault for an <code>lty</code> of length 3 or 4 with <code>legend = TRUE</code> (8 of 13 live-R calls) is not copied (see <a href="reference/labbe.html">labbe</a>).</li>
<li><strong>2026-12-19.</strong> Location-scale fits (<code>rma_uni</code> with <code>scale</code>, R's <code>rma.ls</code>): on macOS arm64 these fits follow R's order of arithmetic by default (<code>METAFOR_LS_VECLIB=0</code> opts out), and the comparisons with R were run again with it. 76 set-aside entries for cases that now match R were retired (46 of the set-aside list, 30 of the R-noise list); each has a table row showing that the case failed in the earlier run and matches in the rerun. Labels that rest on this default carry a macOS notice (see <a href="verification.html">Verification</a>). The <code>dat.bcg</code> CM.EL fit of <code>rma_glmm</code> that the ruling of 16 December 2026 covers is now also set aside where it is read through <code>vcov</code>, <code>summary</code> and <code>predict</code>. The record of the printed <code>print</code> and <code>summary</code> texts now states its tolerance (equal strings), which moves <code>SummaryRma</code> and <code>SummaryRmaX</code> to Measured. Selection models: <code>selmodel</code> and <code>RmaUniSelmodel</code> went back to Partly matches R, because one failing case (<code>confint</code> on a negative-exponential-power model, where R returns NA) awaits a decision.</li>
<li><strong>2026-11-27.</strong> Univariate models: switching the exported influence functions to the newer set was tried and rolled back, and a broken test of an exact multivariate-normal probability calculation (pmvnorm) was replaced. A finding for later work: a root-finding step used in one p-value calculation (uniroot) should clamp its end values to plus or minus the largest representable number (DBL_MAX), as R does; this moved saddlepoint p-values by about 1e-6.</li>
</ul>""")
    println(io, "<h2>R metafor NEWS</h2><p>R's own changelog is on Wolfgang Viechtbauer's site: <a href=\"https://wviechtb.github.io/metafor/news/index.html\">metafor NEWS</a>. It describes the R package, not this package: not every item exists in the Julia version, so check <a href=\"limitations.html\">Limitations</a>.</p>")
    write_page!("news.html", "News", String(take!(io)))
end

# ---------------------------------------------------------------- home
npages(prefix) = count(p -> startswith(p, prefix) && !endswith(p, "/index.html"), keys(PAGES_RAW))   # pages of a section, without its index
function home!(exports, nfun, ntype, ndoc, nmeas, nloose, nnv)
    body = """
<h1>Metafor.jl</h1>
<p class="lead"><strong>metafor for Julia</strong> (the package <code>Metafor</code>) brings the R package <strong>metafor</strong> (version 5.3-4), developed by Wolfgang Viechtbauer, to Julia users. It follows R's functions, arguments and results closely, and is checked against real R output wherever a comparison exists.</p>
<p><strong>Status: early local preview.</strong> The package is called <code>Metafor</code>. It is not on Julia's package registry, so <code>Pkg.add("Metafor")</code> does not work yet. The source code is not published yet (publication is pending), so a clone of the public repository does not contain it. <a href="getting-started.html">Getting started</a> shows the commands that a reader with a copy of the project folder would run. Each page states what was compared with R and what was not.</p>
<h2>Manual outline</h2>
<ul class="outline">
<li><a href="getting-started.html">Getting started</a>: real calls, run when this site was built.</li>
<li><a href="analyses/index.html">Analysis examples</a> ($(npages("analyses/")) worked analyses) and <a href="examples/index.html">worked examples</a> ($(npages("examples/"))): the code, its output and how to read it, with the check against R on its own page.</li>
<li><a href="plots.html">Plots</a>: $(length(all_plot_specs())) plots in the gallery and $(npages("plots/") - length(all_plot_specs())) further plot pages, each with its code, how to read it and a link to the check against R.</li>
<li><a href="recipes.html">Recipes</a> and <a href="datasets.html">Datasets</a>: frequently needed tasks, and the 114 metadat datasets and how to load them in Julia.</li>
<li><a href="tips.html">Tips</a>, <a href="notes/index.html">Tips and notes</a>, <a href="help.html">Help</a>, <a href="faq.html">FAQ</a>, <a href="features.html">Features</a> and the <a href="function-map.html">Function map</a>.</li>
<li><a href="match-r.html">How closely we match R</a>: the scoreboard for Julia; <a href="three-way.html">R, Python and Julia compared</a>: the one page with all three side by side (nlminb, deliberate differences, known gaps, every worked page and every function).</li>
</ul>
<div class="also-available"><p><strong>Also available</strong></p><ul>
<li>R metafor, the original, by Wolfgang Viechtbauer: <a href="$(esc(site_links()["r"]["metafor_project"]))">metafor-project.org</a>, and <a href="https://wviechtb.github.io/metafor/reference/index.html">his reference pages for every R function</a> (each function page here links its own R page in the box "Same function elsewhere").</li>
<li><a class="xport" href="$(esc(site_base("python")))">The Python version of metafor, on its own site</a>.</li>
</ul></div>
<h2>Library outline</h2>
<ul class="outline">
<li><a href="reference/index.html">Reference</a>: all $(length(exports)) functions, result types and data types, grouped as in R's metafor manual.</li>
<li><a href="verification.html">Verification</a>: R cases, matches and measured gaps per function group; <a href="compared-with-r.html">Compared with R</a>.</li>
<li><a href="limitations.html">Limitations</a>: known gaps and what each means for you.</li>
<li><a href="news.html">News</a>: changelog of metafor for Julia, with a link to R's own NEWS.</li>
<li><a href="updates.html">Updates</a>: what changed, by date; <a href="credits-and-links.html">Credits and links</a>.</li>
</ul>
<h2>What is in this build</h2>
<ul>
<li>$(length(exports)) named items you can call in all: $(nfun) functions and $(ntype) types. The $(ntype) types are $(ntype - count(e -> e.name in DATA_TYPES, exports)) result types (what the functions return) and $(count(e -> e.name in DATA_TYPES, exports)) data types (the containers that hold your data table and its columns, listed last in the Reference). $(ndoc) have built-in help text and $(length(exports) - ndoc) do not yet.</li>
<li>Compared with R: $(headline_html()) Names per label: $(kind_counts_html()). Belonging to a compared group is not the same as agreeing with R; each name's label comes from one rule and is the same on every page (see the <a href="reference/index.html#label-key">key on the Reference index</a>). Names marked Not verified have no comparison with R on record.</li>
<li>These counts differ from <a href="match-r.html">How closely we match R</a> because they count different things; see "Why this page and How closely we match R show different numbers" on <a href="verification.html#why-different-numbers">Verification</a>.</li>
<li>Whether datasets are shipped is not decided yet (the default data folder of read_metadat is not part of the repository). Examples load data the way a user would and show results only.</li>
</ul>
<h2>Licence and credit</h2>
<p><strong>$(COPYRIGHT_LINE)</strong></p>
<p>Metafor is licensed under <strong>GPL-2.0-only</strong>. The R package metafor is by <strong>Wolfgang Viechtbauer</strong>, Copyright (C) Wolfgang Viechtbauer, licensed GPL (>= 2), which allows it to be combined into a work under version 2 only; some other translated code (Rsolnp, metaBLUE) is GPL-2 only. The methods qe, bc and mln of conv_fivenum translate the R package estmeansd (GPL-3.0-or-later); they are in a separate optional add-on package, MetaforEstmeansd, under GPL-3.0-or-later, and are not part of Metafor. This package is translated from it, follows its structure closely, and was modified (translated to Julia) in 2026. The per-file provenance notes are kept in the repository. Please cite the original: Viechtbauer, W. (2010), Conducting meta-analyses in R with the metafor package, Journal of Statistical Software, 36(3), 1-48.</p>
"""
    write_page!("index.html", "Home", body)
end

main()
