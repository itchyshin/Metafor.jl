# SPDX-License-Identifier: GPL-2.0-only
# Pages built at build time from the shared drafts in ../../content-shared (own words, GPL-safe):
#   analyses/index.html + analyses/<slug>.html (one per entry of ANALYSES), function-map.html, features.html, tips.html, cheat-sheet.html
# Paths agreed for both sites: content-shared/PAGE-PATHS.md.
# Called once from gen.jl:  content_pages!(write_page!, BUILD, warn!)  (returns the number of pages written).
# The drafts are Markdown; Julia's Markdown standard library turns them into HTML. Only machine paths, dashes and one
# mangled sentence are cleaned (cs_clean); nothing here changes a number.
using Markdown, Printf

const CS_DIR = get(ENV, "METAFOR_CONTENT_SHARED", normpath(joinpath(@__DIR__, "..", "..", "content-shared")))
const ANALYSES = [   # (slug, file relative to CS_DIR, what it shows)
    ("p1-bcg-metaregression", "analyses-a/page-p1-bcg-metaregression.md", "dat.bcg; rma with no moderator, then latitude, then latitude and year"),
    ("p2-ee-vs-re-smd", "analyses-a/page-p2-ee-vs-re-smd.md", "dat.normand1999; the same data under equal-effects and random-effects models"),
    ("p3-tau2-estimators", "analyses-a/page-p3-tau2-estimators.md", "seven estimators of tau^2 on one data set"),
    ("p4-knha-prediction", "analyses-a/page-p4-knha-prediction.md", "the z test against the Knapp-Hartung test, with confidence and prediction intervals"),
    ("binary", "analyses-b/binary/page.md", "dat.bcg; odds ratios and risk ratios from 2 x 2 tables, inverse variance, Mantel-Haenszel and Peto"),
    ("multilevel", "analyses-b/multilevel/page.md", "dat.konstantopoulos2011; rma_mv with schools nested in districts"),
    ("multilevel-vcalc", "analyses-d/multilevel-vcalc/page.md", "simulated data; vcalc with correlation 0.6 and rma_mv with random = [study, id]; the glmmTMB quantities mapped to rma_mv"),
    ("multivariate", "analyses-b/multivariate/page.md", "dat.berkey1998; rma_mv with given and vcalc-built V, struct UN and CS, likelihood-ratio test"),
    ("heterogeneity", "analyses-c/heterogeneity/page.md", "dat.bcg; Q, tau^2, I^2 and H^2 with confidence intervals, the prediction interval, and the heterogeneity left after a moderator"),
    ("pubbias", "analyses-c/pubbias/page-pubbias.md", "dat.hackshaw1998; funnel plots, regression and rank tests, trim and fill, fail-safe N, excess significance and selection models"),
    ("influence", "analyses-c/influence/page-influence.md", "dat.normand1999; residuals, leave-one-out fits, Cook's distance, DFBETAS and the influence plot, then a refit without the flagged study"),
]
# figures a draft points at (pattern relative to the draft's folder); copied to assets/analyses/<slug>/ keeping the relative path
const CS_IMAGES = Dict("pubbias" => r"^img/[^/]+\.png$", "influence" => r"^influence-plot-[^/]+\.png$")
const CS_COUNT = ["One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten", "Eleven", "Twelve", "Thirteen", "Fourteen", "Fifteen"]
cs_count(n) = n <= length(CS_COUNT) ? CS_COUNT[n] : string(n)
# copy the figures of one draft and point the page at the copies
function cs_images!(h, slug, rel, BUILD)
    haskey(CS_IMAGES, slug) || return h
    srcdir = dirname(joinpath(CS_DIR, rel))
    for (root, _, fs) in walkdir(srcdir), f in fs
        r = relpath(joinpath(root, f), srcdir)
        occursin(CS_IMAGES[slug], r) || continue
        dst = joinpath(BUILD, "assets", "analyses", slug, r); mkpath(dirname(dst))
        cp(joinpath(root, f), dst; force = true)
        # a figure never makes the page wider than the screen
        h = replace(h, "src=\"$(r)\"" => "style=\"max-width: 100%; height: auto;\" src=\"../assets/analyses/$(slug)/$(r)\"")
    end
    h
end
const SPECIAL = [("function-map.html", "Function map", "diagram.md"), ("features.html", "Features and R parity", "parity-table.md"),
                 ("tips.html", "Tips", "tips.md"), ("cheat-sheet.html", "Cheat sheet", "cheatsheet.md")]

_cs_esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")

function cs_clean(s::AbstractString)
    s = replace(s, r", lib\.loc = \"[^\"]*\"" => "")                   # machine path in library() calls
    s = replace(s, "—" => " - ", "–" => "-")                 # no em dashes on the site
    s = replace(s, r"\(R R metafor [^)]*\)" => "(R metafor 5.3-4, metafor for Julia)")
    s = replace(s, r"Python metafor \d+\.\d+\.\d+\.dev\d+" => "the development version of metafor for Python")   # its version number reads like an R version
    s
end

# The function map for the Julia site: the shared drawing names three languages, so it is rewritten here to show R and Julia only.
# With link = true (the page itself) every box that has a Julia page is a link to it.
function julia_fmap_svg(svg::AbstractString; link::Bool = false)
    s = String(svg)
    s = replace(s, "in the Python and Julia versions" => "in the Julia version")
    s = replace(s, r": Py \d+, Jl (\d+)" => s", \1 in Julia")
    # legend: R and Julia / R only
    s = replace(s, r"<rect x=\"198\.8\"[^>]*/><text[^>]*>R and Python only</text>" => "")
    s = replace(s, r"<rect x=\"351\.6\"[^>]*/><text[^>]*>R and Julia only</text>" => "")
    s = replace(s, "in R, Python and Julia" => "in R and Julia", "R only (missing in both)" => "R only (not in Julia)")
    s = replace(s, "fill=\"#a05195\"" => "fill=\"#2a9d8f\"")
    s = replace(s, r"fill=\"#4c78a8\"(/><text[^>]*?) fill=\"#ffffff\"" => s"fill=\"#f2c14e\" stroke=\"#8a6d00\" stroke-dasharray=\"3 2\"\1 fill=\"#222222\"")
    # per-panel counts
    parts = split(s, r"(?=<rect x=\"14\"[^>]*class=\"panel\"/>)")
    for i in 2:length(parts)
        c = parts[i]
        nj = count(r"<g><title>[^<]*</title><rect[^>]*fill=\"#2a9d8f\"", c)
        nr = count(r"<g><title>[^<]*</title><rect[^>]*fill=\"#f2c14e\"", c)
        parts[i] = replace(c, r"(class=\"ps\">)\d+ names \|[^<]*" => SubstitutionString("\\g<1>$(nj + nr) names | in Julia $(nj) | R only $(nr)"); count = 1)
    end
    s = join(parts)
    s = replace(s, r"<title>R: ([^|<]*) \| Python: [^|<]* \| Julia: ([^<]*)</title>" => s"<title>R: \1 | Julia: \2</title>")
    if link
        s = replace(s, r"<g>(<title>R: ([^|<]*) \| Julia: ([^<]*)</title>.*?</g>)"s => function (m)
            mm = match(r"<title>R: [^|<]* \| Julia: ([^<]*)</title>", m)
            jn = String(mm.captures[1])
            jn in EXPORT_NAMES ? "<a href=\"reference/$(fname(jn, false))\">" * m * "</a>" : m
        end)
        s = replace(s, "</style>" => "svg.fmap a{cursor:pointer} svg.fmap a:hover rect{stroke:#1d2b36;stroke-width:2}</style>"; count = 1)
    end
    s
end
function cs_html(md::AbstractString; svgsrc = "")
    h = Markdown.html(Markdown.parse(cs_clean(md)))
    h = replace(h, "<pre><code class=\"language-" => "<pre class=\"code\"><code class=\"language-", "<pre><code>" => "<pre class=\"code\"><code>")
    h = replace(h, "<table>" => "<table class=\"ref\">")
    h = replace(h, "src=\"function-diagram.svg\"" => "src=\"$(svgsrc)\"")
    # the wide diagram sits in a frame that scrolls on its own, so the page never scrolls sideways
    h = replace(h, r"<p>(<img [^>]*function-diagram\.svg[^>]*>)</p>" => s"<div class=\"diagram-frame\">\1</div>")
    # on a phone the frame scrolls; say so, and offer the picture on its own
    isempty(svgsrc) || (h = replace(h, "<div class=\"diagram-frame\">" => "<p class=\"small diagram-hint\">The diagram is wider than the screen: scroll it sideways, or <a href=\"$(svgsrc)\">open it on its own</a>.</p><div class=\"diagram-frame\">"; count = 1))
    h
end

const CS_LICENCE = "<h2>Licence and credit</h2><p class=\"note\">metafor for Julia is translated from R metafor by <strong>Wolfgang Viechtbauer</strong> (metafor 5.3-4, Copyright (C) Wolfgang Viechtbauer) and is licensed under <strong>GPL-2.0-only</strong> (metafor itself is GPL (>= 2)). R's results are the ground truth. The text, code and numbers on this page were written for this project; nothing is copied from the R project wiki. No dataset rows are shown, only results.</p>"

cs_read(rel) = read(joinpath(CS_DIR, rel), String)
# One source, two sites: each shared page.md (R, Python and Julia side by side) is filtered by content-shared/_tools/audience.py
# into page.julia.md (Julia and R only, Julia first). The filter runs once per build into _build/audience (the shared folder is
# not written); --strict makes it fail while a page still names the other version. The three-way page (match-r) is not filtered.
const AUD_DIR = joinpath(dirname(BUILD), "audience")
const AUD_ROOT = ["diagram.md", "parity-table.md", "tips.md", "cheatsheet.md"]   # root drafts in diagram-tips-features, filtered by path
const AUD_RAN = Ref(false)
function cs_audience!(warn!)
    AUD_RAN[] && return
    AUD_RAN[] = true
    aud = joinpath(CS_DIR, "_tools", "audience.py")
    isfile(aud) || (warn!("audience.py not found: $aud (the Julia site would show the three-way pages)"); return)
    py = get(ENV, "PYTHON", "python3")
    for args in (["--all"], [joinpath(CS_DIR, "diagram-tips-features", f) for f in AUD_ROOT])
        cmd = Cmd(`$py $aud $args --strict --out-dir $AUD_DIR --report-dir $(joinpath(AUD_DIR, "_reports"))`; dir = CS_DIR)
        ok = success(pipeline(cmd; stdout = devnull, stderr = devnull))
        ok || warn!("audience.py --strict failed for $(args == ["--all"] ? "--all" : "the root drafts"): a shared page still names the Python version outside a reviewed block (run it by hand to see which)")
    end
end
# the Julia-site version of a shared draft: <name>.julia.md from this build's filter run, else the one next to the draft
function cs_read_jl(rel)
    jl = replace(rel, r"\.md$" => ".julia.md")
    for f in (joinpath(AUD_DIR, jl), joinpath(CS_DIR, jl))
        isfile(f) && return cs_julia_fix(read(f, String))
    end
    error("no Julia version of $rel (run content-shared/_tools/audience.py)")
end
# Small fixes to the filtered text that belong to this site only (code comments the filter leaves alone)
const CS_JULIA_FIX = Pair{Any,Any}[
    r"<!--.*?-->\n?"s => "",                                                               # HTML comments (Julia's Markdown shows them as text)
    "`method` in R and Python" => "`method` in R",                                        # a code comment in morris2008
    r"\(`([\w.-]+)\.R`, `\.py`, `\.jl`\)" => s"(`\1.R`, `\1.jl`)",                     # the script list of a page
    r"`([\w.-]+)\.R`, `\.py` and `\.jl` draw" => s"`\1.R` and `\1.jl` draw",
    r"`?(?:python3 )?build_page\.py`?" => "the page's build script",                      # the page builder, not the Python version
    # plots-forest-plot-bmj: the filter put the shared sentence on the second figure between the Julia and the R code of the first
    r"(The second figure reuses `dat` and `res` from the code above:\n\n)(### R\n.*?)(### Julia \(second figure\))"s => s"\2\1\3",
    "\n### The three figures\n" => "\n### The figures\n",
    "Both packages implement the methods of the R package **metafor**" => "metafor for Julia implements the methods of the R package **metafor**",   # credits
    "When you use either, please cite" => "When you use it, please cite",
    "between R and either other language" => "between R and Julia",                                # plot pages: the Julia and the R figure
    "| Result in all three languages |" => "| Result in R and Julia |",
    "in all three languages)" => "in R and Julia)",
    r"because the three\s+languages behave differently" => "because R and Julia behave differently",
    # cheat sheet: the same long sentence stood in nine table rows
    "Julia functions that collect keywords with `kwargs...` cannot be checked from the signature alone." => "Julia functions that collect keywords with `kwargs...` cannot be checked from the signature alone. For those, the table says \"not listed in the signature\"; their keywords have the same names as in R, with dots as underscores.",
    "keywords are collected by `kwargs...`, so the signature does not list them; same names as R with dots as underscores" => "not listed in the signature",
    "A short check script (`check_cmel_se.py`, which uses numpy and scipy only) does this:" => "A short independent check script, outside both packages, does this:",
]
cs_julia_fix(s) = (for (a, b) in CS_JULIA_FIX; s = replace(s, a => b); end; s)
# drop the draft's own first heading (the page supplies an h1) and return (title or "", rest)
function cs_split(md)
    m = match(r"\A\s*#{1,3} (.+?)\n"s, md)
    m === nothing ? ("", md) : (strip(m.captures[1]), md[m.offset+length(m.match):end])
end

function content_pages!(write_page!, BUILD, warn! = (s -> println(stderr, "WARN ", s)))
    isdir(CS_DIR) || (warn!("content-shared folder not found: $CS_DIR"); return 0)
    n = 0
    cs_audience!(warn!)
    nwave = count(r -> startswith(r.slug, "analyses-"), wave_rows())
    io = IOBuffer()
    println(io, "<h1>Analysis examples</h1>")
    println(io, "<p class=\"lead\">$(length(ANALYSES) + nwave) worked analyses: $(lowercase(cs_count(length(ANALYSES)))) on the main methods (below) and $(nwave) of published data sets (<a href=\"#more-analyses\">further down</a>). Each page shows the code in Julia, the results and how to read them. A badge under each title says how the numbers were checked against R metafor 5.3-4 and links to the <a href=\"../r-check/index.html\">R checks</a>, where the Julia and R values sit side by side with the difference between them. Every number comes from running the code shown on the page.</p>")
    println(io, "<table class=\"ref wrap-first\"><thead><tr><th>Analysis</th><th>What it shows</th></tr></thead><tbody>")
    for (slug, rel, what) in ANALYSES
        t, rest = cs_split(cs_link_urls(cs_one_figure(cs_drop_r_summary(cs_read_jl(rel), slug), slug)))
        isempty(t) && (warn!("no title in $rel"); continue)
        println(io, "<tr><td><a href=\"$(slug).html\">", _cs_esc(t), "</a></td><td>", _cs_esc(what), "</td></tr>")
        le = cs_lesson_evidence!(write_page!, "analyses/$(slug).html", slug, t, rest, cs_rlink(slug), "analyses", "../")
        hh = le === nothing ? cs_code_tabs(cs_html(rest; svgsrc = "../assets/function-diagram.svg")) : le.html
        write_page!("analyses/$(slug).html", t, "<p class=\"crumb\"><a href=\"index.html\">Analysis examples</a></p><h1>$(_cs_esc(t))</h1>" * (le === nothing ? "" : le.badge) * cs_images!(hh, slug, rel, BUILD) * CS_LICENCE; root = "../", verbatim = true); n += 1
    end
    println(io, "</tbody></table>")
    println(io, "<p>See also: <a href=\"../examples/index.html\">Examples</a> (single-function examples with the R output beside them), <a href=\"../tips.html\">Tips</a> and the <a href=\"../cheat-sheet.html\">Cheat sheet</a>.</p>")
    write_page!("analyses/index.html", "Analysis examples", String(take!(io)) * CS_LICENCE; root = "../", verbatim = true); n += 1

    d = "diagram-tips-features"
    rlink = "<p class=\"small r-link-line\">R's own documentation: <a href=\"https://wviechtb.github.io/metafor/reference/index.html\">every R function, one page each</a> (Wolfgang Viechtbauer's site).</p>"
    extra = Dict("features.html" => rlink * "<p>See also: <a href=\"base-functions.html\">Base functions</a> (the R base functions that metafor for Julia relies on) and the <a href=\"cheat-sheet.html\">Cheat sheet</a>.</p>",
                 "tips.html" => "<p>Argument names that differ from R are listed on the <a href=\"cheat-sheet.html\">Cheat sheet</a>.</p>",
                 "function-map.html" => rlink * "<p>See also: <a href=\"features.html\">Features</a> for the same comparison as a table.</p>",
                 "cheat-sheet.html" => rlink)
    for (path, title, file) in SPECIAL
        t, rest = cs_split(cs_read_jl(joinpath(d, file)))
        path == "tips.html" && (n += w2_tips!(write_page!, rest); continue)
        path == "cheat-sheet.html" && (n += w2_cheatsheet!(write_page!, rest); continue)
        body = cs_html(rest; svgsrc = "assets/function-diagram.svg")
        path == "function-map.html" && isfile(joinpath(CS_DIR, d, "function-diagram.svg")) &&
            (body = replace(body, r"<img [^>]*function-diagram\.svg[^>]*>" => julia_fmap_svg(read(joinpath(CS_DIR, d, "function-diagram.svg"), String); link = true)))
        write_page!(path, title, "<h1>$(_cs_esc(title))</h1>" * get(extra, path, "") * body * CS_LICENCE; verbatim = true); n += 1
    end
    svg = joinpath(CS_DIR, d, "function-diagram.svg")
    isfile(svg) ? write(joinpath(BUILD, "assets", "function-diagram.svg"), julia_fmap_svg(read(svg, String))) : warn!("function-diagram.svg missing in $CS_DIR/$d")
    n += wave_pages!(write_page!, BUILD, warn!)
    n
end

# ---------------------------------------------------------------- mirrored pages: analyses, plots, tips, help, FAQ, and "How closely we match R"
# The ledgers PAGES.md in mirror-wave1 and mirror-wave2 list every page (slug | title | group | status | note). The paths are the ones in content-shared/PAGE-PATHS.md.
const WAVES = ("mirror-wave1", "mirror-wave2")
function wave_rows()
    rows = NamedTuple{(:slug, :title, :group, :status, :wave), NTuple{5,String}}[]
    for w in WAVES, ln in eachline(joinpath(CS_DIR, w, "PAGES.md"))
        p = String.(strip.(split(ln, " | ")))
        length(p) >= 5 && push!(rows, (slug = p[1], title = cs_clean(p[2]), group = p[3], status = p[4], wave = w))
    end
    rows
end
wave_dir(slug) = joinpath(CS_DIR, first(r.wave for r in wave_rows() if r.slug == slug), slug)
function wave_target(slug)
    slug in ("help", "faq", "datasets", "recipes", "updates", "credits-and-links") && return ("", slug)
    slug == "tips" && return ("notes", "index")
    for (pre, sec) in (("analyses-", "analyses"), ("plots-", "plots"), ("tips-", "notes"))
        startswith(slug, pre) && return (sec, slug[length(pre)+1:end])
    end
    error("unknown mirrored page $slug")
end
wave_root(sec) = isempty(sec) ? "" : "../"
# relative address of page (sec2, name) from a page in folder sec
wave_href(sec, sec2, name) = sec == sec2 ? "$(name).html" : string(wave_root(sec), isempty(sec2) ? "" : sec2 * "/", name, ".html")
wave_first_sentence(md) = begin
    m = match(r"^## Description\s*\n+(.*?)(?=\n\s*\n|\n## )"ms, md)
    t = m === nothing ? "" : replace(strip(replace(m.captures[1], r"\s+" => " ")), r"[`*]" => "")
    c = match(r"(?<=[a-z0-9\)])\.\s", t)
    c === nothing || (t = t[1:c.offset])
    length(t) > 230 && (t = replace(first(t, 230), r"\s+\S*$" => "") * " ...")
    t
end
function wave_images!(h, slug, sec, BUILD)
    srcdir = wave_dir(slug)
    for f in readdir(srcdir)
        endswith(f, ".png") || continue
        occursin(r"(?:_Python|-py)\.png$", f) && continue   # the other version's figures are not shown on this site
        dst = joinpath(BUILD, "assets", "mirror", slug, f); mkpath(dirname(dst)); cp(joinpath(srcdir, f), dst; force = true)
    end
    h
end
# Figures that sit at the end of a results section with their caption below them, and no heading of their own, read as part
# of the last table's section, and the caption of one figure then sits directly above the next figure. On these pages each
# figure group gets its own sub-heading (from the figure's alt text), with its caption first and the figures after it.
const FIG_HEADING_PAGES = Set(["analyses-location-scale", "analyses-selection-models", "analyses-crede2010"])
function cs_fig_headings(md)
    blocks = split(md, r"\n\s*\n")
    isimg(b) = occursin(r"\A\s*!\[[^\]]*\]\([^)]*\)\s*\z", b)
    iscap(b) = !isempty(strip(b)) && !occursin(r"\A\s*(?:#|!\[|\||```|<|- |\d+\. )", b)
    out = String[]; i = 1
    while i <= length(blocks)
        b = blocks[i]
        if isimg(b)
            j = i
            while j < length(blocks) && isimg(blocks[j+1]); j += 1; end
            prev = isempty(out) ? "" : strip(out[end])
            if !startswith(prev, "#")
                alt = match(r"!\[([^\]]*)\]", b).captures[1]
                h = replace(alt, r",\s*(?:Julia|R)\s*$" => "")
                push!(out, "### Figure: " * h)
                cap = j < length(blocks) && iscap(blocks[j+1]) ? blocks[j+1] : nothing
                cap === nothing || push!(out, cap)
                for k in i:j   # a short label above each figure, as on the other pages ("**Julia**", "**R**")
                    l = match(r",\s*(Julia|R)\]", blocks[k])
                    l === nothing || push!(out, "**" * l.captures[1] * "**")
                    push!(out, blocks[k])
                end
                i = j + (cap === nothing ? 1 : 2)
                continue
            end
            append!(out, blocks[i:j]); i = j + 1; continue
        end
        push!(out, b); i += 1
    end
    join(out, "\n\n")
end
# ---------------------------------------------------------------- one figure per page
# Pages other than the plot comparison pages (the Plots gallery, plots/ pages, the three-way page and "How closely we match R")
# show only the Julia figure; the R figure is not embedded and the page links to R's own page for the analysis instead.
# The image files stay where they are. The shared drafts are not changed: the R figure is dropped here, in the text filter.
const ONEFIG_REF = "https://wviechtb.github.io/metafor/reference/index.html"
const ONEFIG_WIKI = "https://www.metafor-project.org/doku.php/"
const ONEFIG_PAGE = Dict{String,String}(   # slug => page of the metafor project site (each checked: HTTP 200 and the page exists)
    [s => "analyses:" * replace(s[10:end], "-" => "_") for s in ("analyses-berkey1995", "analyses-dersimonian2007", "analyses-gleser2009",
        "analyses-henmi2010", "analyses-konstantopoulos2011", "analyses-miller1978", "analyses-morris2008",
        "analyses-normand1999", "analyses-raudenbush1985", "analyses-stijnen2010", "analyses-vanhouwelingen2002", "analyses-viechtbauer2005",
        "analyses-viechtbauer2007a", "analyses-viechtbauer2007b", "analyses-yusuf1985", "analyses-crede2010")]...,
    [s => "tips:" * replace(s[6:end], "-" => "_") for s in ("tips-assembling-data-or", "tips-assembling-data-smd", "tips-bootstrapping-with-ma",
        "tips-ci-for-r2", "tips-computing-adjusted-effects", "tips-convergence-problems-rma", "tips-diff-omnibus-vs-individual-tests",
        "tips-different-tau2-across-subgroups", "tips-hunter-schmidt-method", "tips-increasing-tau2-when-adding-moderators",
        "tips-meta-regression-with-log-rr", "tips-model-selection-with-glmulti-and-mumin", "tips-models-with-or-without-intercept",
        "tips-non-linear-meta-regression", "tips-random-effects-mh-method", "tips-two-stage-analysis")]...,
    "tips-weights-in-rma-mv-models" => "tips:weights_in_rma.mv_models")
# wording of the draft sentences that spoke of two figures (exact text of the filtered drafts; each is checked by the build log)
const ONEFIG_TEXT = Pair{String,String}[
    "The same forest plot of the length-of-stay data drawn in Julia and in R (Julia first, then R)." => "The forest plot of the length-of-stay data, drawn in Julia.",
    "The same plot drawn in Julia and in R, on the proportion scale (Julia first, then R)." => "The plot, drawn in Julia, is on the proportion scale.",
    "The same plot drawn in Julia and in R (Julia first, then R)." => "The plot, drawn in Julia.",
    "Each panel is drawn by that language's own `regplot`:" => "The figure is drawn by `regplot`:",
    "The two forest plots are drawn by the plot function of each package; they show" => "The forest plot is drawn by the plot function; it shows",
    "Each plot is drawn by the plot function of that package." => "Each plot is drawn by the plot function.",
    "The forest plots are drawn by the plot function of each package and show" => "The forest plot is drawn by the plot function and shows",
    "The two figures below come from `regplot` in Julia and in R, with" => "The figure below comes from `regplot`, with",
    "The figures are not pixel-identical: R and Julia draw with their own graphics engines, so fonts, panel proportions and marker sizes differ. The data points, line and bands are the same." => "The data points, line and bands are the same as in R; only fonts, panel proportions and marker sizes differ, because the two languages use their own graphics engines.",
    "drawn by each package's own `forest` function." => "drawn by the `forest` function.",
    "from each package's `profile` plot" => "from the `profile` plot",
    "The R figure comes from the `funnel` function, with a legend added by base graphics. The Julia figure is drawn" => "The figure is drawn",
    "Each panel is drawn with the plotting tools of its own language (base graphics in R, CairoMakie in Julia)" => "Each panel is drawn with CairoMakie",
    "are written for this page with base graphics (R) and CairoMakie (Julia). The second figure is each package's own profile plot" => "are written for this page with CairoMakie. The second figure is the package's own profile plot",
    "Each panel is written for this page with base graphics (R), and CairoMakie (Julia)." => "Each panel is written for this page with CairoMakie.",
    "Each figure is drawn with the plotting tools of that language (base graphics, Makie)." => "The figure is drawn with Makie.",
    "Each figure is drawn by the `forest` function of that package from" => "The figure is drawn by the `forest` function from",
    "The two forest plots show the assembled data on the odds ratio scale, produced by each package's own `forest` function" => "The forest plot shows the assembled data on the odds ratio scale, produced by the `forest` function",
    "The two forest plots show the assembled standardized mean differences, each drawn by that package's own `forest` function" => "The forest plot shows the assembled standardized mean differences, drawn by the `forest` function",
    "Each figure is drawn in its own language from its own bootstrap replicates (case resampling)" => "The figure is drawn from the bootstrap replicates (case resampling)",
    "The two figures show the same bootstrap distribution, drawn by R and Julia (CairoMakie)." => "The figure shows the bootstrap distribution, drawn in Julia (CairoMakie).",
    " The same plot was drawn in R and Julia with each package's own forest and addpoly functions." => " The plot is drawn with `forest` and `addpoly`.",
    "Each figure is drawn by the plot function of its own language, from" => "The figure is drawn by the plot function, from",
    "each language draws it with its own plot function." => "it is drawn with the plot function.",
    "each language with its own forest function." => "drawn with the `forest` function.",
    "Each figure is drawn by the regression plot function of its own language, for" => "The figure is drawn by the regression plot function, for",
    "is drawn by `regplot` for the cubic model in each package." => "is drawn by `regplot` for the cubic model.",
    "drawn by the `forest` function of each package." => "drawn by the `forest` function.",
    "lie almost on top of each other in both figures." => "lie almost on top of each other.",
    "The two figures show the same trials, weights and pooled estimates; they differ only in styling" => "The figure shows the trials, weights and pooled estimates; in R the figure differs only in styling",
    "The left panel of each figure shows" => "The left panel of the figure shows",
    "The two forest plots and the two funnel plots show the same numbers. Fonts, spacing and the size of the drawing area differ, because each language uses its own graphics system (base R graphics and CairoMakie)." => "The plots are drawn with CairoMakie.",
    "The same funnel plot from the two packages, with the HS mean" => "The funnel plot, with the HS mean",
    "differ a little\nbetween the two drawing systems; the points are the same." => "differ a little\nfrom R's figure; the points are the same.",
    "Standard error axis with significance contours (Julia, R):" => "Standard error axis with significance contours:",
    "The two curves agree. R marks the observed p-values" => "The Julia curve agrees with R's. R marks the observed p-values",
]
# Credit paragraphs print the address of R's page as plain text in brackets; make each one a link
function cs_link_urls(md)
    replace(md, r"^Inspired by.*?(?=\n\s*\n|\z)"ms => b -> replace(b, r"(?<!\])\((https?://[^\s)]+?)(\.?)\)" => s"([\1](\1))"))
end
# The R-only summary table that opens the Results of an analysis page repeats the R column of the tables below: drop it
const CS_DROPPED_SUMMARY = Dict{String,String}()   # the R-only summary table taken off a page; it goes to the evidence page
function cs_drop_r_summary(md, slug = "")
    startswith(slug, "plots-") && return md
    tbl = r"^\| [^|\n]+ \| R metafor 5\.3-4 \|\n\|---\|---\|\n(?:\|[^\n]*(?:\n|\z))+"m
    m = match(tbl, md)
    if m !== nothing
        rest = replace(md, tbl => "")
        nums = [x.match for r in split(m.match, "\n")[3:end] for x in eachmatch(r"\d+\.\d+", r)]
        all(n -> occursin(n, rest), nums) ? (md = rest; CS_DROPPED_SUMMARY[slug] = m.match) : return md   # keep the table when a number appears only there
    end
    replace(md, r"The summary shows (?:the )?R 5\.3-4 values(?: for the simulated data)?\. The tables after it set R and Julia side by side\." => "The tables set R and Julia side by side.")
end
# Julia code first and shown, R code one click away in a tab (the same tabs as on the Plots pages)
function cs_code_tabs(h)
    replace(h, r"<h3>Julia</h3>\s*(<pre class=\"code\"><code class=\"language-julia\">.*?</code></pre>)\s*<h3>R</h3>\s*(<pre class=\"code\"><code class=\"language-r\">.*?</code></pre>)"s =>
        s"<div class=\"tabs\"><input type=\"radio\" name=\"codetab\" id=\"tab-jl\" class=\"tab-jl\" checked><label for=\"tab-jl\">Julia</label><input type=\"radio\" name=\"codetab\" id=\"tab-r\" class=\"tab-r\"><label for=\"tab-r\">R</label><div class=\"pane pane-jl\"><h3 class=\"tabhead\">Julia</h3>\1</div><div class=\"pane pane-r\"><h3 class=\"tabhead\">R</h3>\2</div></div>")
end
# Datasets page: Julia first with the public forest()/funnel() (no internal trace helpers), no R script or R figures, a metadat page for each dataset
function cs_datasets(md)
    md = replace(md, "using Metafor: forest_trace, forest_default_trace, funnel_trace, render_trace\n" => "")
    for (fn, pub) in (("forest_default_trace", "forest"), ("forest_trace", "forest"), ("funnel_trace", "funnel"))
        md = replace(md, Regex("\\w+ = " * fn * "\\((.*?)\\)\\nrender_trace\\(\\w+\\.rec\\.calls; file = (\"[^\"]+\"), size = \\([^)]*\\)\\)", "s") => SubstitutionString(pub * "(\\1, file = \\2)"))
    end
    md = replace(md, "# Datasets: the metadat data in R and Julia" => "# Datasets: the metadat data in Julia")
    md = replace(md, "This page shows how to list and load them in R and Julia, counts and compares the contents of the two collections," => "This page shows how to list and load them in Julia, counts the contents of the collection,")
    md = replace(md, r"\n### R\n\n```r\n# The metadat datasets.*?```\n"s => "")
    md = replace(md, "The scripts that produced the saved results (`datasets.R`, `datasets.jl`) run these snippets" => "The script that produced the saved results (`datasets.jl`) runs these snippets")
    md = replace(md, "The Julia figures need CairoMakie." => "The figures are saved with the `file` argument and need CairoMakie to be loaded.")
    md = replace(md, r"- Julia: `forest` for plain vectors[^\n]*\n" => "- `forest` and `funnel` save a figure when you pass `file = \"name.png\"` and CairoMakie is loaded.\n")
    md = replace(md, r"(?m)^\| `(dat\.[A-Za-z0-9_.]+)` \|" => s"| [`\1`](https://wviechtb.github.io/metadat/reference/\1.html) |")
    md
end
function cs_one_figure(md, slug; force = false)
    slug == "datasets" && (md = cs_datasets(md))
    (startswith(slug, "plots-") || slug == "match-r") && !force && return md
    for (a, b) in ONEFIG_TEXT; md = replace(md, a => b); end
    blocks = String.(split(md, r"\n\s*\n"))
    isimg(b) = occursin(r"\A\s*!\[[^\]]*\]\([^)]*\)\s*\z", b)
    isr(b) = isimg(b) && occursin(r"[-_][Rr]\.png\)", b)
    pair = r"\A\|\s*Julia\s*\|\s*R\s*\|\n\|[-| ]+\|\n\|\s*(!\[[^\]]*\]\([^)]*\))\s*\|\s*!\[[^\]]*\]\([^)]*[-_][Rr]\.png\)\s*\|\s*\z"
    rlabel = r"\A(?:\*\*R\*\*|R:|R metafor 5\.3-4:|[^\n]*drawn in R:)\z"
    out = String[]; nr = 0; pos = 0
    for b in blocks
        m = match(pair, strip(b))
        if m !== nothing
            push!(out, m.captures[1]); nr += 1; pos = length(out) + 1; continue
        end
        if isr(b)
            nr += 1
            while !isempty(out) && occursin(rlabel, strip(out[end])); pop!(out); end
            pos = length(out) + 1; continue
        end
        if nr > 0 && occursin(r"\A\*R[,.:]", strip(b)) && pos == length(out) + 1; continue; end   # caption of the dropped R figure
        push!(out, b)
    end
    nr == 0 && return md
    # a "**Julia**" label above a lone figure says nothing now
    keep = trues(length(out))
    for i in 1:length(out)-1
        occursin(r"\A(?:\*\*Julia\*\*|Julia:)\z", strip(out[i])) && isimg(out[i+1]) && (keep[i] = false)
    end
    link = haskey(ONEFIG_PAGE, slug) ?
        "The R version of this analysis, with its own figure, is on the [metafor project page]($(ONEFIG_WIKI)$(ONEFIG_PAGE[slug]))." :
        ""   # no generic pointer line on a lesson; Wolfgang's reference link stays in "How to read this"
    while pos <= length(out) && isimg(out[pos]); pos += 1; end   # after a Julia figure that follows the dropped R one
    res = String[]
    for i in 1:length(out)+1
        i == pos && !isempty(link) && push!(res, link)
        i <= length(out) && keep[i] && push!(res, out[i])
    end
    join(res, "\n\n")
end
function wave_body(write_page!, slug, md, known)
    sec, name = wave_target(slug)
    slug in FIG_HEADING_PAGES && (md = cs_fig_headings(md))
    function prep(md)
        t, rest = cs_split(md)
        rest = replace(rest, "agree to about" => "agree to within about")   # the pages state measured differences; the site's wording check rejects the bare phrase
        rest = replace(rest, r"\]\(\.\./([a-z0-9-]+)/page\.md(#[^)]*)?\)" => s -> begin
            m = match(r"\]\(\.\./([a-z0-9-]+)/page\.md(#[^)]*)?\)", s)
            haskey(known, m.captures[1]) || return s
            s2, n2 = known[m.captures[1]]
            string("](", wave_href(sec, s2, n2), something(m.captures[2], ""), ")")
        end)
        rest = replace(rest, "- Documentation and help (`help`)" => "- [Documentation and help]($(wave_href(sec, "", "help")))", "- Frequently asked questions (`faq`)" => "- [Frequently asked questions]($(wave_href(sec, "", "faq")))")
        rest = replace(rest, r"(!\[[^\]]*\]\()([^)/:]+\.png)\)" => SubstitutionString("\\1$(wave_root(sec))assets/mirror/$(slug)/\\2)"))
        (t, rest)
    end
    t, rest = prep(cs_link_urls(cs_one_figure(cs_drop_r_summary(md, slug), slug)))
    # a mirrored plot page keeps its side-by-side layout as the evidence page; the lesson shows the Julia figure only
    t2, rest_lesson = startswith(slug, "plots-") ? prep(cs_link_urls(cs_one_figure(cs_drop_r_summary(md, ""), slug; force = true))) : (t, rest)
    chk = nothing
    if startswith(slug, "plots-")
        lpath = "$(sec)/$(name).html"
        full = replace(cs_html(rest; svgsrc = ""), "<img src=" => "<img style=\"max-width: 100%; height: auto;\" src=")
        chk = cs_lesson_evidence!(write_page!, lpath, slug, t, rest_lesson, cs_rlink(slug), sec, wave_root(sec); full_html = full, stats_md = rest)
    else
        lpath = isempty(sec) ? "$(name).html" : "$(sec)/$(name).html"
        chk = cs_lesson_evidence!(write_page!, lpath, slug, t, rest, cs_rlink(slug), sec, wave_root(sec))
    end
    h = chk !== nothing ? chk.html : (startswith(slug, "plots-") ? cs_html(rest; svgsrc = "") : cs_code_tabs(cs_html(rest; svgsrc = "")))
    h = replace(h, "<img src=" => "<img style=\"max-width: 100%; height: auto;\" src=")
    # yusuf1985: R draws the equal-area and the unscaled likelihood curves as one figure with two panels; Julia draws two
    # figures, shown here side by side (each with its caption) so that they read as the same two panels
    slug == "analyses-yusuf1985" && (h = replace(h, r"(<p><img[^>]*likelihood-jl-scaled\.png[^>]*></p>\s*<p>.*?</p>)\s*(<p><img[^>]*likelihood-jl-unscaled\.png[^>]*></p>\s*<p>.*?</p>)"s =>
        s"<div class=\"fig-pair\"><div>\1</div><div>\2</div></div>"))
    (t, h, chk === nothing ? "" : chk.badge)
end
const CHECK_PAGES = Dict{String,Tuple{String,String,String}}()   # slug => (section, name, title) of every page that has a check page
function wave_check_crumb(sec, name, t)
    first = sec == "analyses" ? "<a href=\"index.html\">Analysis examples</a>" : sec == "notes" ? "<a href=\"index.html\">Tips and notes</a>" : ""
    isempty(first) ? "" : "<p class=\"crumb\">$(first) / <a href=\"$(name).html\">$(_cs_esc(t))</a> / numbers checked against R</p>"
end
# the closing link line of "How to read this": Wolfgang Viechtbauer's own explanation
cs_rlink(slug) = haskey(ONEFIG_PAGE, slug) ?
    "For Wolfgang Viechtbauer's own explanation of this analysis, see [his page on the metafor project site]($(ONEFIG_WIKI)$(ONEFIG_PAGE[slug]))." :
    "For Wolfgang Viechtbauer's own explanations, see the [R metafor function reference]($(ONEFIG_REF))."
function wave_crumb(sec, name, t)
    sec == "analyses" && return "<p class=\"crumb\"><a href=\"index.html\">Analysis examples</a> / $(_cs_esc(t))</p>"
    sec == "notes" && name != "index" && return "<p class=\"crumb\"><a href=\"index.html\">Tips and notes</a> / $(_cs_esc(t))</p>"
    sec == "plots" && return "<p class=\"crumb\"><a href=\"../plots.html\">Plots</a> / $(_cs_esc(t))</p>"
    ""
end

# R's own page for a mirrored plot page (metafor project site: each address checked, HTTP 200 and the page exists; else R's reference page)
const WAVE_PLOT_DOKU = Dict("forest-plot-bmj" => "plots:forest_plot_bmj", "forest-plot-orchard-style" => "plots:forest_plot_orchard_style",
    "forest-plot-revman" => "plots:forest_plot_revman", "funnel-plot-with-limit-estimate" => "plots:funnel_plot_with_limit_estimate",
    "contour-enhanced-funnel-plot-2" => "plots:contour_enhanced_funnel_plot_2", "gosh-plot" => "plots:gosh_plot", "labbe-plot" => "plots:labbe_plot")
const WAVE_PLOT_REF = Dict("permutation-distribution" => "permutest", "profile-likelihood-multilevel" => "profile.rma")
function wave_plot_link(name)
    haskey(WAVE_PLOT_DOKU, name) && return "<p class=\"small r-link-line\">Wolfgang Viechtbauer's page for this plot: <a href=\"https://www.metafor-project.org/doku.php/$(WAVE_PLOT_DOKU[name])\">metafor project site</a>.</p>"
    haskey(WAVE_PLOT_REF, name) && return "<p class=\"small r-link-line\">Wolfgang Viechtbauer's reference page for this function: <a href=\"https://wviechtb.github.io/metafor/reference/$(WAVE_PLOT_REF[name]).html\">$(WAVE_PLOT_REF[name]) in the metafor reference</a>.</p>"
    ""
end
function wave_pages!(write_page!, BUILD, warn!)
    all(w -> isfile(joinpath(CS_DIR, w, "PAGES.md")), WAVES) || (warn!("PAGES.md of a mirror wave not found in $CS_DIR"); return 0)
    rows = wave_rows()
    known = Dict(r.slug => wave_target(r.slug) for r in rows)
    n = 0
    texts = Dict(r.slug => cs_read_jl("$(r.wave)/$(r.slug)/page.md") for r in rows)
    shown = Set(m.captures[1] for m in eachmatch(r"\(\.\./(tips-[a-z0-9-]+)/page\.md", texts["tips"]))
    for r in rows
        sec, name = known[r.slug]
        t, h, badge = wave_body(write_page!, r.slug, texts[r.slug], known)
        wave_images!(h, r.slug, sec, BUILD)
        extra = ""
        if r.slug == "tips"
            old = [x for x in rows if startswith(x.slug, "tips-") && !(x.slug in shown)]
            isempty(old) || (extra = "<h2 id=\"older-notes-kept-for-their-links\">Older notes kept for their links</h2><ul>" * join(["<li><a href=\"$(known[x.slug][2]).html\">$(_cs_esc(x.title))</a></li>" for x in old]) * "</ul>")
        end
        r.slug == "credits-and-links" && (extra *= "<p>Open question for the owners and an adviser: translations of other GPL-3 code (calculus, clubSandwich, Hessians derived from pracma, and the BiasedUrn/stocc density used by llplot) are still inside this GPL-2.0-only package; this is not decided.</p>")
        path = isempty(sec) ? "$(name).html" : "$(sec)/$(name).html"
        rl = sec == "plots" ? wave_plot_link(name) : ""
        if haskey(W2_ABOUT_R, r.slug)
            badge = "<p class=\"check-badge\">This is an evidence-style page, not a lesson: it is about the differences between R and Julia, so it keeps the R code, the Julia code and the Julia minus R columns side by side. It is listed under &quot;Pages about the differences from R&quot; in the <a href=\"$(wave_root(sec))r-check/index.html#aboutr\">R checks</a>.</p>"
            push!(RCHECK_PAGES, (path = path, title = t, lesson = path, kind = "aboutr", stats = nothing))
        end
        write_page!(path, t, wave_crumb(sec, name, t) * "<h1>$(_cs_esc(t))</h1>" * badge * rl * h * extra * CS_LICENCE; root = wave_root(sec), verbatim = true); n += 1
    end
    # the analyses index lists the new analyses under the old ones
    ar = [r for r in rows if startswith(r.slug, "analyses-")]
    io = IOBuffer()
    println(io, "<h2 id=\"more-analyses\">Analyses of published data sets</h2><p>These pages reproduce the analyses of classic meta-analyses from the literature, each named after its source paper. The layout is the same: description, steps with the code in Julia, the Julia results and a note on how to read them.</p>")
    println(io, "<table class=\"ref wrap-first\"><thead><tr><th>Analysis</th><th>What it shows</th></tr></thead><tbody>")
    for r in ar
        println(io, "<tr><td><a href=\"$(known[r.slug][2]).html\">", _cs_esc(r.title), "</a></td><td>", _cs_esc(wave_first_sentence(texts[r.slug])), "</td></tr>")
    end
    println(io, "</tbody></table>")
    PAGES_RAW["analyses/index.html"] = replace(PAGES_RAW["analyses/index.html"], "<p>See also: <a href=\"../examples/index.html\">" => String(take!(io)) * "<p>See also: <a href=\"../examples/index.html\">"; count = 1)
    # the plots page lists the mirrored plot pages (the sidebar tree takes them from these links)
    pr = [r for r in rows if startswith(r.slug, "plots-")]
    if haskey(PAGES_RAW, "plots.html")
        li = join(["<tr><td><a href=\"plots/$(known[r.slug][2]).html\">$(_cs_esc(r.title))</a></td></tr>" for r in pr])
        PAGES_RAW["plots.html"] *= "<h2 id=\"more-plot-pages\">More plot pages</h2><p>These pages go with the plots of the metafor project: each one fits the model in Julia, draws the figure and tabulates the numbers behind it.</p><table class=\"ref\"><thead><tr><th>Plot page</th></tr></thead><tbody>$(li)</tbody></table>"
    else
        warn!("plots.html not written before the mirrored pages")
    end
    n += rcheck_index!(write_page!)
    # R, Python and Julia compared: the one page of this site that shows all three (grown from match-r), and this site's own summary
    n += three_way_pages!(write_page!, rows, known, warn!)
    n
end

# ---------------------------------------------------------------- the three-way page and "How closely we match R"
# The Python site builds the same page from the same files (metafor-py-m2/docs-port/guide_pages.py, three_way_md): the shared
# match-r page rebuilt from the recounted ledgers (section 1 to 6), every worked page (7), every R function (8), the evidence
# groups (9, added by gen.jl) and the visible notes on R (10). Every number is computed from the files, none is typed.
const LEDGERS_DIR = expanduser(get(ENV, "METAFOR_LEDGERS", "~/Dropbox/Github Local/metafor-py/planning/overnight"))   # recounted ledgers (LEDGER-RECOUNT.md)
const THREE_WAY_EVIDENCE = "<!--three-way: evidence groups-->"
# match-r/page.md rebuilt by its own build_page.py in a scratch copy (the shared folder is not written), with the recounted ledgers
function match_r_md(warn!)
    tmp = joinpath(dirname(BUILD), "match-r-build"); m = joinpath(tmp, "match-r"); mkpath(m)
    for w in ("mirror-wave1", "mirror-wave2", "analyses-d")
        l = joinpath(tmp, w); ispath(l) || islink(l) || symlink(joinpath(CS_DIR, w), l)
    end
    for f in ("build_page.py", "agreement-policy.json", "LEDGER-python.csv", "LEDGER-julia.csv")
        cp(joinpath(CS_DIR, "match-r", f), joinpath(m, f); force = true)
    end
    for l in ("python", "julia")
        f = joinpath(LEDGERS_DIR, "LEDGER-$l.csv")
        isfile(f) ? cp(f, joinpath(m, "LEDGER-$l.csv"); force = true) : warn!("recounted ledger not found: $f (set METAFOR_LEDGERS); the copy in content-shared/match-r is used")
    end
    ok = success(pipeline(Cmd(`$(get(ENV, "PYTHON", "python3")) build_page.py`; dir = m); stdout = devnull))
    ok || (warn!("match-r/build_page.py failed; the stored match-r/page.md is used"); return cs_read("match-r/page.md"), joinpath(CS_DIR, "match-r"))
    read(joinpath(m, "page.md"), String), m
end
function _flat!(out, o, p = "")
    if o isa Bool || o === nothing
    elseif o isa Number
        out[p] = Float64(o)
    elseif o isa AbstractDict
        for (k, v) in o; k in ("version", "language", "item") || _flat!(out, v, p * "/" * k); end
    elseif o isa AbstractVector
        for (i, v) in enumerate(o); _flat!(out, v, p * "[$(i-1)]"); end
    end
    out
end
# per worked page: values compared and the largest |a - b| / max(1, |a|) of Python and of Julia against R (as match-r/build_page.py)
function page_agreement(rows)
    pol = JSON.parsefile(joinpath(CS_DIR, "match-r", "agreement-policy.json"))
    dirs = [(r.slug, r.title, joinpath(CS_DIR, r.wave, r.slug)) for r in rows]
    push!(dirs, ("multilevel-vcalc", "Multilevel model with vcalc", joinpath(CS_DIR, "analyses-d", "multilevel-vcalc")))
    out = NamedTuple[]
    for (slug, title, d) in dirs
        files = [joinpath(d, "results_$l.json") for l in ("R", "Python", "Julia")]
        all(isfile, files) || continue
        p = get(pol["pages"], slug, Dict())
        tol = Float64(get(p, "tol", pol["default_tol"]))
        ex = [Regex(x) for x in get(p, "exclude", [])]
        L = [_flat!(Dict{String,Float64}(), JSON.parse(read(f, String); allownan = true)) for f in files]
        w = Dict{Int,Tuple{Float64,Int}}()
        for i in (2, 3)
            worst, n = 0.0, 0
            for (k, a) in L[1]
                (haskey(L[i], k) && !any(e -> occursin(e, k), ex)) || continue
                b = L[i][k]
                (isnan(a) || isnan(b)) && continue
                n += 1; worst = max(worst, abs(a - b) / max(1.0, abs(a)))
            end
            w[i] = (worst, n)
        end
        push!(out, (slug = slug, title = title, tol = tol, py = w[2][1], n_py = w[2][2], jl = w[3][1], n_jl = w[3][2]))
    end
    out
end
_sci(x) = x == 0 ? "0" : Printf.@sprintf("%.1e", x)   # as Python's f"{x:.1e}"
_g(x) = Printf.@sprintf("%g", x)
# addresses: content-shared/_tools/site-links.json (public, or local with METAFOR_LINKS_MODE=local); the box data: function-links.json
const LINKS_DIR = joinpath(CS_DIR, "_tools")
site_links() = JSON.parsefile(joinpath(LINKS_DIR, "site-links.json"))
# Default build (review on this machine): links to the Python site go to its local address (http://127.0.0.1:8765/). The PUBLISH build sets
# METAFOR_LINKS_MODE=public and every such link becomes the public address (https://itchyshin.github.io/metafor-py/). Same switch in check.jl.
links_mode(s = site_links()) = get(ENV, "METAFOR_LINKS_MODE", "local")
site_base(site, s = site_links()) = s["sites"][site][links_mode(s) == "local" ? "local" : "public"]
const _FLINKS = Ref{Any}(nothing)
function function_links()
    _FLINKS[] === nothing && (_FLINKS[] = JSON.parsefile(joinpath(LINKS_DIR, "function-links.json")))
    _FLINKS[]
end
# the recounted ledgers (the same files as the scoreboard), r_name => status
function ledger_status(lang, mdir)
    f = joinpath(mdir, "LEDGER-$lang.csv")
    lines = readlines(f); hdr = split(lines[1], ",")
    ir = findfirst(==("r_name"), hdr); is = findfirst(==("status"), hdr)
    out = Dict{String,String}()
    for ln in lines[2:end]
        c = _csv_fields(ln); length(c) >= max(ir, is) && (out[c[ir]] = c[is])
    end
    out
end
function _csv_fields(ln)
    out = String[]; buf = IOBuffer(); q = false; i = firstindex(ln)
    while i <= lastindex(ln)
        ch = ln[i]
        if q
            if ch == '"'
                nx = nextind(ln, i)
                if nx <= lastindex(ln) && ln[nx] == '"'; write(buf, '"'); i = nx; else q = false; end
            else write(buf, ch) end
        elseif ch == '"'; q = true
        elseif ch == ','; push!(out, String(take!(buf)))
        else write(buf, ch) end
        i = nextind(ln, i)
    end
    push!(out, String(take!(buf))); out
end
const STATUS_WORD = Dict("DONE" => "Done", "PARTIAL" => "Partly", "MISSING" => "Missing")
status_word(x) = get(STATUS_WORD, x, startswith(x, "NA") ? "Not applicable" : x)
# visible notes on R recorded by audience.py (r-exception, r-issue): (page, text)
function visible_notes()
    out = Tuple{String,String}[]
    d = joinpath(AUD_DIR, "_reports"); isdir(d) || return out
    for f in sort(filter(x -> endswith(x, ".md"), readdir(d)))
        st = f[1:end-3]; pg = occursin("__", st) ? split(st, "__")[end-1] : st
        for ln in eachline(joinpath(d, f))
            startswith(ln, "Visible notes: ") || continue
            for x in JSON.parse(ln[length("Visible notes: ")+1:end]); push!(out, (String(pg), string(x["text"]))); end
        end
    end
    out
end

function three_way_pages!(write_page!, rows, known, warn!)
    mt, mdir = match_r_md(warn!)
    t, rest = cs_split(mt)
    body = split(rest, "\n## Where the numbers come from"; limit = 2)
    jlsite = site_base("julia"); pysite = site_base("python")
    sl = site_links()
    intro = "<p class=\"note\">This is the one page of this site that shows R, Python and Julia side by side. Every other page shows Julia and R only. The Python version has <a class=\"xport\" href=\"$(_cs_esc(pysite))\">its own site</a>. R metafor is by Wolfgang Viechtbauer: <a href=\"$(_cs_esc(sl["r"]["metafor_project"]))\">metafor-project.org</a>.</p>"
    # 7. every worked page
    ag = page_agreement(rows)
    trs = IOBuffer()
    for r in ag
        sec, name = get(known, r.slug, ("analyses", r.slug))
        href = (isempty(sec) ? "" : sec * "/") * name * ".html"
        ok(x) = x <= r.tol
        verdict = ok(r.py) && ok(r.jl) ? "within tolerance" : "over tolerance: " * join([n for (n, x) in (("Python", r.py), ("Julia", r.jl)) if !ok(x)], " and ")
        print(trs, "<tr><td><a href=\"$(href)\">$(_cs_esc(r.title))</a> <span class=\"small\">(<a class=\"xport\" href=\"$(_cs_esc(pysite * href))\">Python</a>)</span></td><td>$(r.n_py)</td><td>$(_sci(r.py))</td><td>$(_sci(r.jl))</td><td>$(_g(r.tol))</td><td>$(_cs_esc(verdict))</td></tr>")
    end
    sec7 = "<h2 id=\"7-every-worked-page-python-and-julia-against-r\">7. Every worked page, Python and Julia against R</h2><p>All $(length(ag)) worked pages with saved results from R, Python and Julia. A difference is |a - b| / max(1, |a|), the largest over the values of the page; the build fails when a page goes over its tolerance. Values that the policy file excludes (random draws, run times, optimiser flags) are left out, as in section 2.</p><div class=\"table-scroll\"><table class=\"ref prose-table agree\"><thead><tr><th>Page</th><th>Values compared</th><th>Largest Python minus R</th><th>Largest Julia minus R</th><th>Tolerance</th><th>Verdict</th></tr></thead><tbody>" * String(take!(trs)) * "</tbody></table></div>"
    # 8. every R function
    fl = function_links()
    stp = ledger_status("python", mdir); stj = ledger_status("julia", mdir)
    trs = IOBuffer(); nrow = 0
    for rn in sort(collect(keys(fl["by_r_name"])); by = lowercase)
        e = fl["by_r_name"][rn]; nrow += 1
        cells = String[]
        for (site, st) in (("python", stp), ("julia", stj))
            x = e[site]
            nm = x["name"] === nothing || isempty(string(x["name"])) ? "" : "<code>$(_cs_esc(x["name"]))</code>"
            if x["path"] !== nothing
                nm = site == "julia" ? "<a href=\"$(_cs_esc(x["path"]))\">$(isempty(nm) ? _cs_esc(splitext(basename(x["path"]))[1]) : nm)</a>" :
                                       "<a class=\"xport\" href=\"$(_cs_esc(site_base("python", sl) * x["path"]))\">$(isempty(nm) ? _cs_esc(splitext(basename(x["path"]))[1]) : nm)</a>"
            end
            push!(cells, "$(nm)<br><span class=\"small\">$(_cs_esc(status_word(get(st, rn, string(x["status"])))))</span>")
        end
        rref = e["r"]["reference"] === nothing ? "<code>$(_cs_esc(rn))</code>" : "<a href=\"$(_cs_esc(e["r"]["reference"]))\"><code>$(_cs_esc(rn))</code></a>"
        print(trs, "<tr><td>$(rref)</td><td>$(cells[1])</td><td>$(cells[2])</td></tr>")
    end
    note = sl["sites"]["julia"]["confirmed"] ? "" : " The public address of the Julia site is not confirmed yet in the settings file, so links to it may move."
    sec8 = "<h2 id=\"8-every-r-function-status-in-python-and-in-julia\">8. Every R function: status in Python and in Julia</h2><p>The $(nrow) names that R metafor 5.3-4 exports, with the status each one has in the project ledgers (Done = a second person checked it against R and it passed). The R name links Wolfgang Viechtbauer's own page for that function; the Julia name links its page on this site; the Python name links its page on the Python site.$(note)</p><div class=\"table-scroll\"><table class=\"ref prose-table\"><thead><tr><th>R name</th><th>Python</th><th>Julia</th></tr></thead><tbody>" * String(take!(trs)) * "</tbody></table></div>"
    # 10. visible notes on R
    nts = visible_notes()
    sec10 = "<h2 id=\"10-notes-on-r-shown-on-the-worked-pages\">10. Notes on R shown on the worked pages</h2><p>Places where a worked page says, in a visible note, that R could not be run as written or has no result for an option. Each note is on the page itself, for both versions.</p>" *
            (isempty(nts) ? "<p>None recorded.</p>" : "<ul>" * join(["<li><code>$(_cs_esc(pg))</code>: $(_cs_esc(x))</li>" for (pg, x) in nts]) * "</ul>")
    tail = length(body) > 1 ? cs_html("## Where the numbers come from" * body[2]) : ""
    html = "<h1>R, Python and Julia compared</h1>" * intro * cs_html(body[1]) * sec7 * sec8 * THREE_WAY_EVIDENCE * sec10 * tail * CS_LICENCE
    write_page!("three-way.html", "R, Python and Julia compared", html; verbatim = true)
    write_page!("match-r.html", "How closely we match R", replace(match_julia_html(mdir, ag), "</p>" => "</p><p><a href=\"verification.html\">Verification</a> counts exported names by recorded comparison with R (group reports of 27 November, and $(count(is_fresh, EVIDENCE)) groups measured again on 3 and 4 December); this page counts R's names by independent review.</p>"; count = 1) * "<p class=\"small\">The numbers behind each lesson page, set beside R, are on the <a href=\"r-check/index.html\">R checks</a> pages.</p>"; verbatim = true)
    2
end

# How closely metafor for Julia matches R: this site's own summary; the side-by-side view is three-way.html
function match_julia_html(mdir, ag)
    f = joinpath(mdir, "LEDGER-julia.csv")
    lines = readlines(f); hdr = split(lines[1], ",")
    ir = findfirst(==("r_name"), hdr); is = findfirst(==("status"), hdr); ifm = findfirst(==("family"), hdr)
    rows = [_csv_fields(ln) for ln in lines[2:end] if !isempty(strip(ln))]
    c = Dict{String,Int}(); fams = Dict{String,Dict{String,Int}}()
    for r in rows
        c[r[is]] = get(c, r[is], 0) + 1
        fm = get!(fams, r[ifm], Dict{String,Int}()); fm[r[is]] = get(fm, r[is], 0) + 1
    end
    na = sum((v for (k, v) in c if startswith(k, "NA")); init = 0)
    ftab = join(["<tr><td>$(_cs_esc(k))</td><td>$(sum(values(v)))</td><td>$(get(v, "DONE", 0))</td><td>$(get(v, "PARTIAL", 0))</td><td>$(get(v, "MISSING", 0))</td></tr>"
                 for (k, v) in sort(collect(fams); by = kv -> (-sum(values(kv[2])), kv[1]))])
    bins = [("below 1e-12", 0.0, 1e-12), ("1e-12 to 1e-9", 1e-12, 1e-9), ("1e-9 to 1e-6", 1e-9, 1e-6), ("1e-6 to 1e-3", 1e-6, 1e-3), ("1e-3 or more", 1e-3, Inf)]
    btab = join(["<tr><td>$a</td><td>$(count(r -> lo <= r.jl < hi, ag))</td></tr>" for (a, lo, hi) in bins])
    partly = [r[ir] for r in rows if r[is] == "PARTIAL"]
    "<h1>How closely we match R</h1>" *
    "<p>R metafor 5.3-4 is the reference for everything on this site. R exports $(length(rows)) names (functions and methods); metafor for Julia matches R on <strong>$(get(c, "DONE", 0))</strong> of them; $(get(c, "PARTIAL", 0)) are partly covered, $(get(c, "MISSING", 0)) missing and $(na) not applicable (specific to R itself). A name is Done only where a second person checked it against R 5.3-4 and it passed. <strong>We do not claim to be perfect</strong>: Done does not mean that every option was compared.</p>" *
    "<table class=\"ref\"><thead><tr><th>Status</th><th>Julia</th></tr></thead><tbody><tr><td>Done (matches R)</td><td>$(get(c, "DONE", 0))</td></tr><tr><td>Partly</td><td>$(get(c, "PARTIAL", 0))</td></tr><tr><td>Missing</td><td>$(get(c, "MISSING", 0))</td></tr><tr><td>Not applicable</td><td>$(na)</td></tr><tr><td>Total names</td><td>$(length(rows))</td></tr></tbody></table>" *
    "<h2 id=\"by-family\">By family of R functions</h2><table class=\"ref\"><thead><tr><th>Family of R functions</th><th>Names</th><th>Matches R (done)</th><th>Partly</th><th>Missing</th></tr></thead><tbody>$(ftab)</tbody></table>" *
    "<h2 id=\"partly\">Names that are partly covered</h2><ul class=\"cols\">" * join(["<li><code>$(_cs_esc(x))</code></li>" for x in partly]) * "</ul>" *
    "<h2 id=\"worked-pages\">The worked pages</h2><p>$(length(ag)) worked pages save their results in R and in Julia. A difference is |a - b| / max(1, |a|); for each page the table counts the largest. The build of this site fails if a page drifts beyond its tolerance (1e-6 unless a wider one is recorded with its reason).</p>" *
    "<table class=\"ref\"><thead><tr><th>Largest difference from R on a page</th><th>Pages</th></tr></thead><tbody>$(btab)</tbody></table>" *
    "<h2 id=\"more\">More detail</h2><p>The optimiser <code>nlminb</code> (bitwise equal to R on the recorded test problems), the deliberate differences from R, the known gaps, the agreement of every worked page and the status of every R function are on <a href=\"three-way.html\">R, Python and Julia compared</a>, the one side-by-side page of this site. The per-function evidence is on the <a href=\"verification.html\">Verification</a> and <a href=\"compared-with-r.html\">Compared with R</a> pages.</p>" * CS_LICENCE
end

# ---------------------------------------------------------------- example pages: how to use and read, with the R comparison on its own page
# An example page shows the code, the Julia results (one figure), how to read them and a link to R's own page. The side-by-side
# tables (Julia, R, difference, check) move unchanged to a separate page "<name>-check.html" with a short introduction.
# Everything here is a text transformation of the filtered draft; no number is computed or typed.
function cs_sections(md)   # [(heading text or "", text incl. heading line)] split at "## " lines outside code fences
    out = Tuple{String,String}[]; name = ""; buf = String[]; fence = false
    flush() = (isempty(buf) && name == "" || push!(out, (name, join(buf, "\n"))); buf = String[])
    for ln in split(md, "\n")
        startswith(ln, "```") && (fence = !fence)
        if !fence && startswith(ln, "## ")
            flush(); name = strip(ln[4:end])
        end
        push!(buf, ln)
    end
    flush(); out
end
cs_has_check(md) = occursin(r"\|[^\n]*\bJulia minus R\b", md)
# Julia-only version of the table blocks of a Results section (columns up to and including "Julia"); a table of differences only is left out
function cs_julia_tables(text, moved = String[])
    lines = split(text, "\n"); out = String[]; i = 1; fence = false
    while i <= length(lines)
        ln = lines[i]
        startswith(ln, "```") && (fence = !fence)
        if !fence && startswith(ln, "|") && (occursin(r"\bJulia minus R\b", ln) || occursin(r"^\|[^\n]*\| Julia[^|]*\| R\b[^|]*\|", ln))
            j = i; while j <= length(lines) && startswith(lines[j], "|"); j += 1; end
            blk = lines[i:j-1]
            push!(moved, join(blk, "\n"))
            cells(l) = String.(strip.(split(strip(l), "|")[2:end-1]))
            h = cells(blk[1]); jc = findfirst(c -> startswith(c, "Julia") && !startswith(c, "Julia minus"), h)
            if jc !== nothing
                for (k, l) in enumerate(blk)
                    k == 2 ? push!(out, "|" * join(fill("---", jc), "|") * "|") : push!(out, "| " * join(cells(l)[1:jc], " | ") * " |")
                end
            else
                !isempty(out) && isempty(strip(out[end])) && pop!(out)
            end
            i = j; continue
        end
        push!(out, ln); i += 1
    end
    join(out, "\n")
end
cs_isimgblk(b) = occursin(r"\A\s*!\[[^\]]*\]\([^)]*\)\s*\z", b)
cs_drop_r_words(t) = replace(t, r"^(?:The summary shows[^\n]*|R 5\.3-4 values[^\n]*|The tables set R and Julia side by side\.)\n?"m => "")
# first sentence of a bullet, keeping a bold lead-in label
function cs_first_sentence(b)
    m = match(r"^(- \*\*[^*]+\*\*\s*)(.*)$"s, b)
    lead, rest = m === nothing ? ("- ", b[3:end]) : (m.captures[1], m.captures[2])
    rest = replace(rest, r"\s*\n\s*" => " ")
    c = match(r"(?<=[a-z0-9\)%])\.\s+(?=[A-Z])", rest)
    s = c === nothing ? rest : rest[1:c.offset]
    lead * s
end
# page-specific wording of the lesson, and paragraphs that belong to the comparison (moved to the evidence page)
const CS_SLUG_FIX = Dict("help" => Pair{String,String}[
    "This page collects the ways to find documentation and to get an answer when something does not work, for R metafor 5.3-4 and metafor for\nJulia. The two packages share one set of functions and one set of formulas, so a question about the method is\nusually answered by the R documentation, while a question about argument names, indexing or output objects is answered by the\ndocumentation of the language you are using. The page ends with a small reproducible example whose numbers are compared across R and Julia." =>
        "This page collects the ways to find documentation and to get an answer when something does not work. A question about the method is usually answered by Wolfgang Viechtbauer's metafor documentation (https://wviechtb.github.io/metafor/), while a question about argument names, indexing or output objects is answered by the Julia documentation. The page ends with a small reproducible example in Julia.",
    "The R manual pages are the full reference: every argument, the formulas and the literature references. In Julia each function\nhas a docstring, and these are shorter than the R pages. The Julia documentation opens with the call signature.\nResults are indexed from 1 (`fit.beta[1]`), as in R. For the meaning of an option, read the R manual page of the matching function and then the docstring\nin Julia for the argument names; the analysis pages of this site show the calls side by side." =>
        "Each function has a docstring that opens with the call signature. Results are indexed from 1 (`fit.beta[1]`). For the full meaning of an option, the formulas and the literature references, read Wolfgang Viechtbauer's reference page of the matching function (https://wviechtb.github.io/metafor/reference/index.html); the docstring gives the argument names in Julia.",
    "A question about the R package belongs to the R community; a question about the Julia copy belongs to the issue tracker of the\n  repository you installed it from. Do not send questions about the Julia copy to the maintainer of the R package, who answers R questions on the\n  public mailing list for meta-analysis in R and asks not to be contacted privately." =>
        "Name the package and its version. A question about the method belongs to the meta-analysis community; a question about metafor for Julia belongs to the issue tracker of the repository you installed it from.",
    "(in R `sessionInfo()`, in Julia `versioninfo()`)" => "(in Julia `versioninfo()`)",
    "If you expected R to give a different number, say which R version and which function call." => "If you expected a different number, say what you expected and why, and give the function call.",
    "a call that works in R can raise an\n  error in Julia for exactly that reason." => "a call can raise an\n  error in Julia for exactly that reason.",
    "(data set `dat.bcg`, from the metadat package in R,\nfrom Metadat.jl in Julia)" => "(data set `dat.bcg`, from Metadat.jl)",
    "The page ends with a small reproducible example whose numbers are compared across R and Julia." => "The page ends with a small reproducible example in Julia.",
    "The two outputs below are the printed model summary of each language;\nthe values agree line by line. The R 5.3-4 estimate is -0.7145 with standard error 0.1798, tau squared 0.3132 and I squared 92.22 percent." => "The output below is the printed model summary."])
const CS_MOVE = Dict("help" => [r"The keyword counts are not comparable between R and Julia:.*?documentation strings\.\n"s])
const CS_HOWREAD = Dict{String,String}()
# fresh "How to read this" texts, written from the numbers on each page (howread.json: slug => text)
const CS_HOWREAD_FILE = Ref{Any}(nothing)
function cs_howread(slug)
    CS_HOWREAD_FILE[] === nothing && (CS_HOWREAD_FILE[] = merge(JSON.parsefile(joinpath(@__DIR__, "howread.json")), JSON.parsefile(joinpath(@__DIR__, "howread_w2.json"))))
    get(CS_HOWREAD, slug, get(CS_HOWREAD_FILE[], slug, nothing))
end   # slug => hand-written "How to read this" text (Markdown)
const CS_ONLY_ANALYSES = Set(first.(ANALYSES))
# Pages about differences from R keep their full text and both code blocks; they are marked as evidence-style pages and listed in the R checks index
const W2_ABOUT_R = Dict{String,String}("tips-rma-vs-lm-and-lme" => "the older note on rma() against lm() and lme() in R (superseded by the lmer page)", "tips-rma-vs-lm-lme-lmer" => "rma() compared with lm(), lme() and lmer() in R, and the closest Julia tools",
    "tips-regression-with-rma" => "how lm() with weights in R relates to rma(), and where the standard errors differ")
cs_new_layout(slug) = startswith(slug, "analyses-") || startswith(slug, "plots-") || slug in CS_ONLY_ANALYSES || slug in ("help", "datasets", "faq", "recipes") ||
    (startswith(slug, "tips-") && !haskey(W2_ABOUT_R, slug))   # pages in the new layout (lesson page + evidence page)
# numbers of the side-by-side tables of one page: how many values, the largest difference, how many are not "ok"
function cs_check_stats(md)
    n = 0; mx = 0.0; bad = 0; tol = 1e-6; skipped = 0
    m = match(r"tolerance[^.\n]*? (?:is|of) (\d(?:\.\d+)?e-\d+)", md); m === nothing || (tol = parse(Float64, m.captures[1]))
    lines = split(md, "\n"); i = 1
    while i <= length(lines)
        if startswith(lines[i], "|") && occursin(r"\bJulia minus R\b", lines[i])
            cells(l) = String.(strip.(split(strip(l), r"(?<!\\)\|")[2:end-1]))
            h = cells(lines[i]); dc = findfirst(c -> startswith(c, "Julia minus R"), h); kc = findfirst(==("Check"), h)
            i += 2
            while i <= length(lines) && startswith(lines[i], "|")
                c = cells(lines[i]); d = tryparse(Float64, c[dc])
                if d !== nothing
                    n += 1; mx = max(mx, abs(d))
                    kc !== nothing && c[kc] != "ok" && (bad += 1)
                else
                    skipped += 1
                end
                i += 1
            end
        else
            i += 1
        end
    end
    (n = n, maxdiff = mx, bad = bad, tol = tol, skipped = skipped)
end
cs_fmt_e(x) = x == 0 ? "0" : replace(@sprintf("%.1e", x), r"e([+-])0*(\d)" => s"e\1\2")
function cs_badge(st, evhref)
    st.n == 0 && return ""
    msg = st.bad == 0 ?
        "Checked against R metafor 5.3-4: $(st.n) values, largest difference $(cs_fmt_e(st.maxdiff)) (tolerance $(cs_fmt_e(st.tol)))." :
        "Checked against R metafor 5.3-4: $(st.n) values; $(st.bad) of them differ by more than the tolerance of $(cs_fmt_e(st.tol)) (largest difference $(cs_fmt_e(st.maxdiff))), and the reason is recorded in the details."
    "<p class=\"check-badge\">$(msg) <a href=\"$(evhref)\">Details</a></p>"
end
# Julia-only wording of the Description of a lesson: sentences that say the page is run in R and Julia go; "in R metafor 5.3-4 and metafor for Julia" inside a sentence goes
function cs_lesson_julia_only(tx)
    tx = replace(tx, r" ?(?:Everything is run|It is run|The same steps run|The page runs the same steps|The page runs the workflow|This page runs the same model|The page runs|The same code runs?|The same code is run)(?: the same)?\s+in R metafor 5\.3-4\s+(?:\(with[^)]*\)\s+)?and\s+metafor for Julia[^.]*\."s => "")
    tx = replace(tx, r",\s+(?:in|for) R metafor 5\.3-4\s+and\s+metafor for Julia" => "")
    tx = replace(tx, r"\s+(?:in|for) R metafor 5\.3-4\s+and\s+metafor for Julia" => "")
    tx = replace(tx, r" ?The scripts? that produced the saved results(?:(?!\n\n).)*?(?:in turn|results file|\.json)\."s => "")
    tx = replace(tx, r" ?\(the R package and `?Metadat\.jl`? for Julia\)" => " (Metadat.jl)")
    tx = replace(tx, r"in the metadat packages \(Metadat\.jl\)" => "in Metadat.jl")
    tx
end
# lesson page = the Julia side only; evidence page = R code, the full tables and the summary
function cs_restructure(md, slug, title, evhref, rlink; stats_md = md)
    cs_new_layout(slug) || return nothing
    secs = cs_sections(md)
    cs_has_check(md) || return nothing
    stats = cs_check_stats(stats_md)
    main = String[]; ev = String[]
    for (a, b) in get(CS_SLUG_FIX, slug, Pair{String,String}[]); md = replace(md, a => b); end
    moved = String[]
    for r in get(CS_MOVE, slug, Regex[])
        m = match(r, md); m === nothing || (push!(moved, m.match); md = replace(md, r => ""))
    end
    secs = cs_sections(md)
    rcode = String[]
    for (nm, tx) in secs
        if nm == "Not yet available"
            push!(ev, tx)
            nothing_missing = occursin(r"\A## Not yet available\s+(?:Nothing|No option|None)"s, tx)
            push!(main, nothing_missing ?
                "## Not yet available\n\nNothing that this page needs is missing from the Julia version. Notes on R-only parts are on the [R check page]($(evhref)#not-yet-available).\n" :
                "## Not yet available\n\nSome options of these functions are not available yet in Julia. The list, with what R does beside it, is under \"Not yet available\" on the [R check page]($(evhref)#not-yet-available).\n")
            continue
        end
        if nm == "Agreement across languages"
            push!(ev, tx); continue
        end
        nm in ("Results",) || (tx = cs_strip_r(tx, rcode))
        if nm != "Results" && nm != "Compared with R" && nm != "How to read it" && nm != "Steps" && nm != "Description"
            m = match(r"\n### R\n\n(```r\n.*?```)\n"s, tx)
            m === nothing || (push!(ev, "## R code\n\n" * m.captures[1]); tx = replace(tx, r"\n### R\n\n```r\n.*?```\n"s => "\n"))
            tx = replace(tx, r"\n### Julia\n" => "\n### Code\n")
            tx = cs_julia_tables(tx, moved)
            slug == "recipes" && (tx = cs_recipe_tweak(tx, nm))
            push!(main, tx)
        elseif nm == "Description"
            tx = replace(tx * "\n", r"[ \n]Versions: R metafor[^\n]*" => "", " The same code is run in R metafor 5.3-4 and metafor for Julia." => "", "; each language reports this" => "")
            tx = cs_lesson_julia_only(tx)
            tx = replace(tx, r" ?(?:Everything is run|The same code runs|The page runs the same steps) in R metafor 5\.3-4 and metafor for Julia[^.]*\."s => "")
            push!(main, tx)
        elseif nm == "Steps"
            m = match(r"\n### R\n\n(```r\n.*?```)\n"s, tx)
            m === nothing || push!(ev, "## R code\n\n" * m.captures[1])
            tx = replace(tx, r"\n### R\n\n```r\n.*?```\n"s => "\n")
            tx = replace(tx, r"\n### Julia\n" => "\n### Code\n")
            tx = cs_julia_tables(tx, moved)
            tx = cs_lesson_julia_only(tx)
            tx = replace(tx, r"(?m)^\d+\. Compare the numbers across languages\.\n" => "")
            tx = replace(tx, r"(?m)^\d+\. Compare (?:the |all )?(?:numbers|R and Julia|the fitted models)[^\n]*\bR\b[^\n]*\n" => "")
            tx = replace(tx, r"(?m)^(\d+\. [^\n]*?),? (?:then |and )compare (?:the numbers )?(?:with R|R and Julia)\.$" => s"\1.")
            tx = replace(tx, r"\nThese snippets run on their own.*?results file\.\n"s => "\n")
            tx = replace(tx, r"\nThe scripts? that produced the saved results[^\n]*(?:\n[^\n]+)*" => "\n")
            push!(main, tx)
        elseif nm == "Results"
            blocks = split(cs_drop_r_words(tx), r"\n\s*\n")
            push!(ev, join([b for b in blocks if !cs_isimgblk(b)], "\n\n"))
            lt = replace(cs_strip_r(cs_drop_r_words(tx), rcode), r"\n\| [^|\n]+ \| R metafor 5\.3-4 \|\n\|---\|---\|\n(?:\|[^\n]*(?:\n|\z))+" => "\n")
            push!(main, slug == "datasets" ? cs_datasets_lesson(lt) : cs_results_lesson(lt, cs_printed(slug); keepprose = startswith(slug, "tips-") || slug in ("faq", "recipes")))
        elseif nm == "Compared with R"
            push!(ev, tx)
        elseif nm == "How to read it"
            tx = cs_julia_tables(tx, moved)
            lines = split(tx, "\n"); items = String[]
            for ln in lines[2:end]
                (startswith(ln, "- ") || isempty(items)) ? push!(items, ln) : (items[end] *= "\n" * ln)
            end
            items = [strip(x) for x in items if !isempty(strip(x))]
            bul = [x for x in items if startswith(x, "- ")]
            credit = [x for x in bul if occursin(r"^- \*\*Credit", x)]
            body = [x for x in bul if !occursin(r"^- \*\*Credit", x)]
            txt = cs_howread(slug) !== nothing ? cs_howread(slug) : join([cs_first_sentence(x) for x in first(body, 5)], "\n")
            push!(main, "## How to read this\n\n" * txt * "\n\n" * rlink * (isempty(credit) ? "" : "\n\n" * join(credit, "\n")))
        else
            push!(main, tx)
        end
    end
    haskey(CS_DROPPED_SUMMARY, slug) && push!(ev, "## Summary of the R values\n\n" * CS_DROPPED_SUMMARY[slug])
    isempty(rcode) || pushfirst!(ev, "## R code for the figures and other steps\n\n" * join(rcode, "\n"))
    isempty(moved) || push!(ev, "## Other values set beside R\n\n" * join(moved, "\n\n"))
    lesson = rstrip(join(main, "\n")) * "\n"
    (startswith(slug, "tips-") || slug in ("faq", "recipes", "help")) && (lesson = w2_scrub(lesson))
    (lesson = lesson, evidence = join(ev, "\n\n") * "\n", stats = stats)
end
# R code blocks (with a lone "### R", "**R**" or "R:" label above) belong on the evidence page
function cs_strip_r(tx, removed)
    rx = r"(?:\n(?:#{3,4} R|\*\*R\*\*|R:|R)[ \t]*\n+)?```r\n.*?```\n?"s
    for m in eachmatch(rx, tx); push!(removed, m.match); end
    replace(tx, rx => "\n")
end
# The printed output of the page's Julia script (what show(fit) prints), stored by tools/run_printed.sh in docs-port/printed/<slug>.txt
function cs_printed(slug)
    f = joinpath(@__DIR__, "printed", slug * ".txt")
    isfile(f) || return ""
    t = replace(read(f, String), r"\e\[[0-9;]*m" => "", "\r" => "")
    startswith(t, "#AUGMENTED\n") && (t = "#AUGMENTED\n" * strip(t[length("#AUGMENTED\n")+1:end]))
    t == "#AUGMENTED\n" && return ""
    t = replace(t, r"\n#NOTES\n.*\z"s => "\n")                      # notes on a show that raised are kept in the build report, not on the page
    (startswith(t, "#FAILED\n") || startswith(t, "#MIXED\n#NOTES") ) && return ""
    for m in ("#MIXED\n", "#NATIVE\n")
        startswith(t, m) && (t = m * strip(t[length(m)+1:end], ['\n', ' ']); break)
    end
    t in ("#MIXED\n", "#NATIVE\n") && return ""
    t = replace(strip(t, ['\n', ' ']), r"\n{3,}" => "\n\n")
    t
end
# Datasets: the tables are the content, so they stay, with the columns that compare with R taken out
function cs_datasets_lesson(tx)
    tx = replace(tx, r"\n### (?:Agreement across languages|Sum of all numbers in a dataset)\n.*?(?=\n### |\z)"s => "\n")
    tx = replace(tx, r"The Julia collection holds the same 114 dataset names as R[^\n]*(?:\n[^\n]+)*\n" => "")
    tx = replace(tx, "Sizes are the R values; the last column says whether Julia gives the same number of objects, rows, columns and missing values and the same sum of all numbers. For the four" => "For the four")
    lines = split(tx, "\n"); out = String[]; drop = false
    for l in lines
        if startswith(l, "|") && occursin(r"\| Same in R and Julia \|$", l); drop = true; end
        if drop && startswith(l, "|")
            l = replace(l, r"\|[^|]*\|$" => "|")
        else
            drop = false
        end
        push!(out, l)
    end
    cs_julia_tables(replace(join(out, "\n"), r"\n{3,}" => "\n\n"))
end
# the Output block of a lesson: the page's own printed output, with one sentence on what it is
function cs_output_md(printed)
    aug = startswith(printed, "#AUGMENTED\n"); mixed = startswith(printed, "#MIXED\n")
    for m in ("#AUGMENTED\n", "#MIXED\n", "#NATIVE\n"); startswith(printed, m) && (printed = printed[length(m)+1:end]; break); end
    intro = aug ? "The code above stores its results without printing them. The output below is what `show` prints for each fitted model and result object it creates, in order." :
            mixed ? "The output below is what the code above prints, in order. Where the code only stores a fitted model or result object, the output also shows it (what `show` prints), under a line with its name. Very long results are left out." :
            "The output below is what the code above prints."
    "### Output\n\n" * intro * "\n\n```\n" * printed * "\n```"
end
# Recipes: each recipe has its own printed output (printed/recipes.<k>.txt, k = 0 for the Setup); the Julia-only result table is replaced by it
function cs_recipe_tweak(tx, nm)
    tx = replace(tx, r"(?m)^Julia\n\n" => "")
    m = match(r"^(\d+)\.", nm); k = nm == "Setup" ? 0 : (m === nothing ? nothing : parse(Int, m.captures[1]))
    pr = k === nothing ? "" : cs_printed("recipes.$k")
    if isempty(pr)
        return replace(tx, ", value by value in R and Julia:" => ":")
    end
    tx = replace(tx, r"\n\nResult \([^\n]*\n\n(?:\|[^\n]*(?:\n|\z))+"s => "\n")
    rstrip(tx) * "\n\n" * replace(cs_output_md(pr), "### Output" => "#### Output") * "\n"
end
# Results on a lesson: the printed output and the figures; the long tables stay on the evidence page.
# Without a printed output the first two tables (Julia column only) are kept.
function cs_results_lesson(tx, printed; keepprose::Bool = false)
    blocks = String.(split(tx, r"\n\s*\n"))
    groups = Vector{Vector{String}}(); cur = String[]
    for b in blocks
        if startswith(b, "### ") && !isempty(cur); push!(groups, cur); cur = String[]; end
        push!(cur, b)
    end
    isempty(cur) || push!(groups, cur)
    istab(b) = startswith(strip(b), "|") && !cs_isimgblk(b)
    hasimg(g) = any(b -> occursin(r"!\[[^\]]*\]\([^)]*\)", b), g)
    out = String[]; ntab = 0
    for (k, g) in enumerate(groups)
        tabs = [b for b in g if istab(b)]
        if k == 1   # the heading and any introduction; tables are dropped
            push!(out, join([b for b in g if !istab(b)], "\n\n"))
            isempty(printed) || push!(out, cs_output_md(printed))
        elseif keepprose
            # tips, FAQ and recipes: the sentences under each sub-heading are the content; the tables go to the R check page
            if isempty(printed) && ntab < 2 && !isempty(tabs)
                ntab += 1; push!(out, cs_julia_tables(join(g, "\n\n")))
            else
                kept = [b for b in g if !istab(b)]
                all(b -> startswith(strip(b), "#"), kept) || push!(out, join(kept, "\n\n"))
            end
        elseif isempty(tabs) || hasimg(g)
            kept = [b for b in g if !istab(b)]
            # the heading named the tables that moved to the evidence page; what is left is a figure, so the heading says so
            !isempty(tabs) && hasimg(g) && !isempty(kept) && startswith(kept[1], "### ") && (kept[1] = "### Figure")
            all(b -> startswith(strip(b), "#"), kept) || push!(out, join(kept, "\n\n"))   # a heading whose tables moved to the evidence page is dropped
        elseif isempty(printed) && ntab < 2
            ntab += 1; push!(out, cs_julia_tables(join(g, "\n\n")))
        end
    end
    join(out, "\n\n") * "\n"
end
# a long Output block is folded (closed) so that the lesson stays short; the first lines say what it is
function cs_fold_output(h)
    rx = r"(<h[34]>Output</h[34]>\s*<p>.*?</p>\s*)(<pre class=\"code\"><code>(.*?)</code></pre>)"s
    replace(h, rx => function (m)
        mm = match(rx, m)
        n = count(==('\n'), mm.captures[3]) + 1
        n > 60 ? mm.captures[1] * "<details><summary>Show the output ($n lines)</summary>" * mm.captures[2] * "</details>" : String(m)
    end)
end
function cs_evidence_html(t, lessonhref, evmd, stats; body_html = nothing)
    intro = "<p>This page is for readers who want to see how closely metafor for Julia matches R. The lesson <a href=\"$(lessonhref)\">$(_cs_esc(t))</a> shows how to run the analysis and how to read the Julia results; this page sets the Julia values beside R metafor 5.3-4 and gives the difference. The numbers are the ones the lesson was built from, written to <code>results_R.json</code> and <code>results_Julia.json</code> by the scripts of the page.</p>" *
            "<p class=\"check-badge\">$(stats.n) values compared; largest difference $(cs_fmt_e(stats.maxdiff)); tolerance $(cs_fmt_e(stats.tol)); $(stats.bad == 0 ? "no value is above the tolerance" : "$(stats.bad) value(s) above the tolerance")$(hasproperty(stats, :skipped) && stats.skipped > 0 ? "; $(stats.skipped) further row(s) in the tables below are listed without a comparison" : "").</p>"
    intro * (body_html === nothing ? cs_html(evmd; svgsrc = "") : body_html) * "<p><a href=\"$(lessonhref)\">Back to the lesson: $(_cs_esc(t))</a></p>"
end
const RCHECK_PAGES = Vector{NamedTuple{(:path, :title, :lesson, :kind, :stats), Tuple{String,String,String,String,Any}}}()
# write lesson + evidence for one page; returns the lesson body html (without crumb and licence), or nothing when the page keeps its old layout
function cs_lesson_evidence!(write_page!, lpath, slug, t, rest, rlink, kind, root; full_html = nothing, stats_md = rest)
    evpath = "r-check/" * lpath
    d = count(==('/'), lpath)
    evhref = "../"^d * evpath
    r = cs_restructure(rest, slug, t, evhref, rlink; stats_md = stats_md)
    r === nothing && return nothing
    backhref = "../"^(d + 1) * lpath
    body = cs_html(r.lesson; svgsrc = "")
    (startswith(slug, "tips-") || slug in ("faq", "recipes")) && (body = cs_fold_output(body))
    badge = cs_badge(r.stats, evhref)
    ecrumb = "<p class=\"crumb\"><a href=\"$("../"^(d+1))r-check/index.html\">R checks</a> / $(_cs_esc(t))</p>"
    write_page!(evpath, "Numbers checked against R: $(t)", ecrumb * "<h1>Numbers checked against R: $(_cs_esc(t))</h1>" * (full_html === nothing ? cs_evidence_html(t, backhref, r.evidence, r.stats) : cs_evidence_html(t, backhref, "", r.stats; body_html = replace(full_html, "href=\"../" => "href=\"../../", "src=\"../" => "src=\"../../"))) * CS_LICENCE; root = "../"^(d + 1), verbatim = true)
    push!(RCHECK_PAGES, (path = evpath, title = t, lesson = lpath, kind = kind, stats = r.stats))
    (badge = badge, html = body)
end
CS_HOWREAD["analyses-viechtbauer2007b"] = "The pooled risk ratio of the random-effects model is 1.74 (95% CI 1.43 to 2.12), so on average the extract does better than placebo. Tau2 is 0.139 and I2 is 73%, so most of the spread among the 24 trials is real difference between trials, not chance; the prediction interval of 0.82 to 3.71 says a new trial could land on either side of 1. The slope for publication year is -0.068 per year on the log scale (p = 0.0004): later trials show smaller effects, with predicted risk ratios of 5.33 in 1980, 2.70 in 1990 and 1.37 in 2000. R2 is 30%, so year accounts for about 30% of the between-trial variance and a residual tau2 of 0.097 is left. This is an association between trials, not a causal effect of time."

# R checks: the index of the evidence pages (r-check/<path>.html), grouped by the type of lesson page. Linked from match-r and Verification, not from the learner sidebar.
function rcheck_index!(write_page!)
    for e in EXAMPLE_EVIDENCE; push!(RCHECK_PAGES, (path = "r-check/examples/$(e.id).html", title = e.title, lesson = "examples/$(e.id).html", kind = "examples", stats = nothing)); end
    if haskey(PAGES_RAW, "updates.html")
        PAGES_RAW["updates.html"] = replace(PAGES_RAW["updates.html"], "</h1>" => "</h1><p class=\"check-badge\">This is the one change history of the package, and it also works as an evidence-style page: the dated entries carry small tables with the columns Julia, R and Julia minus R, so it keeps R and Julia values side by side. It is not a lesson, and it is listed under &quot;Pages about the differences from R&quot; in the <a href=\"r-check/index.html#aboutr\">R checks</a>.</p>"; count = 1)
        push!(RCHECK_PAGES, (path = "updates.html", title = "Updates (change history with Julia minus R tables)", lesson = "updates.html", kind = "aboutr", stats = nothing))
    end
    push!(RCHECK_PAGES, (path = "base-functions.html", title = "Base functions (for developers)", lesson = "base-functions.html", kind = "aboutr", stats = nothing))
    io = IOBuffer()
    println(io, "<h1>R checks</h1><p class=\"lead\">Every lesson page of this site shows Julia only. For each lesson, the page below sets the Julia numbers beside R metafor 5.3-4 with the difference and a check against the tolerance. Each lesson has a badge under its title that links here. For the overall picture see <a href=\"../match-r.html\">How closely we match R</a> and <a href=\"../verification.html\">Verification</a>.</p>")
    for (kind, label, hid) in (("analyses", "Analyses", "analyses"), ("notes", "Tips and notes", "notes"), ("pages", "The Tips and Cheat sheet pages", "pages"), ("", "Help, Datasets, FAQ and Recipes", "help"),
                               ("plots", "Plots", "plots"), ("examples", "Examples", "examples"), ("reference", "Reference pages (R example and call counts)", "reference"))
        rows = sort([e for e in RCHECK_PAGES if e.kind == kind]; by = e -> lowercase(e.title))
        isempty(rows) && continue
        println(io, "<h2 id=\"$(hid)\">$(label) ($(length(rows)) pages)</h2><table class=\"ref wrap-first\"><thead><tr><th>Lesson</th><th>Values compared</th><th>Largest difference</th><th>Above tolerance</th><th>Evidence</th></tr></thead><tbody>")
        for e in rows
            st = e.stats
            lab = st !== nothing ? "numbers checked" : kind == "reference" ? "R example and calls" : kind == "pages" ? "R names and values" : "figures checked"
            println(io, "<tr><td><a href=\"../$(e.lesson)\">$(_cs_esc(e.title))</a></td><td>$(st === nothing ? "" : st.n)</td><td>$(st === nothing ? "" : cs_fmt_e(st.maxdiff))</td><td>$(st === nothing ? "" : st.bad)</td><td><a href=\"../$(e.path)\">$(lab)</a></td></tr>")
        end
        println(io, "</tbody></table>")
    end
    rows = sort([e for e in RCHECK_PAGES if e.kind == "aboutr"]; by = e -> lowercase(e.title))
    if !isempty(rows)
        println(io, "<h2 id=\"aboutr\">Pages about the differences from R ($(length(rows)) pages)</h2><p>These pages are about R itself or about how R and Julia differ, so they keep both languages. They are not lessons and have no separate evidence page.</p><table class=\"ref wrap-first\"><thead><tr><th>Page</th><th>What it is about</th></tr></thead><tbody>")
        for e in rows
            what = e.lesson == "updates.html" ? "The change history by date; its small tables set Julia beside R and show the difference." : e.lesson == "base-functions.html" ? "R's built-in functions that metafor uses, and the Julia function used for each. A developer page, not part of the learning path." :
                   get(W2_ABOUT_R, "tips-" * replace(basename(e.lesson), ".html" => ""), "")
            println(io, "<tr><td><a href=\"../$(e.lesson)\">$(_cs_esc(e.title))</a></td><td>$(_cs_esc(what))</td></tr>")
        end
        println(io, "</tbody></table>")
    end
    isempty(RCHECK_PAGES) && return 0
    write_page!("r-check/index.html", "R checks", String(take!(io)) * CS_LICENCE; root = "../", verbatim = true)
    link = "<p class=\"small\">The numbers behind each lesson page, set beside R, are on the <a href=\"RCHECKROOT\">R checks</a> pages.</p>"
    for (pg, root) in (("match-r.html", ""), ("verification.html", ""))
        haskey(PAGES_RAW, pg) && (PAGES_RAW[pg] *= replace(link, "RCHECKROOT" => root * "r-check/index.html"))
    end
    1
end
