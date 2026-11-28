# SPDX-License-Identifier: GPL-2.0-or-later
# Link check for docs-port/_build/html: internal links and fragments resolve, every export has a page,
# every export page carries a status, GPL notice and credit on every page. Exit 1 on any failure.
const ROOT = @__DIR__
const HTML = joinpath(ROOT, "_build", "html")
files = String[]
for (d, _, fs) in walkdir(HTML), f in fs
    endswith(f, ".html") && push!(files, joinpath(d, f))
end
ids = Dict{String,Set{String}}()
for f in files
    ids[f] = Set(m.captures[1] for m in eachmatch(r"\bid=\"([^\"]+)\"", read(f, String)))
end
bad = String[]; nlinks = 0; nfrag = 0; nexternal = 0
for f in files
    s = read(f, String)
    for m in eachmatch(r"\b(?:href|src)=\"([^\"]*)\"", s)
        u = m.captures[1]
        (isempty(u) || startswith(u, "mailto:")) && continue
        if occursin(r"^[a-z]+://", u)
            global nexternal += 1; continue
        end
        global nlinks += 1
        parts = split(u, '#'; limit = 2)
        path = parts[1]; frag = length(parts) > 1 ? parts[2] : ""
        target = isempty(path) ? f : normpath(joinpath(dirname(f), path))
        if !(isfile(target) || (isdir(target) && isfile(joinpath(target, "index.html"))))
            push!(bad, "$(relpath(f, HTML)): broken link $u"); continue
        end
        if !isempty(frag)
            global nfrag += 1
            t = isdir(target) ? joinpath(target, "index.html") : target
            endswith(t, ".html") && !(frag in get(ids, t, Set{String}())) && push!(bad, "$(relpath(f, HTML)): missing anchor $u")
        end
    end
end
nexp = 0
# the one status policy: these seven labels, weakest first (must equal STATUS_LABEL and KIND_RANK in gen.jl)
const LABELS = ["NOT VERIFIED against R", "Group member, not itemised", "Group result only; this function itself NOT VERIFIED against R", "Recorded comparison, counts not reconciled", "Measured with gaps", "Recorded as matching R (details below)", "Measured"]
rank(l) = findfirst(==(l), LABELS)
unesc(x) = replace(string(x), "&amp;" => "&", "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"")
pagelabel = Dict{String,String}()
idx = read(joinpath(HTML, "reference", "index.html"), String)
home = read(joinpath(HTML, "index.html"), String)
occursin("GPL-2.0-or-later", home) && occursin("Wolfgang Viechtbauer", home) || push!(bad, "home lacks GPL notice or credit")
for line in eachline(joinpath(ROOT, "_build", "exports.tsv"))
    n, p = split(line, '\t')
    global nexp += 1
    isfile(joinpath(HTML, p)) || (push!(bad, "export $n has no page ($p)"); continue)
    occursin("href=\"$(basename(p))\"", idx) || push!(bad, "export $n is not linked from the reference index")
    pg = read(joinpath(HTML, p), String)
    sm = match(r"<strong>Status: ([^<]*)</strong>", pg)
    (sm !== nothing && unesc(sm.captures[1]) in LABELS) || push!(bad, "export $n page has no verification status from the policy list")
end
# ---- one label per function on every page
for line in eachline(joinpath(ROOT, "_build", "exports.tsv"))
    n, p = split(line, '\t')
    sm = match(r"<strong>Status: ([^<]*)</strong>", read(joinpath(HTML, p), String))
    sm === nothing || (pagelabel[n] = unesc(sm.captures[1]))
end
for m in eachmatch(r"<tr><td><a href=\"([^\"]+\.html)\"><code>([^<]*)</code></a>.*?<span class=\"badge [a-z]+\">([^<]*)</span></td></tr>"s, idx)
    nm = unesc(m.captures[2])
    haskey(pagelabel, nm) && unesc(m.captures[3]) != pagelabel[nm] && push!(bad, "label differs for $nm: Reference index '$(unesc(m.captures[3]))' vs its page '$(pagelabel[nm])'")
end
# Plots page and the Python-and-Julia blocks must use the same label as the function's own page
let pl = read(joinpath(HTML, "plots.html"), String), nrow = 0
    for m in eachmatch(r"<tr><td><a href=\"[^\"]+\"><code>([^<]*)</code></a>(?:<span[^>]*>[^<]*</span>)?</td>(.*?)</tr>"s, pl)
        b = match(r"<span class=\"badge [a-z]+\">([^<]*)</span>", m.captures[2])
        (b === nothing || !haskey(pagelabel, unesc(m.captures[1]))) && continue
        nrow += 1
        unesc(b.captures[1]) == pagelabel[unesc(m.captures[1])] || push!(bad, "label differs for $(m.captures[1]): Plots '$(unesc(b.captures[1]))' vs its page '$(pagelabel[unesc(m.captures[1])])'")
    end
    nrow > 0 || push!(bad, "plots: no labelled rows found")
end
for line in eachline(joinpath(ROOT, "_build", "exports.tsv"))
    n, p = split(line, '\t'); pg = read(joinpath(HTML, p), String)
    jm = match(r"<th>Status</th><td>[^<]*</td><td>([^<]*)</td>", pg)
    jm !== nothing && haskey(pagelabel, n) && unesc(jm.captures[1]) != pagelabel[n] && push!(bad, "label differs for $n: Julia column of the Python-and-Julia block '$(unesc(jm.captures[1]))' vs the page '$(pagelabel[n])'")
    occursin(r"Julia is (?:Measured against R|Recorded as matching|Group member)", pg) && !occursin("Julia is $(pagelabel[n]).", pg) && push!(bad, "$n: the Python-and-Julia detail line names a Julia label other than the page label")
end
let v = read(joinpath(HTML, "verification.html"), String)
    occursin("Julia is Measured against R (group result)", v) && push!(bad, "verification: old Julia label 'Measured against R (group result)' in the Python-and-Julia table")
end
let cmp = read(joinpath(HTML, "compared-with-r.html"), String)
    for m in eachmatch(r"<div class=\"cmp-entry\"[^>]*data-native=\"([^\"]*)\">(.*?)</div>"s, cmp)
        nn = unesc(m.captures[1]); st = match(r"<strong class=\"cmp-status\">([^<]*)</strong>", m.captures[2])
        (st === nothing || isempty(nn)) && continue
        cands = String[string(first(split(nn, r"[ (]")))]
        mm = match(r"also ([^)]*)\)", nn); mm === nothing || append!(cands, strip.(split(mm.captures[1], ",")))
        ls = [pagelabel[c] for c in cands if haskey(pagelabel, c)]
        isempty(ls) && continue
        want = ls[argmin(rank.(ls))]
        unesc(st.captures[1]) == want || push!(bad, "label differs for $nn: Compared with R '$(unesc(st.captures[1]))' vs Reference page '$want'")
    end
end
# Verification: group status never stronger than the label of a name that is a plain member, and every row has a label
let v = read(joinpath(HTML, "verification.html"), String)
    for m in eachmatch(r"<tr id=\"([^\"]+)\"><td>(.*?)</td><td><span class=\"badge [a-z]+\">([^<]*)</span>"s, v)
        unesc(m.captures[3]) in LABELS || push!(bad, "verification row $(m.captures[1]) has an unknown label")
    end
    # counts typed in prose must agree with the table
    pm = match(r"Pairs: (\d+)\. Of these, (\d+) are marked DIFFER, (\d+) are NOT COMPARABLE .*? and (\d+) are marked SAME", v)
    if pm === nothing; push!(bad, "verification: pair counts sentence missing")
    else
        np = parse.(Int, pm.captures)
        np[1] == np[2] + np[3] + np[4] || push!(bad, "verification: pair counts do not add up $np")
        for (k, fl) in ((2, "DIFFER"), (3, "NOT COMPARABLE"), (4, "SAME"))
            count("<strong>$fl</strong><br>", v) == np[k] || push!(bad, "verification: $fl count $(np[k]) differs from the table ($(count("<strong>$fl</strong><br>", v)))")
        end
    end
    # a group that says counts are not reconciled must not carry a stronger label
    for m in eachmatch(r"<tr id=\"([^\"]+)\">(.*?)</tr>"s, v)
        occursin("Counts not reconciled:", m.captures[2]) && !occursin(">Recorded comparison, counts not reconciled<", m.captures[2]) && push!(bad, "verification row $(m.captures[1]) says counts are not reconciled but has another label")
    end
end
# the Home page counts add up
let h = read(joinpath(HTML, "index.html"), String)
    m = match(r"(\d+) named items you can call in all: (\d+) functions and (\d+) types\. The (\d+) types are (\d+) result types .*? and (\d+) data types", h)
    if m === nothing; push!(bad, "home: item counts sentence missing")
    else
        c = parse.(Int, m.captures)
        (c[1] == c[2] + c[3] && c[1] == nexp && c[3] == c[4] && c[4] == c[5] + c[6]) || push!(bad, "home: counts do not add up $c (exports $nexp)")
    end
    ks = [parse(Int, x.captures[1]) for x in eachmatch(r"<strong>(\d+)</strong> (?:Measured|Measured with gaps|Recorded as matching R \(details below\)|Recorded comparison, counts not reconciled|Group result only[^;<]*; this function itself NOT VERIFIED against R|Group member, not itemised|NOT VERIFIED against R)", h)]
    (length(ks) == 7 && sum(ks) == nexp) || push!(bad, "home: label counts $ks do not add up to $nexp")
end
# every "N of M" in the prose of Limitations must use numbers that occur on the Verification page
let v = replace(read(joinpath(HTML, "verification.html"), String), r"<[^>]+>" => " "), l = replace(read(joinpath(HTML, "limitations.html"), String), r"<[^>]+>" => " ")
    nums = Set(m.match for m in eachmatch(r"\b\d+\b", v))
    for m in eachmatch(r"\b(\d+) of (\d+)\b", l)
        (m.captures[1] in nums && m.captures[2] in nums) || push!(bad, "limitations: '$(m.match)' uses numbers not on the Verification page")
    end
end
# blanket claims that the site's own records do not support
for f in files
    txt = replace(read(f, String), r"<[^>]+>" => " ")
    startswith(relpath(f, HTML), "news/") && continue
    for pat in ("were not loosened", "not loosened by default", "Plots look similar", "plots look like R", "agree to about", "agree to the last digits")
        occursin(pat, txt) && !occursin("so nothing here says the plots look like R", txt) && push!(bad, "$(relpath(f, HTML)): unsupported wording: $pat")
    end
end
navwant = ["Home", "Getting started", "Examples", "Reference", "Verification", "Plots", "Limitations", "Base functions", "Compared with R", "News"]
nbadnav = 0
for f in files
    m = match(r"<nav class=\"nav\"[^>]*>(.*?)</nav>"s, read(f, String))
    got = m === nothing ? String[] : [x.captures[1] for x in eachmatch(r">([^<]+)</a>", m.captures[1])]
    got == navwant || (global nbadnav += 1; push!(bad, "$(relpath(f, HTML)): navbar order $got"))
end
pk = read(joinpath(ROOT, "shared", "pkgdown-0031b3e.json"), String)
for t in [m.captures[1] for m in eachmatch(r"\"title\": \"([^\"]+)\"", pk)]
    id = replace(lowercase(t), r"[^a-z0-9]+" => "-")
    occursin("id=\"$id\"", idx) || push!(bad, "reference index lacks section $t")
end
occursin("id=\"julia-side-types-and-helpers\"", idx) || push!(bad, "reference index lacks the final section")
for line in eachline(joinpath(ROOT, "_build", "exports.tsv"))
    n, p = split(line, '\t')
    occursin("Compared with Python", read(joinpath(HTML, p), String)) || push!(bad, "export $n page lacks the Python comparison block")
end
for f in files
    s = read(f, String)
    (occursin("GPL-2.0-or-later", s) && occursin("Wolfgang Viechtbauer", s)) || push!(bad, "$(relpath(f, HTML)): footer lacks GPL or credit")
end
# ---- worked examples: every spec has a page, linked from the index; every claimed match is backed by a number
using JSON
esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
exidx = read(joinpath(HTML, "examples", "index.html"), String)
nex = 0
for f in sort(readdir(joinpath(ROOT, "examples"))); endswith(f, ".json") || continue
    d = JSON.parsefile(joinpath(ROOT, "examples", f)); id = d["id"]; global nex += 1
    pf = joinpath(HTML, "examples", id * ".html")
    isfile(pf) || (push!(bad, "example $id has no page"); continue)
    occursin("href=\"$(id).html\"", exidx) || push!(bad, "example $id is not linked from the examples index")
    pg = read(pf, String)
    nums = [r["abs_diff_julia"] for r in d["comparison"] if get(r, "abs_diff_julia", nothing) isa Real]
    provs = [string(get(r, "r_provenance", "")) for r in d["comparison"]]
    all(!isempty, provs) || push!(bad, "example $id: a comparison row has no r_provenance")
    pol_measured = !isempty(nums) && length(nums) == length(d["comparison"]) && all(p -> startswith(p, "5.3-4") && !occursin("rounded", p), provs) &&
        !occursin("5.0-1", string(d["r_source"]) * join(d["not_verified"], " ")) && all(x -> occursin(r"^\W*The\W*$", x), d["not_verified"])
    (d["status"] == "measured") == pol_measured || push!(bad, "example $id: status '$(d["status"])' disagrees with the policy computed from its record")
    if pol_measured
        occursin("<span class=\"badge ok\">measured</span>", pg) || push!(bad, "example $id lacks the measured badge")
        occursin("partly measured", pg) && push!(bad, "example $id is measured but the page says partly measured")
    else
        occursin("<span class=\"badge partial\">partly measured</span>", pg) || push!(bad, "example $id lacks the partly measured badge")
        occursin("<span class=\"badge ok\">measured</span>", pg) && push!(bad, "example $id is not measured but the page has the measured badge")
        occursin("5.0-1", string(d["r_source"])) && !occursin("metafor 5.0-1", pg) && push!(bad, "example $id: page does not say R was run on 5.0-1")
    end
    occursin(r"<h2[^>]*>R metafor 5.3-4 reference output</h2>", pg) && push!(bad, "example $id: heading claims 5.3-4 output over blocks that were not run on 5.3-4")
    for r in d["comparison"]; occursin(esc(string(get(r, "r_provenance", ""))), pg) || push!(bad, "example $id: provenance missing: $(r["quantity"])"); end
    # the Julia code block must equal the spec, and use the package name Metafor
    jm = match(r"<h2[^>]*>Julia code</h2><pre class=\"code\">(.*?)</pre>"s, pg)
    (jm !== nothing && jm.captures[1] == esc(d["julia_code"])) || push!(bad, "example $id: Julia code block differs from the spec")
    occursin("using Metafor", d["julia_code"]) || push!(bad, "example $id: spec Julia code lacks 'using Metafor'")
    occursin("MetaforPort", pg) && push!(bad, "example $id: mentions MetaforPort")
    for pat in ("planning/", "MORNING", "-REPORT.md", "PROVENANCE-", "lane report", "Counts are copied")
        occursin(pat, pg) && push!(bad, "example $id: internal text on the page: $pat")
    end
    # counts typed in the notes must equal the table
    for m in eachmatch(r"\b[Aa]ll (\d+) (?:rows|compared quantities)\b|over the (\d+) values", string(d["notes"]))
        c = parse(Int, something(m.captures[1], m.captures[2]))
        c == length(d["comparison"]) || push!(bad, "example $id: notes say $c rows but the table has $(length(d["comparison"]))")
    end
    occursin(r"run only on metafor 5\.0-1|R was not run for this page|does not say which version", pg) || !occursin("5.0-1", string(d["r_source"])) || push!(bad, "example $id: page does not say which R version ran the R code")
    for r in d["comparison"]
        occursin(esc(r["quantity"]), pg) || push!(bad, "example $id: quantity missing: $(r["quantity"])")
        v = get(r, "abs_diff_julia", nothing)
        if v isa Real
            occursin(esc(string(v)), pg) || push!(bad, "example $id: difference $(v) for $(r["quantity"]) not on the page")
        else
            occursin("NOT VERIFIED", pg) || push!(bad, "example $id: row without a number is not marked NOT VERIFIED")
        end
    end
    # an item that is only the template artifact "The." has no content and is not shown (explain.jl: skip_nv)
    for x in d["not_verified"]; occursin(r"^\W*The\W*$", x) && continue; occursin(esc(x), pg) || push!(bad, "example $id: NOT VERIFIED item missing"); end
    for k in ("r_code", "r_output", "python_output", "julia_output", "data_access"); occursin(esc(d[k]), pg) || push!(bad, "example $id: $k missing"); end
    (occursin("No dataset rows", pg) && occursin("Wolfgang Viechtbauer", pg)) || push!(bad, "example $id: data note or credit missing")
end
nex == 6 || push!(bad, "expected 6 example specs, found $nex")
# ---- extra pages: base functions and comparison with R (status words copied from the data files)
let bf = joinpath(HTML, "base-functions.html"), cf = joinpath(HTML, "compared-with-r.html")
    isfile(bf) && isfile(cf) || push!(bad, "base-functions.html or compared-with-r.html missing")
    if isfile(cf)
        cmp = read(cf, String)
        allowed = LABELS
        ents = collect(eachmatch(r"<div class=\"cmp-entry\"[^>]*data-native=\"([^\"]*)\">(.*?)</div>"s, cmp))
        isempty(ents) && push!(bad, "compared-with-r.html has no entries")
        exp_pages = Dict(split(l, '\t')[1] => split(l, '\t')[2] for l in eachline(joinpath(ROOT, "_build", "exports.tsv")))
        for m in ents
            st = match(r"<strong class=\"cmp-status\">([^<]*)</strong>", m.captures[2])
            (st !== nothing && st.captures[1] in allowed) || push!(bad, "compared-with-r.html: entry '$(m.captures[1])' has a status outside $allowed")
            nn = m.captures[1]
            # an entry whose text says the counts are not reconciled must not carry a strong label
            (occursin("not reconciled", m.captures[2]) && st !== nothing && rank(st.captures[1]) > rank("Recorded comparison, counts not reconciled")) && push!(bad, "compared-with-r.html: entry '$nn' says counts are not reconciled but has the label $(st.captures[1])")
            if !isempty(nn) && haskey(exp_pages, nn) && isfile(joinpath(HTML, exp_pages[nn]))
                occursin("href=\"reference/$(basename(exp_pages[nn]))\"", m.captures[2]) || push!(bad, "compared-with-r.html: entry '$nn' does not link to its reference page")
            end
        end
    end
    if isfile(bf)
        b = read(bf, String)
        nunconf = count("not confirmed yet", lowercase(b))
        nunconf >= 1 || push!(bad, "base-functions.html: unconfirmed rows are not labelled 'not confirmed yet'")
    end
    for f in (bf, cf)
        isfile(f) || continue
        txt = lowercase(replace(read(f, String), r"<[^>]+>" => " "))
        occursin(r"\bports?\b|\bported\b", txt) && push!(bad, "$(basename(f)): contains the word port")
        occursin(r"\b(lane|lead's)\b|planning/|\.md\b", txt) && push!(bad, "$(basename(f)): internal wording")
    end
end
# ---- wording: the word "port" never appears in page text
nport = 0
for f in files
    txt = replace(read(f, String), r"<[^>]+>" => " ")
    occursin(r"\bport(?:s|ed|ing)?\b"i, txt) && (global nport += 1; push!(bad, "$(relpath(f, HTML)): contains the word port"))
end
for f in files
    txt = replace(read(f, String), r"<[^>]+>" => " ")
    f == joinpath(HTML, "news", "r-news.html") && continue
    startswith(relpath(f, HTML), "examples") && continue
    for pat in ("Counts are copied", "lane report", "MORNING", "planning/overnight", "-REPORT.md", "MetaforPort", "oracle", "(me)", "the lead", "planning/", "PROVENANCE-", "COVERAGE.md", "development stream", "summary report", "project report", "m2/")
        (pat == "the lead" ? occursin(r"\bthe lead\b", txt) : occursin(pat, txt)) && push!(bad, "$(relpath(f, HTML)): internal text: $pat")
    end
    occursin(r"\b[WS][1-6]\b(?! errors)", txt) && push!(bad, "$(relpath(f, HTML)): internal stream name (W1..W6 or S1..S6)")
    occursin(r"\b[Ll]anes?\b|\b[WS]\d-REPORT|MORNING\.md|\.md\b(?!\))", replace(txt, "NEWS.md" => "")) && push!(bad, "$(relpath(f, HTML)): internal file or lane wording")
end
println("examples checked: ", nex, "; pages containing the word port: ", nport)
println("html files: ", length(files), "; internal links checked: ", nlinks, " (with fragment: ", nfrag, "); external links not checked: ", nexternal)
println("exports with a page and a status: ", nexp, "; pages with a wrong navbar: ", nbadnav)
if isempty(bad)
    println("LINK CHECK PASSED")
else
    foreach(println, first(bad, 50)); println(length(bad), " problem(s)"); exit(1)
end
