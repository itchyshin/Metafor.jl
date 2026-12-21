# SPDX-License-Identifier: GPL-2.0-only
# Link check for the built site (docs-port/_build/html, or METAFOR_BUILD_DIR/html): internal links and fragments resolve, every export has a page,
# every export page carries a status, GPL notice and credit on every page. Exit 1 on any failure.
const ROOT = @__DIR__
const WORK = get(ENV, "METAFOR_WORK", joinpath(homedir(), "metafor-work"))
const BUILDDIR = get(ENV, "METAFOR_BUILD_DIR", joinpath(ROOT, "_build"))
const HTML = joinpath(BUILDDIR, "html")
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
# the one status policy: these labels, weakest first (No R counterpart last: it is not a degree of agreement) (must equal STATUS_LABEL and KIND_RANK in gen.jl)
const LABELS = ["Not verified", "Group member, not itemised", "Group result only; this function itself not verified", "Translation test against R", "Recorded comparison, counts not reconciled", "Partly matches R", "Matches R, tolerance not recorded", "Measured", "No R counterpart"]
# a translation-test label carries its counts: "Translation test against R: N of M assertions passed"
normlab(l) = replace(replace(replace(string(l), r"^Translation test against R: \d+ of \d+ assertions passed$" => "Translation test against R"), r"^Measured, \d+ cases? set aside$" => "Measured"), r"^Measured; \d+ failing cases? set aside \(.*\)$" => "Measured")
rank(l) = findfirst(==(normlab(l)), LABELS)
unesc(x) = replace(string(x), "&amp;" => "&", "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"")
pagelabel = Dict{String,String}()
idx = read(joinpath(HTML, "reference", "index.html"), String)
home = read(joinpath(HTML, "index.html"), String)
occursin("GPL-2.0-only", home) && occursin("Wolfgang Viechtbauer", home) || push!(bad, "home lacks GPL notice or credit")
for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
    n, p = split(line, '\t')
    global nexp += 1
    isfile(joinpath(HTML, p)) || (push!(bad, "export $n has no page ($p)"); continue)
    occursin("href=\"$(basename(p))\"", idx) || push!(bad, "export $n is not linked from the reference index")
    pg = read(joinpath(HTML, p), String)
    sm = match(r"<strong>Status: (?:<span class=\"badge [a-z]+\">)?([^<]*)(?:</span>)?</strong>", pg)
    (sm !== nothing && normlab(unesc(sm.captures[1])) in LABELS) || push!(bad, "export $n page has no verification status from the policy list")
end
# ---- one label per function on every page
for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
    n, p = split(line, '\t')
    sm = match(r"<strong>Status: (?:<span class=\"badge [a-z]+\">)?([^<]*)(?:</span>)?</strong>", read(joinpath(HTML, p), String))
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
for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
    n, p = split(line, '\t'); pg = read(joinpath(HTML, p), String)
    jm = match(r"<th>Status</th><td>[^<]*</td><td>([^<]*)</td>", pg)
    jm !== nothing && haskey(pagelabel, n) && unesc(jm.captures[1]) != pagelabel[n] && push!(bad, "label differs for $n: Julia column of the Python-and-Julia block '$(unesc(jm.captures[1]))' vs the page '$(pagelabel[n])'")
    occursin(r"Julia is (?:Measured|Matches R|Partly matches|Recorded comparison|Group member|Group result|Not verified|No R counterpart|Translation test against R)", pg) && !occursin("Julia is $(pagelabel[n]).", pg) && push!(bad, "$n: the Python-and-Julia detail line names a Julia label other than the page label")
end
let v = read(joinpath(HTML, "three-way.html"), String)   # the Python-and-Julia table of evidence groups is on the three-way page
    occursin("Julia is Measured against R (group result)", v) && push!(bad, "three-way: old Julia label 'Measured against R (group result)' in the Python-and-Julia table")
end
let cmp = read(joinpath(HTML, "compared-with-r.html"), String)
    for m in eachmatch(r"<div class=\"cmp-entry\"[^>]*data-native=\"([^\"]*)\">(.*?)</div>"s, cmp)
        nn = unesc(m.captures[1]); st = match(r"<strong class=\"cmp-status[^\"]*\">([^<]*)</strong>", m.captures[2])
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
    for m in eachmatch(r"<tr id=\"([^\"]+)\"[^>]*><td>(.*?)</td><td><span class=\"badge [a-z]+\">([^<]*)</span>"s, v)
        normlab(unesc(m.captures[3])) in LABELS || push!(bad, "verification row $(m.captures[1]) has an unknown label")
    end
    # counts typed in prose must agree with the table (the Python-and-Julia pairs are on the three-way page)
    v = read(joinpath(HTML, "three-way.html"), String)
    pm = match(r"Pairs: (\d+)\. Of these, (\d+) are marked DIFFER, (\d+) are NOT COMPARABLE .*? and (\d+) are marked SAME\. Another (\d+) rows are marked TYPE PAIRING", v)
    if pm === nothing; push!(bad, "three-way: pair counts sentence missing")
    else
        np = parse.(Int, pm.captures)
        np[1] == np[2] + np[3] + np[4] + np[5] || push!(bad, "verification: pair counts do not add up $np")
        for (k, fl) in ((2, "DIFFER"), (3, "NOT COMPARABLE"), (4, "SAME"), (5, "TYPE PAIRING"))
            count("<strong>$fl</strong><br>", v) == np[k] || push!(bad, "verification: $fl count $(np[k]) differs from the table ($(count("<strong>$fl</strong><br>", v)))")
        end
    end
    # a group that says counts are not reconciled must not carry a stronger label
    for m in eachmatch(r"<tr id=\"([^\"]+)\"[^>]*>(.*?)</tr>"s, v)
        occursin("Counts not reconciled:", m.captures[2]) && !occursin(">Recorded comparison, counts not reconciled<", m.captures[2]) && push!(bad, "verification row $(m.captures[1]) says counts are not reconciled but has another label")
    end
end
# ---- the one status rule, recomputed for every Verification row from the figures written on the row (gen.jl rule_attrs)
let v = read(joinpath(HTML, "verification.html"), String), nrule = 0, rowtol = Dict{String,String}(), rowctol = Dict{String,String}()
    strip_(x) = strip(replace(unesc(replace(x, r"<[^>]+>" => " ")), r"\s+" => " "))
    for m in eachmatch(r"<tr id=\"([^\"]+)\" data-conflict=\"(\d)\" data-gaps=\"(\d)\" data-failed=\"(\d)\" data-limit=\"(\d)\" data-cases=\"(\d*)\" data-matched=\"(\d*)\" data-tol=\"([^\"]*)\" data-casetol=\"([^\"]*)\" data-tr=\"([^\"]*)\" data-setaside=\"(\d+)\">(.*?)</tr>"s, v)
        nrule += 1
        id = m.captures[1]; conflict, gaps, failed, limit = m.captures[2] == "1", m.captures[3] == "1", m.captures[4] == "1", m.captures[5] == "1"
        cases = tryparse(Int, m.captures[6]); matched = tryparse(Int, m.captures[7]); tol = unesc(m.captures[8]); casetol = unesc(m.captures[9]); trc = m.captures[10]; nset = parse(Int, m.captures[11]); row = m.captures[12]
        lab = match(r"<span class=\"badge [a-z]+\">([^<]*)</span>", row)
        nocount = cases === nothing || matched === nothing
        want = conflict ? LABELS[5] : (nset > 0 && gaps && !failed && !limit && !isempty(tol) && !nocount && matched + nset == cases) ? LABELS[8] : (gaps || failed || limit || (!nocount && matched < cases)) ? LABELS[6] : (nocount || isempty(tol)) ? LABELS[7] : LABELS[8]
        # translation-test groups: their own rule, N of M assertions passed (a run that did not finish: Not verified)
        if !isempty(trc)
            tp, tt = parse.(Int, split(trc, "|"))
            want = tt == 0 ? LABELS[1] : "Translation test against R: $tp of $tt assertions passed"
            sum(parse.(Int, [x.captures[1] for x in eachmatch(r"(\d+) pass", strip_(row))]); init = 0) == tp || tt == 0 || push!(bad, "verification row $id: translation-test count $tp is not the sum of the passes in the row")
        end
        (lab !== nothing && (nset > 0 ? (want == LABELS[8] && unesc(lab.captures[1]) == "Measured, $nset case$(nset == 1 ? "" : "s") set aside") : unesc(lab.captures[1]) == want)) || push!(bad, "verification row $id: label '$(lab === nothing ? "" : unesc(lab.captures[1]))' but the rule gives '$want'")
        # the rule inputs must be what the row shows
        rc = match(r"<td class=\"rcases\">(.*?)</td>"s, row); rs = match(r"<td class=\"result\">(.*?)</td>"s, row)
        gc = match(r"<td class=\"gapcell\">(.*?)</td>"s, row); tc = match(r"<td class=\"tolcell\">(.*?)</td>"s, row)
        (rc === nothing || rs === nothing || gc === nothing || tc === nothing) && (push!(bad, "verification row $id: a rule column is missing"); continue)
        rec = strip_(rc.captures[1]) * " " * strip_(rs.captures[1]) * " " * strip_(gc.captures[1])
        conflict == occursin("Counts not reconciled:", rs.captures[1]) || push!(bad, "verification row $id: conflict flag does not match the row text")
        gaps == !(lowercase(strip_(gc.captures[1])) in ("none recorded", "none")) || push!(bad, "verification row $id: gaps flag does not match the gap column")
        for x in (cases, matched); x === nothing || occursin(string(x), rec) || push!(bad, "verification row $id: count $x is not in the row"); end
        failed == occursin(r"\b[1-9]\d* (?:fail|broken)", strip_(rs.captures[1])) || push!(bad, "verification row $id: failed-test flag does not match the Result column")
        toks = isempty(tol) ? String[] : split(tol, "|"); ctoks = isempty(casetol) ? String[] : split(casetol, "|")
        strip_(tc.captures[1]) == (isempty(toks) ? "not recorded" : join(toks, "; ")) * (isempty(ctoks) ? "" : " (for the cases named in the gap column only: " * join(ctoks, "; ") * ")") || push!(bad, "verification row $id: Tolerance column differs from the recorded tolerance")
        # a group tolerance must be written in the R test cases or Result column; a per-case one in the gap column
        for t in toks; occursin(t, strip_(rc.captures[1]) * " " * strip_(rs.captures[1])) || push!(bad, "verification row $id: group tolerance '$t' is not in the R test cases or Result column"); end
        for t in ctoks; occursin(t, strip_(gc.captures[1])) || push!(bad, "verification row $id: per-case tolerance '$t' is not in the gap column"); end
        rowtol[id] = join(toks, "; "); rowctol[id] = join(ctoks, "; ")
    end
    nrule == count("<tr id=\"", split(v, "<h2 id=\"python-and-julia-compared\">")[1]) - 0 || push!(bad, "verification: $nrule rows carry the rule figures, but the group table has more rows")
    nrule > 0 || push!(bad, "verification: no row carries the rule figures")
    # the tolerance paragraph lists exactly the tolerances shown in the rows
    tl = match(r"<span id=\"tol-list\">(.*?)</span>"s, v)
    if tl === nothing; push!(bad, "verification: tolerance list missing")
    else
        got = Dict(m.captures[1] => unesc(m.captures[2]) for m in eachmatch(r"<a href=\"#([^\"]+)\"><strong>[^<]*</strong></a> \(([^)]*)\)", tl.captures[1]))
        got == Dict(k => x for (k, x) in rowtol if !isempty(x)) || push!(bad, "verification: tolerance paragraph $got differs from the rows")
    end
    cl = match(r"<span id=\"casetol-list\">(.*?)</span>"s, v)
    if cl === nothing; push!(bad, "verification: per-case tolerance list missing")
    else
        got = Dict(m.captures[1] => unesc(m.captures[2]) for m in eachmatch(r"<a href=\"#([^\"]+)\"><strong>[^<]*</strong></a> \(([^)]*)\)", cl.captures[1]))
        got == Dict(k => x for (k, x) in rowctol if !isempty(x)) || push!(bad, "verification: per-case tolerance paragraph $got differs from the rows")
    end
    # the rule is shown, word for word, on the two pages that use it
    rules = String[]
    for f in ("verification.html", "compared-with-r.html")
        pg = read(joinpath(HTML, f), String)
        r1 = match(r"<ol class=\"status-rule\">(.*?)</ol>.*?<ul class=\"status-rule-names\">(.*?)</ul>"s, pg)
        r1 === nothing ? push!(bad, "$f: the status rule is not shown") : push!(rules, strip_(r1.captures[1] * " " * r1.captures[2]))
    end
    length(unique(rules)) <= 1 || push!(bad, "the status rule text differs between Verification, Reference and Compared with R")
end
# fitstats and its siblings tell one story, including the R 5.3-4 cross-check
for n in ("fitstats", "logLik", "deviance", "AIC", "BIC", "nobs", "df_residual", "fitted")
    p = [split(l, '\t')[2] for l in eachline(joinpath(BUILDDIR, "exports.tsv")) if split(l, '\t')[1] == n]
    isempty(p) && continue
    occursin("R 5.3-4 cross-check, simulated data", read(joinpath(HTML, p[1]), String)) || push!(bad, "$n page lacks the shared fit-statistics story")
end
# the Home page counts add up
let h = read(joinpath(HTML, "index.html"), String)
    m = match(r"(\d+) named items you can call in all: (\d+) functions and (\d+) types\. The (\d+) types are (\d+) result types .*? and (\d+) data types", h)
    if m === nothing; push!(bad, "home: item counts sentence missing")
    else
        c = parse.(Int, m.captures)
        (c[1] == c[2] + c[3] && c[1] == nexp && c[3] == c[4] && c[4] == c[5] + c[6]) || push!(bad, "home: counts do not add up $c (exports $nexp)")
    end
    ks = [parse(Int, x.captures[1]) for x in eachmatch(r"<strong>(\d+)</strong> (?:Measured|Partly matches R|Matches R, tolerance not recorded|Translation test against R|Recorded comparison, counts not reconciled|Group result only; this function itself not verified|Group member, not itemised|Not verified|No R counterpart)", h)]
    (length(ks) == 9 && sum(ks) == nexp) || push!(bad, "home: label counts $ks do not add up to $nexp")
    if length(ks) == 9   # the headline sentence, on every page that states it, agrees with the label counts
        want = "$(ks[1]) of $(nexp - ks[9]) comparable names are Measured, plus $(ks[9]) Julia helpers with no R counterpart. Set-asides apply and are listed on each function's page."
        for rel in ("index.html", "verification.html", joinpath("reference", "index.html"))
            occursin(want, read(joinpath(HTML, rel), String)) || push!(bad, "$rel: headline sentence missing or different: $want")
        end
    end
end
# every "N of M" in the prose of Limitations must use numbers that occur on the Verification page
let v = replace(read(joinpath(HTML, "verification.html"), String) * read(joinpath(HTML, "three-way.html"), String), r"<[^>]+>" => " "), l = replace(read(joinpath(HTML, "limitations.html"), String), r"<[^>]+>" => " ")
    nums = Set(m.match for m in eachmatch(r"\b\d+\b", v))
    for m in eachmatch(r"\b(\d+) of (\d+)\b", l)
        (m.captures[1] in nums && m.captures[2] in nums) || push!(bad, "limitations: '$(m.match)' uses numbers not on the Verification page")
    end
end
# the BLAS statement on the Verification page (14 Dec 2026): present, names both libraries, and does not claim a measured effect
let v = replace(read(joinpath(HTML, "verification.html"), String), r"<[^>]+>" => " ")
    for need in ("Reference values and the linear-algebra library (BLAS)", "vecLib", "libblastrampoline", "has not been measured", "not a confirmed cause", "R compared with itself on a different BLAS", "made for the other version of metafor, not for Julia", "78 of 86", "LAPACK build (the eigen routine)", "assumes R linked to its reference BLAS", "ground truth throughout")
        occursin(need, v) || push!(bad, "verification: the BLAS statement lacks: $need")
    end
    occursin(r"Julia \d+\.\d+\.\d+, \w+", v) || push!(bad, "verification: the BLAS statement does not name the Julia version and architecture")
    for pat in ("BLAS was not the cause", "BLAS has no effect", "the BLAS is verified", "verified with another BLAS", "the record calls this an inference", "reproduced in Julia from R", "BLAS and LAPACK build of each platform", "match-r.html#")
        occursin(pat, v) && push!(bad, "verification: unsupported BLAS wording: $pat")
    end
end
# blanket claims that the site's own records do not support
for f in files
    txt = replace(read(f, String), r"<[^>]+>" => " ")
    startswith(relpath(f, HTML), "news/") && continue
    for pat in ("were not loosened", "not loosened by default", "Plots look similar", "plots look like R", "agree to about", "agree to the last digits", "gates met", "status is copied", "statuses are copied", "Status words are copied")
        occursin(pat, txt) && !occursin("so nothing here says the plots look like R", txt) && push!(bad, "$(relpath(f, HTML)): unsupported wording: $pat")
    end
end
# leftover placeholder text from the wording filters
for f in files
    txt = replace(read(f, String), r"<[^>]+>" => " ")
    for pat in ("the package source, the package source", "project notess", "group of 1 names", "cumul and the  influence")
        occursin(pat, txt) && push!(bad, "$(relpath(f, HTML)): placeholder text: $pat")
    end
    occursin("A tolerance such as <code>1e-10</code> is the largest", read(f, String)) && push!(bad, "$(relpath(f, HTML)): reads a bare 1e-10 as a tolerance")
end
navwant = ["Getting started", "Reference", "Analysis examples", "Plots", "Function map", "Tips", "Tips and notes", "Recipes", "Datasets", "Help", "FAQ", "Features", "Compared with R", "How closely we match R", "R, Python and Julia compared", "Verification", "Limitations", "News", "Updates", "Credits and links"]   # agreed list, content-shared/PAGE-PATHS.md (Home is the logo link)
nbadnav = 0
for f in files
    m = match(r"<nav class=\"nav\"[^>]*>(.*?)</nav>"s, read(f, String))
    got = m === nothing ? String[] : [x.captures[1] for x in eachmatch(r">([^<]+)</a>", m.captures[1])]
    got == navwant || (global nbadnav += 1; push!(bad, "$(relpath(f, HTML)): navbar order $got"))
end
pk = read(joinpath(ROOT, "shared", "pkgdown-0031b3e.json"), String)
for t in [m.captures[1] for m in eachmatch(r"\"title\": \"([^\"]+)\"", pk)]
    id = replace(lowercase(t), r"[^a-z0-9]+" => "-")
    t in ("Package Introduction", "Miscellaneous Documentation") && continue   # no exported Julia name falls in these two, so the index hides them
    occursin("id=\"$id\"", idx) || push!(bad, "reference index lacks section $t")
end
occursin("id=\"julia-side-types-and-helpers\"", idx) || push!(bad, "reference index lacks the final section")
# one site per version (Julia and R): every function page ends with the "Same function elsewhere" box (R's own page, a link to the
# Python version) and has no "Compared with Python" section; the full three-way view is three-way.html only
nbox = 0
for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
    n, p = split(line, '\t'); pg = read(joinpath(HTML, p), String)
    occursin("<div class=\"same-elsewhere\">", pg) ? (global nbox += 1) : push!(bad, "export $n page lacks the 'Same function elsewhere' box")
    occursin(r"<h2[^>]*>Compared with Python</h2>", pg) && push!(bad, "export $n page still has a 'Compared with Python' section")
end
for f in files
    rel = relpath(f, HTML)
    startswith(rel, "reference/topic-") || continue
    occursin("<div class=\"same-elsewhere\">", read(f, String)) ? (global nbox += 1) : push!(bad, "$rel: R help-topic page lacks the 'Same function elsewhere' box")
end
println("function and topic pages with the 'Same function elsewhere' box: ", nbox)
for f in files
    s = read(f, String)
    (occursin("GPL-2.0-only", s) && occursin("Wolfgang Viechtbauer", s)) || push!(bad, "$(relpath(f, HTML)): footer lacks GPL or credit")
end
# ---- one label per function across the Verification rows and the function pages; Compared with R shows one label per entry
let v = read(joinpath(HTML, "verification.html"), String), cmp = read(joinpath(HTML, "compared-with-r.html"), String)
    rowlab = Dict{String,String}(); rowweak = Dict{String,Dict{String,String}}()
    for m in eachmatch(r"<tr id=\"([^\"]+)\" data-conflict[^>]*>(.*?)</tr>"s, v)
        b = match(r"<span class=\"badge [a-z]+\">([^<]*)</span>", m.captures[2]); b === nothing && continue
        rowlab[m.captures[1]] = unesc(b.captures[1])
        rowweak[m.captures[1]] = Dict(unesc(x.captures[1]) => unesc(x.captures[2]) for x in eachmatch(r"<code>([^<]*)</code></a> \(((?:[^()]|\([^()]*\))*)\)", m.captures[2]))
        # every Partly matches R label states how many cases matched
        unesc(b.captures[1]) == "Partly matches R" && !occursin(r"class=\"small matched-note\">\((?:\d+ of \d+ matched|no matched count against a case count is recorded)\)", m.captures[2]) && push!(bad, "verification row $(m.captures[1]): Partly matches R without 'N of M matched'")
        for (n, l) in rowweak[m.captures[1]]; haskey(pagelabel, n) && pagelabel[n] != l && push!(bad, "label differs for $n: Verification row $(m.captures[1]) lists '$l', its page '$(pagelabel[n])'"); end
    end
    for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
        n, p = split(line, '\t'); pg = read(joinpath(HTML, p), String)
        g = match(r"<a href=\"\.\./verification\.html#([^\"]+)\">this group on the Verification page</a>", pg)
        (g === nothing || !haskey(pagelabel, n) || !haskey(rowlab, g.captures[1])) && continue
        want = get(rowweak[g.captures[1]], n, rowlab[g.captures[1]])
        pagelabel[n] == want || push!(bad, "label differs for $n: its page '$(pagelabel[n])' vs its Verification row '$want'")
        pagelabel[n] == "Partly matches R" && !occursin(r"<strong>Status: <span class=\"badge [a-z]+\">Partly matches R</span></strong> \((?:\d+ of \d+ matched|no matched count[^);]*) for the group[;)]", pg) && push!(bad, "$n: Partly matches R without 'N of M matched'")
    end
    for m in eachmatch(r"<td class=\"cmp-record\">([^<]*)</td>", cmp)
        occursin(r"^(?:not verified|measured|recorded as matching)"i, unesc(m.captures[1])) && push!(bad, "compared-with-r.html: a record still opens with its own status words: $(first(unesc(m.captures[1]), 60))")
    end
    length(collect(eachmatch(r"class=\"cmp-status[ \"]", cmp))) == count("class=\"cmp-record\"", cmp) || push!(bad, "compared-with-r.html: an entry lacks its status or its record")
end
# retired label names and the old two-label disclaimer must not come back (the news pages quote history and are skipped)
for f in files
    startswith(relpath(f, HTML), "news") && continue
    txt = replace(read(f, String), r"<[^>]+>" => " ")
    for pat in ("Measured with gaps", "Recorded as matching R", "It is weaker than the record's own wording", "status above can be weaker")
        occursin(pat, txt) && push!(bad, "$(relpath(f, HTML)): retired label wording: $pat")
    end
end
# the copyright line is in every footer
const COPYRIGHT = "Copyright (C) Wolfgang Viechtbauer (original R package metafor). Copyright (C) 2026 Shinichi Nakagawa, Yefeng Yang and Wolfgang Viechtbauer (Julia version). GPL-2.0-only."
for f in files
    m = match(r"<footer class=\"site-footer\">(.*?)</footer>"s, read(f, String))
    (m !== nothing && occursin(COPYRIGHT, m.captures[1])) || push!(bad, "$(relpath(f, HTML)): footer lacks the copyright line")
end
occursin(COPYRIGHT, replace(read(joinpath(HTML, "index.html"), String), r"<footer.*"s => "")) || push!(bad, "home: credit block lacks the copyright line")
# ---- R help topics, compared with the pinned Rd files themselves (not with the translated rd/*.json):
# the h2 sections of every page that shows a topic are R's, in R's order, plus at most one "Notes for Julia users" box
# at the end; the Details subsections are R's \subsection titles; every R \item is in the Arguments table; every
# argument of the live Julia signature is in it, with its live default; \dontrun code is kept; missing calls are named.
using JSON
include(joinpath(ROOT, "rdparse.jl")); using .RdParse
const RMAN = get(ENV, "METAFOR_RMAN", joinpath(dirname(get(ENV, "METAFOR_RNEWS", joinpath(WORK, "pinned-metafor-0031b3e", "metafor-0031b3ea9d76a38fde69961af957a3fe16f40c1a", "NEWS.md"))), "man"))
const LIVEARGS = JSON.parsefile(joinpath(BUILDDIR, "live-args.json"))
txt_(x) = strip(replace(unesc(replace(string(x), r"<[^>]+>" => "")), r"\s+" => " "))
normq(x) = replace(x, r"[‘’]" => "'", r"[“”]" => "\"", "`" => "")
const CELL_WORDS = ("(no Julia argument)", "(Julia only)", "(not applicable)", "(required)", "(any number)", "(not set)")
const ALIASES = Set(readlines(joinpath(BUILDDIR, "type-aliases.txt")))
const EXPORTED = Set(split(l, '\t')[1] for l in eachline(joinpath(BUILDDIR, "exports.tsv")))
# the text of one h2 section of a page (up to the next h2)
h2sec(pg, h) = (m = match(Regex("<h2[^>]*>" * h * "</h2>(.*?)(?=<h2|<section class=\"julia-notes\"|\\z)", "s"), pg); m === nothing ? nothing : m.captures[1])
# the Julia signature block at the top of a function page
lead_sig(pg) = (m = match(r"<article class=\"docstring docstring-lead\">(.*?)</article>"s, pg); m === nothing ? "" : m.captures[1])
nwords(x) = length(collect(eachmatch(r"[A-Za-z0-9]+", x)))
outside_pre(x) = replace(x, r"<pre\b.*?</pre>"s => " ")
rdparas(b) = [p for p in split(rd_text(b), r"\n\s*\n") if !isempty(strip(p))]
function check_topic_page!(bad, label, t, pg; fn = nothing, path = "")
    # R's example and its call counts are on the R check page of the reference page (r-check/<path>)
    evf = isempty(path) ? "" : joinpath(HTML, "r-check", path)
    pgx = pg * (isfile(evf) ? read(evf, String) : "")
    f = joinpath(RMAN, t * ".Rd")
    isfile(f) || (push!(bad, "$label: pinned Rd file missing for topic $t"); return 0)
    rd = rd_read(f); top = rd_top(rd)
    want = rd_sections_expected(rd)
    heads = [txt_(m.captures[1]) for m in eachmatch(r"<h2[^>]*>(.*?)</h2>"s, pg)]
    nn = count(==("Notes for Julia users"), heads)
    nn <= 1 || push!(bad, "$label: more than one Notes for Julia users box")
    nn == 1 && heads[end] != "Notes for Julia users" && push!(bad, "$label: the Notes for Julia users box is not after R's sections")
    got = filter(!=("Notes for Julia users"), heads)
    got == want || push!(bad, "$label (topic $t): sections $(got) differ from R's help page $(want)")
    # Details: R's \subsection titles, at R's levels, in R's order
    det = [b for (tg, _, b) in top if tg == "details"]
    if !isempty(det)
        m = match(r"<h2 id=\"details\">Details</h2>(.*?)(?=<h2|\z)"s, pg)
        if m === nothing
            push!(bad, "$label: Details section not found")
        else
            gs = [(m2.captures[1] == "3" ? 1 : 2, normq(txt_(m2.captures[2]))) for m2 in eachmatch(r"<h([34])>(.*?)</h\1>"s, m.captures[1])]
            ws = [(l, normq(x)) for (l, x) in rd_subsections(det[1])]
            gs == ws || push!(bad, "$label (topic $t): Details subsections differ from R's: page $(setdiff(gs, ws)) / R $(setdiff(ws, gs))")
        end
    end
    # Arguments: one row per R \item, and the cell wordings are the fixed ones
    args = [b for (tg, _, b) in top if tg == "arguments"]
    tb = match(r"<table class=\"ref args\" id=\"arguments-table\">(.*?)</table>"s, pg)
    if !isempty(args)
        if tb === nothing
            push!(bad, "$label: no Arguments table")
        else
            rcells = Set(unesc(c.captures[1]) for cell in eachmatch(r"<td class=\"rname\">(.*?)</td>"s, tb.captures[1]) for c in eachmatch(r"<code>([^<]*)</code>", cell.captures[1]))
            for it in rd_items(args[1]); it in rcells || push!(bad, "$label: R argument '$it' of $t.Rd is not in the Arguments table"); end
        end
    end
    # Author: R's own author text is kept, with the Julia version's line added after it
    au = [b for (tg, _, b) in top if tg == "author"]
    if !isempty(au)
        asec = h2sec(pg, "Author")
        if asec === nothing
            push!(bad, "$label: no Author section")
        else
            for m in eachmatch(r"\\(?:email|url)\{([^{}]*)\}", au[1])
                occursin(m.captures[1], unesc(asec)) || push!(bad, "$label: R's Author text ($(m.captures[1])) is not on the page")
            end
            occursin("Julia version (metafor for Julia)", asec) || push!(bad, "$label: the Author section lacks the Julia version's author line")
        end
    end
    # Value: every \item of R's Value section, in R's order (with repeats), is a row of the Value table
    vb = [b for (tg, _, b) in top if tg == "value"]
    if !isempty(vb)
        vsec = h2sec(pg, "Value")
        ritems = [join(g, ", ") for g in rd_item_groups(vb[1])]
        if vsec !== nothing && !isempty(ritems)
            vt = match(r"<table class=\"ref\"><thead><tr><th>Julia field</th>(.*?)</table>"s, vsec)
            if vt === nothing
                push!(bad, "$label: R's Value section has $(length(ritems)) items, the page has no Value table")
            else
                rn = String[]
                for row in eachmatch(r"<tr[^>]*><td>.*?</td><td>(.*?)</td><td>"s, vt.captures[1])
                    c = [unesc(x.captures[1]) for x in eachmatch(r"<code>([^<]*)</code>", row.captures[1])]
                    push!(rn, isempty(c) ? "" : c[1])
                end
                rr = filter(!isempty, rn)
                rr == ritems || push!(bad, "$label (topic $t): Value items differ from R's: page-only $(setdiff(rr, ritems)), R-only $(setdiff(ritems, rr)), or a different order or number of repeats ($(length(rr)) vs $(length(ritems)))")
            end
        end
    end
    # Usage: no private keyword; R's own usage is shown for comparison
    us = h2sec(pg, "Usage"); us === nothing || (us *= lead_sig(pg))   # the Julia signature heads the page
    if us !== nothing
        occursin(r"[(,;]\s*_[A-Za-z]\w*\s*=", unesc(us)) && push!(bad, "$label: a private keyword (leading underscore) is shown in the Usage lines")
        occursin(r"\b_[A-Z][A-Z0-9_]+\b", unesc(us)) && push!(bad, "$label: a private constant is shown in the Usage lines")
        occursin("id=\"julia-methods\"", us) && !occursin("id=\"r-usage\"", us) && push!(bad, "$label: R's own usage is not shown beside the Julia usage")
    end
    if tb !== nothing
        rdcodes = Set(m.captures[1] for m in eachmatch(r"\\code\{([A-Za-z][A-Za-z0-9._]*)\s*(?:=[^{}]*)?\}", rd))
        nsplat = 0
        for row in eachmatch(r"<tr><td class=\"argname\">(.*?)</td><td class=\"rname\">(.*?)</td><td class=\"default\">(.*?)</td><td>(.*?)</td></tr>"s, tb.captures[1])
            an = [unesc(c.captures[1]) for c in eachmatch(r"<code>([^<]*)</code>", row.captures[1])]
            any(x -> startswith(x, "_"), an) && push!(bad, "$label: internal argument $(an) in the Arguments table")
            occursin(r"[Pp]assed on to <code>_|<code>_[A-Za-z]", row.captures[4]) && push!(bad, "$label: an Arguments cell names an internal function ($(first(txt_(row.captures[4]), 80)))")
            txt_(row.captures[4]) in ("Julia-only argument.", "") && push!(bad, "$label: argument $(an) has no description")
            if any(x -> endswith(x, "..."), an)
                nsplat += 1
                # the Julia part of the cell, one clause per method when the methods differ
                d4 = txt_(row.captures[4]); jp = occursin("In Julia:", d4) ? split(d4, "In Julia:"; limit = 2)[2] : d4
                for cl in split(jp, r"(?<=\.) (?=For )")
                    (occursin(r"[Nn]o further|not accepted|raises an error", cl) && occursin(r"accepted (?:by|and)|not used|disregarded", cl)) && push!(bad, "$label: the splat row contradicts itself: $(first(cl, 120))")
                end
            end
            if txt_(row.captures[2]) == "(Julia only)"
                for x in an; (x in rdcodes || replace(x, "_" => ".") in rdcodes) && push!(bad, "$label: '$x' is labelled Julia only, but $t.Rd documents it"); end
            end
            occursin("(no Julia argument)", txt_(row.captures[1])) && occursin(r"In Julia(?::| this is) (?:[Tt]his is )?a keyword argument|[Pp]assed as a keyword argument", txt_(row.captures[4])) && push!(bad, "$label: a row says there is no Julia argument and that it is a Julia keyword")
            for (k, c) in enumerate(row.captures[1:3])
                occursin("<code>", c) || txt_(c) in CELL_WORDS || push!(bad, "$label: argument cell '$(txt_(c))' uses a wording outside $(CELL_WORDS)")
            end
            occursin(r"^(?:none|\(none\)|None|)$", txt_(row.captures[3])) && push!(bad, "$label: empty or 'none' default cell")
        end
        nsplat <= 1 || push!(bad, "$label: $nsplat rows for the keyword splat (one is the rule)")
        for m in eachmatch(r"\bthe (\w+) argument is not available yet"i, txt_(pg))
            occursin(Regex("<td class=\"argname\"><code>" * m.captures[1] * "</code></td><td class=\"rname\">[^<]*(?:<code>[^<]*</code>)?[^<]*</td><td class=\"default\">.*?</td><td>(?!<strong>Not available)"), tb.captures[1]) && push!(bad, "$label: the text says the $(m.captures[1]) argument is not available, the Arguments table lists it as available")
        end
        count(r"<tr><td class=\"argname\">", tb.captures[1]) == length(collect(eachmatch(r"<tr><td class=\"argname\">(.*?)</td><td class=\"rname\">(.*?)</td><td class=\"default\">(.*?)</td><td>(.*?)</td></tr>"s, tb.captures[1]))) || push!(bad, "$label: an Arguments row lacks a column")
    end
    # R's prose is all there: as many paragraphs as R's Description, Note and \section blocks; R's See also text in full
    for (tg, ti, b) in top
        h = tg == "section" ? rd_text(ti) : tg == "note" ? "Note" : tg == "description" ? "Description" : nothing
        h === nothing && continue
        sx = h2sec(pg, replace(h, r"[\\^$.|?*+()\[\]{}]" => s"\\\0")); sx === nothing && continue
        np = nwords(txt_(sx)); nr = nwords(rd_text(b))
        np >= 0.6 * nr || push!(bad, "$label (topic $t): '$h' has $np words on the page, $nr in $t.Rd (text is missing)")
    end
    sa = [b for (tg, _, b) in top if tg == "seealso"]
    if !isempty(sa)
        sx = h2sec(pg, "See also")
        (sx !== nothing && nwords(txt_(sx)) >= 0.7 * nwords(rd_text(sa[1]))) || push!(bad, "$label (topic $t): See also is shorter than R's ($(sx === nothing ? 0 : nwords(txt_(sx))) vs $(nwords(rd_text(sa[1]))) words)")
    end
    # Rd \preformatted blocks (tables, code layouts) keep their layout: shown in <pre>
    det_ = [b for (tg, _, b) in top if tg == "details"]
    if !isempty(det_)
        npre = length(collect(eachmatch(r"\\preformatted\s*\{", det_[1])))
        dx = h2sec(pg, "Details")
        (npre == 0 || (dx !== nothing && count("<pre class=\"preformatted", dx) >= npre)) || push!(bad, "$label (topic $t): $npre \\preformatted block(s) in R's Details, not all shown in <pre>")
    end
    # Usage shows only methods a reader can call: no unexported package types
    us = h2sec(pg, "Usage"); us === nothing || (us *= lead_sig(pg))   # the Julia signature heads the page
    if us !== nothing
        for m in eachmatch(r"::([A-Z][A-Za-z0-9_]*)", unesc(us))
            n = m.captures[1]
            (n in EXPORTED || n in ALIASES || isdefined(Base, Symbol(n)) || isdefined(Core, Symbol(n))) || push!(bad, "$label: Usage names the internal type $n")
        end
        occursin("::Missing)", unesc(us)) && push!(bad, "$label: Usage shows the pass-through method for missing")
    end
    # Examples: \dontrun code is kept, translated, and marked; every R call that the translation lacks is named
    full, blocks = rd_examples_code(rd)
    if !isempty(blocks)
        nr = match(r"<pre class=\"code not-run\" id=\"julia-example-not-run\">(.*?)</pre>"s, pg)
        (nr !== nothing && !isempty(strip(nr.captures[1])) && occursin("Not run by default (as in R)", pg)) || push!(bad, "$label: R's \\dontrun code ($(length(blocks)) block(s)) is not shown translated and marked 'not run by default (as in R)'")
        nr === nothing || count("## Not run:", unesc(nr.captures[1])) == length(blocks) || push!(bad, "$label: $(length(blocks)) \\dontrun block(s) in R, a different number in the not-run block")
    end
    jx = match(r"<pre class=\"code\" id=\"julia-example\">(.*?)</pre>"s, pg)
    if jx !== nothing
        code = unesc(jx.captures[1])
        for tok in (r"@rec\b", r"@step\b", r"rd_data\(", r"_harness", r"rd_load\(", r"RdRec", r"\"L\d+\"", r"\([\w./]+\.jl\)")
            occursin(tok, code) && push!(bad, "$label: the shown example still shows the recording harness ($tok)")
        end
        occursin("was run when this page was built", pg) || push!(bad, "$label: the page does not say the shown example was run at build time")
        nr = match(r"<pre class=\"code not-run\" id=\"julia-example-not-run\">(.*?)</pre>"s, pg)
        code *= nr === nothing ? "" : "\n" * unesc(nr.captures[1])
        u = [b for (tg, _, b) in top if tg == "usage"]; u = isempty(u) ? "" : u[1]
        gs = filter(g -> occursin(r"^[A-Za-z][A-Za-z0-9._]*$", g), unique(vcat([m[1] for m in eachmatch(r"\\method\{([^{}]+)\}\{[^{}]+\}", u)], [m[1] for m in eachmatch(r"(?m)^\s*([A-Za-z][A-Za-z0-9._]*)\s*\(", u)])))
        nocom(c) = join([replace(l, r"#.*$" => "") for l in split(c, '\n')], "\n")
        spans = Dict(unesc(m.captures[1]) => (parse(Int, m.captures[2]), parse(Int, m.captures[3]), unesc(m.captures[4])) for m in eachmatch(r"<span class=\"call-count\" data-fn=\"([^\"]*)\" data-r=\"(\d+)\" data-jl=\"(\d+)\" data-names=\"([^\"]*)\">", pgx))
        gap = match(r"<p class=\"notice example-gap\">(.*?)</p>"s, pgx)
        for g in gs
            r = length(collect(eachmatch(Regex("(?<![A-Za-z0-9_.\$])\\Q" * g * "\\E\\s*\\("), nocom(full))))
            r == 0 && continue
            haskey(spans, g) || (push!(bad, "$label: R's example calls $g() $r time(s), but the page gives no call count for it"); continue)
            sr, sj, names = spans[g]
            sr == r || push!(bad, "$label: call count of $g() in R's example is $r (from $t.Rd), the page says $sr")
            j = length(collect(eachmatch(Regex("(?<![A-Za-z0-9_.\$])(?:Metafor\\.(?:[A-Za-z0-9_]+\\.)*)?(?:" * names * ")\\s*\\("), nocom(code))))
            sj == j || push!(bad, "$label: call count of $g() in the shown Julia code is $j, the page says $sj")
            j < r && (gap === nothing || !occursin("<code>$(replace(g, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;"))()</code> ($j of R's $r)", gap.captures[1])) && push!(bad, "$label: the translation lacks $(r - j) call(s) of $g() and the page does not say so")
        end
    end
    # a Julia function page: every argument of its live signature is in the table, with its live default
    if fn !== nothing && haskey(LIVEARGS, fn) && tb !== nothing
        rows = Dict{String,String}()
        for row in eachmatch(r"<tr><td class=\"argname\">(.*?)</td><td class=\"rname\">.*?</td><td class=\"default\">(.*?)</td>"s, tb.captures[1])
            for c in eachmatch(r"<code>([^<]*)</code>", row.captures[1]); rows[unesc(c.captures[1])] = unesc(row.captures[2]); end
        end
        for a in LIVEARGS[fn]["args"]
            nm = a["kind"] == "kwsplat" ? a["name"] * "..." : a["name"]
            haskey(rows, nm) || (push!(bad, "$label: argument '$nm' of the live Julia signature is not in the Arguments table"); continue)
            a["kind"] == "kwsplat" && continue
            want = a["default"] === nothing ? (a["kind"] == "varargs" ? "(any number)" : "(required)") : a["default"]
            occursin(want, rows[nm]) || push!(bad, "$label: default of '$nm' is '$(txt_(rows[nm]))' on the page, '$want' in the live signature")
        end
    end
    1
end
let nfun = 0, ntop = 0, nchk = 0
    for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
        f = split(line, '\t'); (length(f) >= 3 && f[3] == "function") || continue
        nfun += 1; n = f[1]; pg = read(joinpath(HTML, f[2]), String)
        occursin(r"<h2[^>]*>Arguments</h2>", pg) || length(f) >= 4 && !isempty(f[4]) || (push!(bad, "$n: function page has no Arguments section"); continue)
        if length(f) >= 4 && !isempty(f[4])
            occursin("R help topic <code>$(f[4])</code>", pg) || push!(bad, "$n: page does not name its R help topic $(f[4])")
            if f[4] == "transf"
                occursin("href=\"transf.html#$n\"", pg) || push!(bad, "$n: stub page does not link transf.html#$n")
            else
                nchk += check_topic_page!(bad, n, f[4], pg; fn = n, path = f[2])
            end
        else
            occursin("No R help page: this is a Julia-only helper.", pg) || push!(bad, "$n: no R help topic and no Julia-only note")
            tb = match(r"<table class=\"ref args\" id=\"arguments-table\">(.*?)</table>"s, pg)
            if tb !== nothing && haskey(LIVEARGS, n)
                got = Set(unesc(c.captures[1]) for cell in eachmatch(r"<td class=\"argname\">(.*?)</td>"s, tb.captures[1]) for c in eachmatch(r"<code>([^<]*)</code>", cell.captures[1]))
                for a in LIVEARGS[n]["args"]; nm = a["kind"] == "kwsplat" ? a["name"] * "..." : a["name"]; nm in got || push!(bad, "$n: argument '$nm' of the live Julia signature is not in the Arguments table"); end
            end
        end
    end
    tops = [split(l, '\t') for l in eachline(joinpath(BUILDDIR, "topics.tsv"))]
    nrd = count(f -> endswith(f, ".json"), readdir(joinpath(ROOT, "rd")))
    length(tops) == nrd || push!(bad, "topics: $(length(tops)) listed but rd/ has $nrd")
    for (t, p) in tops
        ntop += 1
        isfile(joinpath(HTML, p)) || (push!(bad, "topic $t: page $p missing"); continue)
        pg = read(joinpath(HTML, p), String)
        occursin(r"<h2[^>]*>Author</h2>", pg) || push!(bad, "topic $t: page $p has no Author section")
        occursin("href=\"$(basename(p))\"", idx) || push!(bad, "topic $t is not listed on the reference index")
        startswith(basename(p), "topic-") && (nchk += check_topic_page!(bad, "topic page $t", t, pg; path = p))
    end
    println("function pages checked: ", nfun, "; pages compared with their pinned Rd file: ", nchk, "; R help topics: ", ntop)
end
# ---- reference pages: inline markup is rendered (no raw backticks or Rd macros), equations are typeset, no process notes
for f in files
    startswith(relpath(f, HTML), "reference") || continue
    s = read(f, String); body = outside_pre(replace(s, r"<script\b.*?</script>"s => ""))
    t = unesc(replace(body, r"<[^>]+>" => ""))
    occursin('`', t) && push!(bad, "$(relpath(f, HTML)): raw backticks in the text ($(count(==('`'), t)))")
    for pat in (r"\\dontrun", r"\\code\{", r"\\link\{", r"\\eqn\{", r"_harness", r"\(checked \d{4}-\d\d-\d\d")
        occursin(pat, t) && push!(bad, "$(relpath(f, HTML)): raw Rd markup or a process note in the text ($(pat.pattern))")
    end
    hasm = occursin(r"\$\$[^$]+\$\$|(?<![\w$])\$[^$\n<>]+\$(?![\w$])", replace(body, r"<code>.*?</code>"s => ""))
    hasm && !occursin("katex", s) && push!(bad, "$(relpath(f, HTML)): equations in \$...\$ but no KaTeX on the page")
    ex = match(r"<h2[^>]*>Examples</h2>(.*?)(?=<h2|<section class=\"julia-notes\"|\z)"s, s)
    ex !== nothing && occursin("julia-example-not-run", ex.captures[1]) && occursin(r"not-run block[^.<]*not translated|dontrun[^.<]*not translated|are not translated", replace(outside_pre(ex.captures[1]), r"<[^>]+>" => "")) && push!(bad, "$(relpath(f, HTML)): Examples says the not-run code is not translated, but its translation is shown")
end
# ---- one wording: no doubled prefixes, one wording for availability
for f in files
    t = replace(read(f, String), r"<[^>]+>" => "")
    occursin(r"\b[Nn]ot available in Julia yet\b", t) && push!(bad, "$(relpath(f, HTML)): availability worded 'not available in Julia yet' (use 'not available yet in Julia')")
    m = match(r"\b(?:In )?(Julia|Python): (?:In )?(?:Julia|Python):", t)
    m === nothing || push!(bad, "$(relpath(f, HTML)): doubled prefix '$(m.match)'")
end
# ---- worked examples: every spec has a page, linked from the index; every claimed match is backed by a number
using JSON
esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
exidx = read(joinpath(HTML, "examples", "index.html"), String)
nex = 0
for f in sort(readdir(joinpath(ROOT, "examples"))); endswith(f, ".json") || continue
    d = JSON.parsefile(joinpath(ROOT, "examples", f)); id = d["id"]; global nex += 1
    lf = joinpath(HTML, "examples", id * ".html")
    pf = joinpath(HTML, "r-check", "examples", id * ".html")   # the evidence page: R code and output, comparison table, status
    (isfile(lf) && isfile(pf)) || (push!(bad, "example $id has no lesson page or no evidence page"); continue)
    let lpg = read(lf, String)
        occursin("href=\"../r-check/examples/$(id).html\"", lpg) || push!(bad, "example $id: lesson has no link to its evidence page")
        occursin("check-badge", lpg) || push!(bad, "example $id: lesson has no check badge")
        occursin(r"<h2[^>]*>R code</h2>|<h3>R</h3>|<h2[^>]*>Comparison with R</h2>", lpg) && push!(bad, "example $id: the lesson shows R code, R output or the comparison")
        occursin(r"<h2[^>]*>Julia code</h2><pre class=\"code\">", lpg) || push!(bad, "example $id: lesson has no Julia code")
        occursin("href=\"../../examples/$(id).html\"", read(pf, String)) || push!(bad, "example $id: evidence page has no link back")
    end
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
    for k in ("r_code", "r_output", "julia_output"); occursin(esc(d[k]), pg) || push!(bad, "example $id: $k missing"); end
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
        exp_pages = Dict(split(l, '\t')[1] => split(l, '\t')[2] for l in eachline(joinpath(BUILDDIR, "exports.tsv")))
        for m in ents
            st = match(r"<strong class=\"cmp-status[^\"]*\">([^<]*)</strong>", m.captures[2])
            (st !== nothing && normlab(unesc(st.captures[1])) in allowed) || push!(bad, "compared-with-r.html: entry '$(m.captures[1])' has a status outside $allowed")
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
# a worktree path (Metafor.jl-m2/, metafor-py-m2/, m2/...) is internal; a case id whose fit is named with an underscore (L_m2/blup: fit L_m2) is not a path
const INTERNAL_M2 = r"(?<!_)m2/"
for (s, want) in (("Metafor.jl-m2/docs-port", true), ("metafor-py-m2/planning", true), ("m2/api-contract.csv", true), ("see m2/", true), ("L_m2/blup", false), ("L_m2/vcov", false))
    occursin(INTERNAL_M2, s) == want || push!(bad, "check.jl self-test: the internal-path test for m2/ reads '$s' wrongly")
end
for f in files
    txt = replace(replace(read(f, String), r"<pre\b.*?</pre>"s => (startswith(relpath(f, HTML), "plots") ? "" : s"\0")), r"<[^>]+>" => " ")
    f == joinpath(HTML, "news", "r-news.html") && continue
    startswith(relpath(f, HTML), "examples") && continue
    for pat in ("Counts are copied", "lane report", "MORNING", "planning/overnight", "-REPORT.md", "MetaforPort", "oracle", "(me)", "the lead", "planning/", "PROVENANCE-", "COVERAGE.md", "development stream", "summary report", "project report", INTERNAL_M2)
        (pat == "the lead" ? occursin(r"\bthe lead\b", txt) : occursin(pat, txt)) && push!(bad, "$(relpath(f, HTML)): internal text: $pat")
    end
    occursin(r"\bW[1-6]\b|\bS[1-25-6]\b", txt) && push!(bad, "$(relpath(f, HTML)): internal stream name (W1..W6 or S1..S6)")
    occursin(r"\b[Ll]edgers?\b|\b[Ss]econd[- ]person\b|\bproject team\b|JLFIX|\b[A-Z][A-Z0-9]+(?:-[A-Z0-9]+)+\.md\b", replace(txt, "NEWS.md" => "")) && push!(bad, "$(relpath(f, HTML)): internal jargon (ledger, second person, project team) or ticket/file name")
    occursin(r"\b[Ll]anes?\b|\b[WS]\d-REPORT|MORNING\.md|\.md\b(?!\))", replace(txt, "NEWS.md" => "")) && push!(bad, "$(relpath(f, HTML)): internal file or lane wording")
end
# ---- internal names: module, helper and source-file names of the package must not appear in page text
ninternal = 0
for f in files
    rel = relpath(f, HTML)
    (startswith(rel, "examples") || rel == joinpath("news", "r-news.html")) && continue
    t = unesc(replace(replace(replace(read(f, String), r"<script\b.*?</script>"s => ""), r"<pre\b.*?</pre>"s => (startswith(rel, "plots") ? "" : s"\0")), r"<[^>]+>" => " "))
    for pat in (r"\bW\d\w+", r"_W\d_\w*", r"\bw\d_\w+", r"\btr_[A-Za-z]\w*\.jl", r"\bintegrator\b", r"Union\{\}", r"\b_alpha_at\b", r"\bW4\w*\b", r"\b[Pp]ilot\b", r"\bMetaforPilot\b")
        m = match(pat, t)
        m === nothing || (global ninternal += 1; push!(bad, "$rel: internal name in the text: '$(m.match)' ($(replace(t[max(1, m.offset - 30):min(end, m.offset + 50)], r"\s+" => " ")))"))
    end
end
# ---- lane-prefixed names anywhere in the built HTML, code blocks included
nlane = 0
for f in files
    rel = relpath(f, HTML)
    t = unesc(replace(replace(read(f, String), r"<script\b.*?</script>"s => ""), r"<[^>]+>" => " "))
    for pat in (r"(?<![A-Za-z0-9])_?[wW][2-6]_[A-Za-z0-9_!]+", r"(?<![A-Za-z0-9_])_?W[2-6][A-Z][A-Za-z0-9_!]*", r"(?<![A-Za-z0-9])_W[2-6]_\w+", r"\bW[1-6]-(?:EXPORTS|REPORT)\b", r"PROVENANCE-W[1-6]", r"\b[Ll]anes?\b", r"\bW[1-6]\b(?=[ ,:;.)'\"]*(?:lane|group|wave|slice|round|rma|escalc|plots?)\b)", r"\b[Ww]aves?\s+[Ww]?[1-6]\b")
        m = match(pat, t)
        m === nothing || (global nlane += 1; push!(bad, "$rel: lane-prefixed name: '$(m.match)' ($(replace(t[max(1, m.offset - 30):min(end, m.offset + 50)], r"\s+" => " ")))"))
    end
end
# ---- plot pages: the twelve basic plots and the eleven later ones, each with alt text, caption, code tabs and a parity
# note; the gallery links them all
const PLOT_IDS = ["forest", "funnel", "radial", "labbe", "baujat", "qqnorm", "regplot", "cumul", "influence", "profile", "gosh", "plotrma",
                  "forest-het", "forest-subgroups", "forest-multici", "forest-textpos", "forest-superscript", "forest-grouped",
                  "orchard", "caterpillar", "exact-ci", "aggregated", "missing"]
nplotpages = 0
function check_evidence_plot!(bad, id, lpg, epg)
    nj = length(collect(eachmatch(r"<figure class=\"plotfig", lpg)))
    nj in (1, 2) || push!(bad, "plots/$(id).html: expected one Julia figure (two for cumul), found $nj")
    occursin(r"id=\"fig-[a-z-]+-r\"", lpg) && push!(bad, "plots/$(id).html: an R figure is shown on the lesson page")
    occursin("for=\"tab-r\"", lpg) && push!(bad, "plots/$(id).html: an R tab is shown on the lesson page")
    occursin("parity-note", lpg) && push!(bad, "plots/$(id).html: the parity note belongs on r-check/plots/$(id).html")
    occursin("check-badge", lpg) || push!(bad, "plots/$(id).html: no check badge")
    occursin("href=\"../r-check/plots/$(id).html\"", lpg) || push!(bad, "plots/$(id).html: no link to its evidence page")
    occursin("href=\"../../plots/$(id).html\"", epg) || push!(bad, "r-check/plots/$(id).html: no link back to the lesson")
    occursin("rel=\"canonical\"", epg) || push!(bad, "r-check/plots/$(id).html: no canonical link")
end
let gal = read(joinpath(HTML, "plots.html"), String)
    for id in PLOT_IDS
        occursin("href=\"plots/$(id).html\"", gal) || push!(bad, "plots.html: gallery does not link plots/$(id).html")
    end
    occursin("Start here", gal) || push!(bad, "plots.html: no 'Start here' gallery")
    for m in eachmatch(r"<img [^>]*>", gal)
        occursin(r"alt=\"[^\"]+\"", m.match) || push!(bad, "plots.html: gallery image without alt text")
    end
end
for id in PLOT_IDS
    lf = joinpath(HTML, "plots", id * ".html")
    f = joinpath(HTML, "r-check", "plots", id * ".html")   # the evidence page keeps the side-by-side layout
    if !isfile(lf) || !isfile(f)
        push!(bad, "plots/$(id).html or r-check/plots/$(id).html is missing"); continue
    end
    global nplotpages += 1
    lpg = read(lf, String)
    check_evidence_plot!(bad, id, lpg, read(f, String))
    pg = read(f, String)
    nfig = length(collect(eachmatch(r"<figure class=\"plotfig", pg)))
    nfig in (2, 4) || push!(bad, "plots/$(id).html: expected 2 figures, Julia and R (4 for cumul), found $nfig")
    occursin(r"<figure class=\"plotfig[^\"]*\" id=\"fig-[a-z-]+-py\"", pg) && push!(bad, "plots/$(id).html: a Python figure is shown")
    for m in eachmatch(r"<figure class=\"plotfig[^\"]*\".*?</figure>"s, pg)
        fg = m.match
        occursin("<figcaption>", fg) || push!(bad, "plots/$(id).html: a figure has no caption")
        if occursin("<img", fg)
            occursin(r"<img [^>]*alt=\"[^\"]{8,}\"", fg) || push!(bad, "plots/$(id).html: an image has no alt text")
        else
            occursin("Not yet available in", fg) || push!(bad, "plots/$(id).html: a figure panel is blank (no image and no 'not yet available' box)")
        end
    end
    for h in ("what-it-shows", "figure", "code", "parity-note", "related")
        occursin(Regex("<h2 id=\"$(h)[^\"]*\""), pg) || push!(bad, "plots/$(id).html: missing section $h")
    end
    occursin("for=\"tab-py\"", pg) && push!(bad, "plots/$(id).html: a Python tab is shown")
    for lg in ("jl", "r")
        # a language that cannot draw the figure says so in its tab instead of showing code
        occursin(Regex("<div class=\"pane pane-$(lg)\">.*?<pre class=\"code\"><code>[^<]{40,}", "s"), pg) ||
            occursin(Regex("<div class=\"pane pane-$(lg)\">\\s*<div class=\"missingbox\" role=\"note\"><strong>Not yet available in [A-Za-z]+\\.</strong> [^<]{40,}"), pg) ||
            push!(bad, "plots/$(id).html: no code in the $lg tab")
        occursin("for=\"tab-$(lg)\"", pg) || push!(bad, "plots/$(id).html: no $lg tab label")
    end
    pn = match(r"<h2 id=\"parity-note\">(.*?)<h2"s, pg)
    (pn !== nothing && occursin("5.3-4", pn.captures[1]) && occursin("Known difference", pn.captures[1])) || push!(bad, "plots/$(id).html: parity note lacks the R version or a known-difference line")
    occursin(r"href=\"(?:\.\./)+reference/[^\"]+\.html\"", match(r"<h2 id=\"related\">.*"s, pg).match) || push!(bad, "plots/$(id).html: no related reference link")
end
# ---- pages built from content-shared: analyses index + 10 pages, function map, features, tips, cheat sheet
const SHARED_SLUGS = ["p1-bcg-metaregression", "p2-ee-vs-re-smd", "p3-tau2-estimators", "p4-knha-prediction", "binary", "multilevel", "multilevel-vcalc", "multivariate",
                      "heterogeneity", "pubbias", "influence"]
ncs = 0
for p in vcat(["analyses/index.html", "function-map.html", "features.html", "tips.html", "cheat-sheet.html"], ["analyses/$(s).html" for s in SHARED_SLUGS])
    f = joinpath(HTML, p)
    if !isfile(f)
        push!(bad, "$p is missing"); continue
    end
    global ncs += 1
    pg = read(f, String)
    occursin("\u2014", pg) && push!(bad, "$p: em dash in the page")
    occursin("/Users/", pg) && push!(bad, "$p: private path in the page")
    occursin(r"<h1[ >]", pg) || push!(bad, "$p: no h1")
    occursin(r"<h2[^>]*>Licence and credit</h2>", pg) || push!(bad, "$p: no per-page 'Licence and credit' section")
    occursin(r"5\.3\.4|python metafor|julia Metafor", pg) && push!(bad, "$p: wording slip (5.3.4 or lower-case language name)")
    # a page should not be a stub
    length(replace(pg, r"<[^>]+>" => "")) > 1500 || push!(bad, "$p: suspiciously short")
    if startswith(p, "analyses/") && p != "analyses/index.html"
        occursin(">Python</h3>", pg) && push!(bad, "$p: a Python code section is shown (this site shows Julia and R)")
        occursin(r"<table class=\"ref\">", pg) || occursin(r"The output below is what", pg) || push!(bad, "$p: no results table or printed output")
        occursin(r"<h2[^>]*>How to read (?:it|this)</h2>", pg) || push!(bad, "$p: no 'How to read this' section")
        occursin("check-badge", pg) || push!(bad, "$p: no badge that says how the numbers were checked against R")
        occursin(r"<pre class=\"code\"><code class=\"language-julia\">", pg) || push!(bad, "$p: no Julia code block")
        occursin(r"\busing Metafor\b", pg) || push!(bad, "$p: no Julia load line")
    end
end
let idx = read(joinpath(HTML, "analyses", "index.html"), String)
    for s in SHARED_SLUGS
        occursin("href=\"$(s).html\"", idx) || push!(bad, "analyses/index.html does not link $(s).html")
    end
end
let fm = read(joinpath(HTML, "function-map.html"), String)
    occursin("class=\"diagram-frame\"", fm) || push!(bad, "function-map.html: diagram is not in a scrolling frame")
    occursin("src=\"assets/function-diagram.svg\"", fm) || occursin("<svg xmlns=\"http://www.w3.org/2000/svg\" class=\"fmap\"", fm) || push!(bad, "function-map.html does not embed the diagram (inline svg or assets/function-diagram.svg)")
    isfile(joinpath(HTML, "assets", "function-diagram.svg")) || push!(bad, "assets/function-diagram.svg is missing")
    occursin(r"<img [^>]*alt=\"[^\"]{10,}\"", fm) || occursin(r"<svg [^>]*role=\"img\" aria-label=\"[^\"]{10,}\"", fm) || push!(bad, "function-map.html: the diagram has no alt text")
end
let tp = read(joinpath(HTML, "tips.html"), String)
    ntip = length(collect(eachmatch(r"Tip \d+\.", tp)))
    12 <= ntip <= 20 || push!(bad, "tips.html: $ntip tips found (expected 12 to 20)")
    occursin("R R metafor", tp) && push!(bad, "tips.html: doubled 'R R metafor' wording")
end
let ft = read(joinpath(HTML, "features.html"), String)
    occursin("<h3 id=\"counts\">Counts", ft) || occursin(">Counts<", ft) || push!(bad, "features.html: no Counts section")
end
# every page of the site must be linked from some other page (the navbar no longer lists Examples, Base functions or Cheat sheet)
let linked = Set{String}()
    for f in files, m in eachmatch(r"\bhref=\"([^\"#]*)", read(f, String))
        u = m.captures[1]; (isempty(u) || occursin(r"^[a-z]+:", u)) && continue
        push!(linked, normpath(joinpath(dirname(f), u)))
    end
    for p in ("examples/index.html", "base-functions.html", "cheat-sheet.html", "function-map.html", "tips.html", "features.html")
        joinpath(HTML, p) in linked || push!(bad, "$p is not linked from any page")
    end
end
println("pages from shared content checked: ", ncs, " of ", 5 + length(SHARED_SLUGS))
# ---- shared content pages: analyses (10), function map, features, tips, cheat sheet (built from content-shared)
const CS_ROOT = get(ENV, "METAFOR_CONTENT_SHARED", normpath(joinpath(ROOT, "..", "..", "content-shared")))
# the Julia-site version of a shared draft (written by content-shared/_tools/audience.py into _build/audience during the build)
jl_src(rel) = (j = replace(rel, r"\.md$" => ".julia.md"); f = joinpath(BUILDDIR, "audience", j); isfile(f) ? f : joinpath(CS_ROOT, j))
# Lesson pages show Julia only; the comparison with R lives on r-check/<same path>.html. Both directions must be linked.
evidence_path(rel) = joinpath(HTML, "r-check", rel)
function check_evidence!(bad, rel, pg)   # returns the text of the evidence page ("" when the page has none)
    ep = evidence_path(rel)
    isfile(ep) || return ""
    epg = read(ep, String)
    d = count(==('/'), rel)
    occursin("href=\"$("../"^d)r-check/$(rel)\"", pg) || push!(bad, "$rel: no link to its evidence page r-check/$rel")
    occursin("href=\"$("../"^(d + 1))$(rel)\"", epg) || push!(bad, "r-check/$rel: no link back to the lesson")
    occursin("check-badge", pg) || push!(bad, "$rel: no check badge under the title")
    rel == "datasets.html" || occursin(r"<pre class=\"code\"><code class=\"language-r\">", epg) || push!(bad, "r-check/$rel: no R code")
    occursin("Julia minus R", epg) || push!(bad, "r-check/$rel: no Julia / R difference table")
    occursin(r"Julia minus R|<th>R</th>", pg) && push!(bad, "$rel: the lesson page shows an R column (those tables belong on r-check/$rel)")
    occursin(r"<pre class=\"code\"><code class=\"language-r\">", pg) && push!(bad, "$rel: the lesson page shows R code")
    occursin("noindex", epg) && push!(bad, "r-check/$rel: noindex")
    occursin("rel=\"canonical\"", epg) || push!(bad, "r-check/$rel: no canonical link")
    epg
end
ncontent = 0
let slugs = SHARED_SLUGS,
    srcs = ["analyses-a/page-p1-bcg-metaregression.md", "analyses-a/page-p2-ee-vs-re-smd.md", "analyses-a/page-p3-tau2-estimators.md", "analyses-a/page-p4-knha-prediction.md",
            "analyses-b/binary/page.md", "analyses-b/multilevel/page.md", "analyses-d/multilevel-vcalc/page.md", "analyses-b/multivariate/page.md",
            "analyses-c/heterogeneity/page.md", "analyses-c/pubbias/page-pubbias.md", "analyses-c/influence/page-influence.md"]
    textof(s) = replace(replace(s, r"<[^>]+>" => " "), r"&#(\d+);" => m -> string(Char(parse(Int, match(r"\d+", m).match))), "&amp;" => "&", "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"")
    idxp = joinpath(HTML, "analyses", "index.html")
    isfile(idxp) ? (global ncontent += 1) : push!(bad, "analyses/index.html is missing")
    idxs = isfile(idxp) ? read(idxp, String) : ""
    for (k, slug) in enumerate(slugs)
        p = joinpath(HTML, "analyses", slug * ".html")
        if !isfile(p); push!(bad, "analyses/$slug.html is missing"); continue; end
        global ncontent += 1
        pg = read(p, String)
        occursin("href=\"$slug.html\"", idxs) || push!(bad, "analyses/index.html does not link $slug.html")
        evg = check_evidence!(bad, "analyses/$slug.html", pg)
        count("<pre class=\"code\">", pg) >= 1 || push!(bad, "analyses/$slug.html: no Julia code block")
        occursin(r"\bJulia\b", pg) || push!(bad, "analyses/$slug.html: Julia not mentioned")
        isempty(evg) && !occursin(r"<h[12][^>]*>\s*Compared with R", pg) && push!(bad, "analyses/$slug.html: no 'Compared with R' section and no evidence page")
        pg *= evg
        # every decimal number in the source table rows is on the page (nothing dropped or changed by the build)
        src = jl_src(srcs[k])
        if isfile(src)
            pt = textof(pg)
            miss = [m.match for l in eachline(src) if startswith(l, "|") for m in eachmatch(r"-?\d+\.\d+(?:e-?\d+)?", l) if !occursin(m.match, pt)]
            isempty(miss) || push!(bad, "analyses/$slug.html: $(length(miss)) table numbers from the source are missing, e.g. $(first(miss))")
        else
            push!(bad, "content source not found: $src")
        end
    end
    for (pth, must) in (("function-map.html", ["assets/function-diagram.svg"]), ("features.html", ["In Julia"]), ("tips.html", ["Tip 1.", "Tip 15."]), ("cheat-sheet.html", ["Rule 1"]))
        p = joinpath(HTML, pth)
        if !isfile(p); push!(bad, "$pth is missing"); continue; end
        global ncontent += 1
        pg = read(p, String)
        for m in must; occursin(m, pg) || push!(bad, "$pth lacks \"$m\""); end
    end
    isfile(joinpath(HTML, "assets", "function-diagram.svg")) || push!(bad, "assets/function-diagram.svg is missing")
    occursin("<img", read(joinpath(HTML, "function-map.html"), String)) && !occursin("alt=\"", read(joinpath(HTML, "function-map.html"), String)) && push!(bad, "function-map.html: diagram has no alt text")
    count(r"<h[23]", read(joinpath(HTML, "tips.html"), String)) >= 15 || push!(bad, "tips.html: fewer than 15 tips")
    # shipped-text rules on the content pages: no em dash, no machine path, no lane names, no word port
    for f in files
        rel = relpath(f, HTML)
        (startswith(rel, "analyses/") || rel in ("function-map.html", "features.html", "tips.html", "cheat-sheet.html")) || continue
        txt = textof(read(f, String))
        occursin('\u2014', txt) && push!(bad, "$rel: contains an em dash")
        occursin("/Users/", txt) && push!(bad, "$rel: contains a machine path")
        occursin(r"\bports?\b|\bported\b"i, txt) && push!(bad, "$rel: contains the word port")
        occursin(r"\b(?:jl-integrate|site-py|site-jl|site-align|W[1-6]|lane)\b", txt) && push!(bad, "$rel: contains an internal lane name")
    end
end
# Tips and Cheat sheet: Julia-only lessons, each linked both ways with its evidence twin under r-check/
for rel in ("tips.html", "cheat-sheet.html")
    pg = read(joinpath(HTML, rel), String); ef = joinpath(HTML, "r-check", rel)
    if !isfile(ef); push!(bad, "r-check/$rel is missing"); continue; end
    epg = read(ef, String)
    occursin("href=\"r-check/$(rel)\"", pg) || push!(bad, "$rel: no link to r-check/$rel")
    occursin("href=\"../$(rel)\"", epg) || push!(bad, "r-check/$rel: no link back to the lesson")
    occursin("rel=\"canonical\"", epg) || push!(bad, "r-check/$rel: no canonical link")
    occursin("noindex", epg) && push!(bad, "r-check/$rel: noindex")
    occursin(r"<pre class=\"code\"><code class=\"language-r\">", pg) && push!(bad, "$rel: the lesson page shows R code")
    occursin(r"Julia minus R|<th[^>]*>R</th>|<th>R argument</th>|<th>In R</th>", pg) && push!(bad, "$rel: the lesson page shows an R column")
    rel == "tips.html" && !occursin("Julia minus R", epg) && !occursin(r"<th[^>]*>R</th>", epg) && push!(bad, "r-check/$rel: no R column")
end
println("shared content pages checked: ", ncontent, " of ", 5 + length(SHARED_SLUGS))

# ---- mirrored pages (PAGES.md of content-shared/mirror-wave1 and mirror-wave2) and "How closely we match R"
using JSON
const WAVES = ("mirror-wave1", "mirror-wave2")
const W2_ABOUT_R = ("tips-rma-vs-lm-and-lme", "tips-rma-vs-lm-lme-lmer", "tips-regression-with-rma")   # pages about differences from R keep both languages
wave_target(slug) = slug in ("help", "faq", "datasets", "recipes", "updates", "credits-and-links") ? ("", slug) : slug == "tips" ? ("notes", "index") :
    startswith(slug, "analyses-") ? ("analyses", slug[10:end]) : startswith(slug, "plots-") ? ("plots", slug[7:end]) : startswith(slug, "tips-") ? ("notes", slug[6:end]) : error(slug)
wave_pairs = [(w, String(strip(split(ln, " | ")[1]))) for w in WAVES for ln in eachline(joinpath(CS_ROOT, w, "PAGES.md")) if occursin(" | ", ln)]
wave_slugs = [p[2] for p in wave_pairs]
wave_dir(slug) = joinpath(CS_ROOT, first(p[1] for p in wave_pairs if p[2] == slug), slug)
nwave = 0
let idx_an = read(joinpath(HTML, "analyses", "index.html"), String), idx_no = read(joinpath(HTML, "notes", "index.html"), String), plots_t = read(joinpath(HTML, "plots.html"), String)
    for slug in wave_slugs
        sec, name = wave_target(slug)
        rel = isempty(sec) ? "$(name).html" : "$(sec)/$(name).html"
        f = joinpath(HTML, rel)
        if !isfile(f); push!(bad, "mirrored page $rel is missing"); continue; end
        global nwave += 1
        pg = read(f, String)
        txt = replace(pg, r"<[^>]+>" => " ")
        occursin("\u2014", pg) && push!(bad, "$rel: em dash in the page")
        occursin(r"/Users/|lib\.loc", pg) && push!(bad, "$rel: private path in the page")
        occursin(r"\bport(?:s|ed|ing)?\b"i, txt) && push!(bad, "$rel: the word 'port' in page text")
        occursin(r"<h2[^>]*>Licence and credit</h2>", pg) || push!(bad, "$rel: no per-page 'Licence and credit' section")
        occursin(r"<h1[ >]", pg) || push!(bad, "$rel: no h1")
        src = read(jl_src(relpath(joinpath(wave_dir(slug), "page.md"), CS_ROOT)), String)   # the Julia-site version of the shared page
        evg = (startswith(slug, "analyses-") || startswith(slug, "plots-") || slug in ("help", "datasets", "faq", "recipes") || (startswith(slug, "tips-") && !(slug in W2_ABOUT_R)) ? check_evidence!(bad, rel, pg) : "")
        if occursin("\n### Julia", src) && isempty(evg)
            for lg in (slug == "datasets" ? ("Julia",) : ("Julia", "R"))   # Datasets is port-first: Julia script only
                occursin(">$(lg)</h3>", pg) || push!(bad, "$rel: no $lg heading (the Julia and R scripts are shown)")
            end
            occursin(">Python</h3>", pg) && push!(bad, "$rel: a Python code section is shown (this site shows Julia and R)")
            occursin(r"<pre class=\"code\"><code class=\"language-julia\">", pg) || push!(bad, "$rel: no Julia code block")
        end
        isempty(evg) || occursin(r"<pre class=\"code\"><code class=\"language-julia\">", pg) || push!(bad, "$rel: no Julia code block")
        # every decimal number in the source table rows is on the page (nothing dropped or changed by the build)
        pt = replace(replace(txt * replace(evg, r"<[^>]+>" => " "), "&amp;" => "&"), "&lt;" => "<", "&gt;" => ">")
        miss = [m.match for l in split(src, "\n") if startswith(l, "|") for m in eachmatch(r"-?\d+\.\d+(?:e-?\d+)?", l) if !occursin(m.match, pt)]
        isempty(miss) || push!(bad, "$rel: $(length(miss)) table numbers from the source are missing, e.g. $(first(miss))")
        sec == "analyses" && !occursin("href=\"$(name).html\"", idx_an) && push!(bad, "analyses/index.html does not link $(name).html")
        sec == "notes" && name != "index" && !occursin("href=\"$(name).html\"", idx_no) && push!(bad, "notes/index.html does not link $(name).html")
        sec == "plots" && !occursin("href=\"plots/$(name).html\"", plots_t) && push!(bad, "plots.html does not link plots/$(name).html")
    end
end
let f = joinpath(HTML, "match-r.html"), g = joinpath(HTML, "three-way.html")
    if !isfile(f) || !isfile(g)
        push!(bad, "match-r.html or three-way.html is missing")
    else
        txt = replace(read(f, String), r"<[^>]+>" => " ")
        for need in ("We do not claim to be perfect", "nlminb", "matches R", "three-way.html", "r-check/index.html")
            occursin(need, read(f, String)) || push!(bad, "match-r.html lacks '$need'")
        end
        tw = read(g, String); twt = replace(tw, r"<[^>]+>" => " ")
        for need in ("We do not claim to be perfect", "nlminb", "Deliberate differences", "Known gaps", "7. Every worked page", "8. Every R function", "9. Evidence groups", "10. Notes on R")
            occursin(need, twt) || push!(bad, "three-way.html lacks '$need'")
        end
        for t in (txt, twt)
            (occursin("\u2014", t) || occursin(r"\bport(?:s|ed|ing)?\b"i, t)) && push!(bad, "match-r.html or three-way.html: em dash or the word 'port'")
        end
    end
end
println("mirrored pages checked: ", nwave, " of ", length(wave_slugs), " (plus match-r.html)")

# ---- agreement of the saved R, Python and Julia results of every worked page (a failure here fails the build)
# A value counts as |a - b| / max(1, |a|); a page fails when its largest difference from R exceeds its tolerance in agreement-policy.json.
function flatnum(o, p = "", out = Dict{String,Float64}())
    if o isa Bool || o === nothing || o isa AbstractString
    elseif o isa Number
        out[p] = Float64(o)
    elseif o isa AbstractDict
        for (k, v) in o
            string(k) in ("version", "language", "item") || flatnum(v, p * "/" * string(k), out)
        end
    elseif o isa AbstractVector
        for (i, v) in enumerate(o); flatnum(v, p * "[$(i - 1)]", out); end
    end
    out
end
let pol = JSON.parsefile(joinpath(CS_ROOT, "match-r", "agreement-policy.json")), npages = 0
    dirs = vcat([(s, wave_dir(s)) for s in wave_slugs], [("multilevel-vcalc", joinpath(CS_ROOT, "analyses-d", "multilevel-vcalc"))])
    for (slug, d) in dirs
        files = [joinpath(d, "results_$(l).json") for l in ("R", "Python", "Julia")]
        have = isfile.(files)
        any(have) || continue
        if !all(have); push!(bad, "agreement: $slug: results missing for $(basename.(files[.!have]))"); continue; end
        npages += 1
        pg = get(pol["pages"], slug, Dict{String,Any}())
        tol = Float64(get(pg, "tol", pol["default_tol"]))
        ex = [Regex(x) for x in get(pg, "exclude", String[])]
        L = [flatnum(JSON.parse(read(f, String); allownan = true)) for f in files]
        for (i, lang) in ((2, "Python"), (3, "Julia"))
            worst, wk, n = 0.0, "", 0
            for (k, a) in L[1]
                (haskey(L[i], k) && !any(e -> occursin(e, k), ex)) || continue
                b = L[i][k]
                (isnan(a) || isnan(b)) && continue
                n += 1
                dd = abs(a - b) / max(1.0, abs(a))
                dd > worst && ((worst, wk) = (dd, k))
            end
            n == 0 ? push!(bad, "agreement: $slug: no number to compare between R and $lang") :
            worst > tol ? push!(bad, "agreement: $slug: $lang differs from R by $(round(worst; sigdigits = 3)) at $wk (tolerance $tol)") : nothing
        end
    end
    npages < 80 && push!(bad, "agreement check compared only $npages pages")
    println("agreement check (R, Python, Julia saved results): ", npages, " pages compared")
end
# ---- one site per version. (a) No page outside three-way.html names the Python version, its code or its libraries; a link to
# the Python site, a link to the three-way page and the "Same function elsewhere" box are allowed. (c) Every cross-link is
# well formed: a link to the Python site starts with the address in content-shared/_tools/site-links.json (public, or local
# with METAFOR_LINKS_MODE=local), ends in a page that exists in the Python site's build when that build is on this machine,
# and a link to R's own function pages names a help topic of the pinned R sources.
const OTHER_PORT = r"\bPython\b|\bpandas\b|\bmatplotlib\b|\bnumpy\b|\bscipy\b|\bstatsmodels\b|\bimport metafor\b|\bmetafor-py\b|\b[\w-]+\.py\b"
nother = 0; ncross = 0
let sl = JSON.parsefile(joinpath(CS_ROOT, "_tools", "site-links.json"))
    mode = get(ENV, "METAFOR_LINKS_MODE", "local")   # same default as the generator: local for review, METAFOR_LINKS_MODE=public for the publish build
    pybase = sl["sites"]["python"][mode == "local" ? "local" : "public"]
    pyhtml = get(ENV, "METAFOR_PY_HTML", joinpath(WORK, "metafor-py-m2", "docs-port", "_build", "html"))
    rman = get(ENV, "METAFOR_R_MAN", joinpath(WORK, "pinned-metafor-0031b3e", "metafor-0031b3ea9d76a38fde69961af957a3fe16f40c1a", "man"))
    rtopics = isdir(rman) ? Set(replace(f, r"\.Rd$" => "") for f in readdir(rman) if endswith(f, ".Rd")) : Set{String}()
    isempty(rtopics) && push!(bad, "R man folder not found for the link check: $rman (set METAFOR_R_MAN)")
    others = String[]
    for f in files
        rel = relpath(f, HTML)
        h = read(f, String)
        # (c) cross-links
        for m in eachmatch(r"<a\b([^>]*)\bhref=\"([^\"]*)\"", h)
            u = m.captures[2]; attrs = m.captures[1]
            topy = occursin("class=\"xport\"", attrs) || occursin(r"metafor-py|127\.0\.0\.1:8765", u)
            if topy
                global ncross += 1
                if !startswith(u, pybase)
                    push!(bad, "$rel: link to the Python site does not start with $pybase: $u")
                else
                    path = split(u[length(pybase)+1:end], '#')[1]
                    occursin(r"^(?:[a-z0-9_.-]+/)*(?:[A-Za-z0-9_.-]+\.html)?$", path) || push!(bad, "$rel: malformed link to the Python site: $u")
                    isdir(pyhtml) && !isempty(path) && !isfile(joinpath(pyhtml, path)) && push!(bad, "$rel: link to a Python page that its build does not have: $u")
                end
            end
            rm_ = match(r"^https://wviechtb\.github\.io/metafor/reference/([^/#]+)\.html$", u)
            rm_ === nothing || rm_.captures[1] == "index" || isempty(rtopics) || rm_.captures[1] in rtopics || push!(bad, "$rel: R reference link names no pinned R help topic: $u")
        end
        # (a) the other version named outside the allowed places
        rel == "three-way.html" && continue
        t = replace(h, r"<script\b.*?</script>"s => " ", r"<style\b.*?</style>"s => " ", r"<title>.*?</title>"s => " ")
        t = replace(t, r"<div class=\"same-elsewhere\">.*?</div>"s => " ")
        t = replace(t, r"<a\b[^>]*href=\"[^\"]*three-way\.html[^\"]*\"[^>]*>.*?</a>"s => " ", r"<a\b[^>]*class=\"xport\"[^>]*>.*?</a>"s => " ")
        t = replace(replace(t, r"<[^>]+>" => " "), r"&[a-z#0-9]+;" => " ")
        m = match(OTHER_PORT, t)
        if m !== nothing
            push!(others, rel)
            ctx = replace(t[max(1, prevind(t, m.offset, 40)):min(lastindex(t), nextind(t, m.offset, 40))], r"\s+" => " ")
            length(others) <= 15 && push!(bad, "$rel: names the Python version outside three-way.html, links and the box: ...$(ctx)...")
        end
    end
    global nother = length(others)
    nother > 15 && push!(bad, "$(nother - 15) more page(s) name the Python version outside three-way.html")
end
println("pages naming the Python version outside three-way.html, links and the box: ", nother, "; links to the Python site checked: ", ncross)
# Badge counts must agree with the linked R check page: the number in the lesson badge, the number in the twin's badge and the number of rows of its
# tables that have a numeric difference are the same count.
nbadgecmp = 0
for f in files
    rel = relpath(f, HTML)
    (startswith(rel, "r-check/") && rel != "r-check/index.html") || continue
    lf = joinpath(HTML, rel[length("r-check/")+1:end]); isfile(lf) || continue
    ml = match(r"(?:Partly c|C)hecked against R metafor 5\.3-4: (\d+) values", read(lf, String))
    ml === nothing && continue
    tw = read(f, String); nl = parse(Int, ml.captures[1])
    mt = match(r"(\d+) values compared", tw)
    cnt = 0
    for t in eachmatch(r"<table.*?</table>"s, tw)
        hs = [strip(replace(m.captures[1], r"<[^>]+>" => "")) for m in eachmatch(r"<th[^>]*>(.*?)</th>"s, t.match)]
        dc = findfirst(h -> startswith(h, "Julia minus R") || startswith(h, "abs diff, Julia"), hs); dc === nothing && continue
        for r in Iterators.drop(eachmatch(r"<tr>.*?</tr>"s, t.match), 1)
            cells = [strip(replace(m.captures[1], r"<[^>]+>" => "")) for m in eachmatch(r"<td[^>]*>(.*?)</td>"s, r.match)]
            length(cells) >= dc && tryparse(Float64, replace(cells[dc], "&#43;" => "+", "&#45;" => "-", "&#8722;" => "-")) !== nothing && (cnt += 1)
        end
    end
    global nbadgecmp += 1
    mt !== nothing && parse(Int, mt.captures[1]) != nl && push!(bad, "$rel: lesson badge says $nl values, the page's own badge says $(mt.captures[1])")
    cnt > 0 && cnt != nl && push!(bad, "$rel: lesson badge says $nl values, the tables on the page have $cnt rows with a numeric difference")
end
println("lesson badge counts compared with the R check page: ", nbadgecmp)
println("examples checked: ", nex, "; pages containing the word port: ", nport, "; pages with internal names: ", ninternal)
println("html files: ", length(files), "; internal links checked: ", nlinks, " (with fragment: ", nfrag, "); external links not checked: ", nexternal)
println("plot pages checked: ", nplotpages, " of ", length(PLOT_IDS), "; pages with lane-prefixed names (code blocks included): ", nlane)
println("exports with a page and a status: ", nexp, "; pages with a wrong navbar: ", nbadnav)
# 16 Dec 2026 (L3b): the Mac-only rma_mv notice (id mv-rorder-notice) must be printed on verification.html and on exactly the ten export pages whose label rests on the R-order path (merge C added as_data_frame_confint, as_data_frame_list_confint, rma_mv, RmaMv, cooks_distance and dfbetas), and nowhere else.
let want = Set(["confint_rma_mv", "SummaryRmaMv", "rstandard", "rstudent", "as_data_frame_confint", "as_data_frame_list_confint", "rma_mv", "RmaMv", "cooks_distance", "dfbetas"]), pagesof = Dict{String,String}(), has = Set{String}()
    for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
        n, p = split(line, '\t'); pagesof[joinpath(HTML, p)] = n
    end
    for f in files
        occursin("id=\"mv-rorder-notice\"", read(f, String)) && push!(has, f)
    end
    wantfiles = Set([[f for (f, n) in pagesof if n in want]; joinpath(HTML, "verification.html")])
    has == wantfiles || push!(bad, "mv-rorder notice on the wrong pages: extra $(sort([relpath(f, HTML) for f in setdiff(has, wantfiles)])), missing $(sort([relpath(f, HTML) for f in setdiff(wantfiles, has)]))")
    vp = read(joinpath(HTML, "verification.html"), String)
    (occursin("There, rma_mv uses R&#39;s call order and vecLib arithmetic by default", vp) || occursin("There, rma_mv uses R's call order and vecLib arithmetic by default", vp)) && occursin("libRlapack", vp) || push!(bad, "verification.html: the notice wording changed or no longer names libRlapack")
end
# 16 Dec 2026 (L1c): the pinned wire files must be the files of commit 83303c0; evidence copies must be byte-identical to their originals; note overrides must match the wire's old text.
# METAFOR_PIN_ROOT (default: this folder) lets a negative control point the check at a tampered copy. A later overlay that edits a wire file on purpose has to update these pins.
import SHA, JSON
const PIN_ROOT = get(ENV, "METAFOR_PIN_ROOT", ROOT)
const WIRE_PINS = Dict("setaside_wire.json" => "f7cfc3e4a5b19c190f230b417bcea1aeff985a02616fa521c3ece1867117ba54",
                       "noise_wire.json" => "9aae469b6ccc04e98d901abee555fd3dcfbd54d83876fa1ae00afc84dfd1ef3a")
for (f, h) in WIRE_PINS
    got = bytes2hex(SHA.sha256(read(joinpath(PIN_ROOT, f))))
    got == h || push!(bad, "pinned file $f changed: sha256 $got, pinned $h")
end
for pf in (joinpath(PIN_ROOT, "setaside_evidence_paths.json"), joinpath(PIN_ROOT, "setaside_evidence_paths_c.json"), joinpath(PIN_ROOT, "setaside_evidence_paths_e.json"))   # 19 Dec 2026 (merge E): third map
    if isfile(pf)
        for (o, n) in JSON.parsefile(pf)["paths"]
            fo, fn = joinpath(PIN_ROOT, o), joinpath(PIN_ROOT, n)
            (isfile(fo) && isfile(fn)) || (push!(bad, "evidence path map: $o or $n is missing"); continue)
            read(fo) == read(fn) || push!(bad, "evidence path map: $n is not byte-identical to $o")
        end
    end
    for of in (joinpath(PIN_ROOT, "setaside_note_overrides.json"), joinpath(PIN_ROOT, "setaside_note_overrides_c.json"), joinpath(PIN_ROOT, "setaside_note_overrides_d.json"))
    if isfile(of)
        wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json"))
        for o in JSON.parsefile(of)["overrides"]
            hit = [x for (_, w) in wire for x in get(get(w, "cases", Dict()), o["record"], []) if strip(string(get(x, "case", ""))) == o["case"]]
            isempty(hit) && push!(bad, "note override for $(o["case"]): no wire entry")
            all(x -> string(x["note"]) == o["old"], hit) || push!(bad, "note override for $(o["case"]): the wire's note is not the recorded old text")
            # the old text must not be printed on any page any more
            any(f -> occursin(replace(o["old"], "&" => "&amp;"), read(f, String)), files) && push!(bad, "note override for $(o["case"]): the old note is still on a page")
        end
    end
    end
end
# 16 Dec 2026: setaside_wire_additions.json is pinned too; its entries must point to evidence files that exist, may not repeat a case of the pinned wire, and every R2 entry must carry the owner decision.
let af = joinpath(PIN_ROOT, "setaside_wire_additions.json")
    if !isfile(af)
        push!(bad, "setaside_wire_additions.json is missing")
    else
        bytes2hex(SHA.sha256(read(af))) == "0a4cf5db054c0a49fe7f46cc12a83d41d05130ba27ff3731edf45bb2bdf9eb42" || push!(bad, "pinned file setaside_wire_additions.json changed")
        wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json"))
        for (name, w) in JSON.parsefile(af)["additions"], (rid, xs) in w["cases"], x in xs
            for ev in x["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "set-aside addition $(x["case"]): evidence file $ev is missing")
            end
            any(y -> strip(string(get(y, "case", ""))) == x["case"], get(get(get(wire, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "set-aside addition $(x["case"]) repeats an entry of the pinned wire")
            x["rule"] == "R2" && !occursin("Owner decision of 16 Dec 2026", x["note"]) && push!(bad, "set-aside addition $(x["case"]): an R2 entry without the owner decision")
        end
    end
end
# 16 Dec 2026: setaside_wire_additions_r7.json (rule R7, owner decision of 16 Dec 2026) is pinned; R7 may be used for the case qqnorm / qqnorm_fresh / qqnorm.labelout and nothing else, its evidence files must exist, and it may not repeat a case of the pinned wire or of the other additions file.
let af = joinpath(PIN_ROOT, "setaside_wire_additions_r7.json")
    if !isfile(af)
        push!(bad, "setaside_wire_additions_r7.json is missing")
    else
        bytes2hex(SHA.sha256(read(af))) == "7587d888fda932c65cc126f1ad8ab95a5efb7a496e11a0cc6d5b1d2710f68b95" || push!(bad, "pinned file setaside_wire_additions_r7.json changed")
        wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json")); wire2 = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire_additions.json"))["additions"]
        for (name, w) in JSON.parsefile(af)["additions"], (rid, xs) in w["cases"], x in xs
            for ev in x["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "R7 addition $(x["case"]): evidence file $ev is missing")
            end
            (x["rule"] == "R7" && (name, rid, x["case"]) == ("qqnorm", "qqnorm_fresh", "qqnorm.labelout")) || push!(bad, "R7 addition $name / $rid / $(x["case"]): rule R7 is for qqnorm.labelout only")
            occursin("Owner decision of 16 Dec 2026", x["note"]) || push!(bad, "R7 addition $(x["case"]): the note lacks the owner decision")
            for src in (wire, wire2)
                any(y -> strip(string(get(y, "case", ""))) == x["case"], get(get(get(src, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "R7 addition $(x["case"]) repeats an entry of another wire file")
            end
        end
    end
end
# R7 may not appear in any other wire file either
for (f, key) in (("setaside_wire.json", nothing), ("setaside_wire_additions.json", "additions"))
    d = JSON.parsefile(joinpath(PIN_ROOT, f)); d = key === nothing ? d : d[key]
    for (name, w) in d, (rid, xs) in get(w, "cases", Dict()), x in xs
        get(x, "rule", "") == "R7" && push!(bad, "$f: rule R7 appears for $name / $(get(x, "case", "")); it is used only in setaside_wire_additions_r7.json")
    end
end
# 16 Dec 2026: noise_wire_additions.json is pinned too; its names may not repeat a name of the pinned noise_wire.json, its evidence files must exist, and every entry must carry the owner ruling.
let af = joinpath(PIN_ROOT, "noise_wire_additions.json")
    if !isfile(af)
        push!(bad, "noise_wire_additions.json is missing")
    else
        bytes2hex(SHA.sha256(read(af))) == "7b2b465e683417946d9832acbc8b7aac42bfccb44cacb2047453e95fd0145020" || push!(bad, "pinned file noise_wire_additions.json changed")
        nw = JSON.parsefile(joinpath(PIN_ROOT, "noise_wire.json"))
        for (name, w) in JSON.parsefile(af)["additions"]
            haskey(nw, name) && push!(bad, "noise addition $name repeats a name of the pinned noise_wire.json")
            for ev in w["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "noise addition $name: evidence file $ev is missing")
            end
            occursin("owner's ruling of 16 December 2026", w["summary"]) || push!(bad, "noise addition $name: no owner ruling of 16 December 2026 in the summary")
        end
    end
end
# 16 Dec 2026 (lane JA): two more pinned files. setaside_wire_additions_b.json (R2 for the rma_mv V_fe/ranef harness case, R5 for update with evaluate = FALSE; both owner decisions of 16 Dec 2026)
# and setaside_wire_removals.json (18 stale R1 entries of rma_mv and RmaMv whose cases match R in the 16 Dec rerun). Their entries must carry the decision, point to evidence files that exist,
# repeat no case of the pinned wire or of the first additions file, and every removal must name an entry of the pinned wire.
let bf = joinpath(PIN_ROOT, "setaside_wire_additions_b.json"), rf = joinpath(PIN_ROOT, "setaside_wire_removals.json")
    wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json"))
    af = joinpath(PIN_ROOT, "setaside_wire_additions.json")
    prev = isfile(af) ? JSON.parsefile(af)["additions"] : Dict{String,Any}()
    if !isfile(bf)
        push!(bad, "setaside_wire_additions_b.json is missing")
    else
        bytes2hex(SHA.sha256(read(bf))) == "9777b15bbe44717637412f6a68c03634668bcee54c58dd134d9760893654bf46" || push!(bad, "pinned file setaside_wire_additions_b.json changed")
        for (name, w) in JSON.parsefile(bf)["additions"], (rid, xs) in w["cases"], x in xs
            for ev in x["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "set-aside addition (b) $(x["case"]): evidence file $ev is missing")
            end
            c = strip(string(x["case"]))
            any(y -> strip(string(get(y, "case", ""))) == c, get(get(get(wire, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "set-aside addition (b) $c repeats an entry of the pinned wire")
            any(y -> strip(string(get(y, "case", ""))) == c, get(get(get(prev, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "set-aside addition (b) $c repeats an entry of the first additions file")
            x["rule"] in ("R2", "R5") || push!(bad, "set-aside addition (b) $c: rule $(x["rule"]) is not one of the two ruled (R2, R5)")
            occursin("Owner decision of 16 Dec 2026", x["note"]) || push!(bad, "set-aside addition (b) $c: the owner decision of 16 Dec 2026 is not cited")
        end
    end
    if !isfile(rf)
        push!(bad, "setaside_wire_removals.json is missing")
    else
        bytes2hex(SHA.sha256(read(rf))) == "95564628ec29bd52ef1e16d2317fc575ed240726747c64d44c39940df7f51596" || push!(bad, "pinned file setaside_wire_removals.json changed")
        for (name, w) in JSON.parsefile(rf)["removals"], (rid, cs) in w["cases"], c in cs
            any(y -> strip(string(get(y, "case", ""))) == c, get(get(get(wire, name, Dict()), "cases", Dict()), rid, [])) || push!(bad, "set-aside removal $c ($name / $rid) is not an entry of the pinned wire")
        end
    end
end
# 16 Dec 2026 (lane JC): setaside_wire_jc.json is pinned. Retired entries must be entries of the pinned wire with the recorded old note; replaced entries likewise (old rule and note);
# every evidence file must exist; an R1 entry must carry the owner decision of 16 Dec 2026 (Q5); a retired case may not be printed on any page.
let jf = joinpath(PIN_ROOT, "setaside_wire_jc.json")
    if !isfile(jf)
        push!(bad, "setaside_wire_jc.json is missing")
    else
        bytes2hex(SHA.sha256(read(jf))) == "8bec36ec0eb34bea9657bbeac2ecf5f4febf943c204df46425b6243992c29377" || push!(bad, "pinned file setaside_wire_jc.json changed")
        wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json")); J = JSON.parsefile(jf)
        pick(o) = [x for x in get(get(get(wire, o["name"], Dict()), "cases", Dict()), o["record"], []) if strip(string(get(x, "case", ""))) == o["case"]]
        for o in J["retire"]
            hit = pick(o)
            (length(hit) == 1 && string(hit[1]["note"]) == o["old_note"]) || push!(bad, "wire retirement for $(o["case"]): no single wire entry with the recorded old note")
            any(f -> occursin(o["case"], read(f, String)), files) && push!(bad, "retired case $(o["case"]) is still printed on a page")
        end
        for o in J["replace"]
            hit = pick(o)
            (length(hit) == 1 && string(hit[1]["note"]) == o["old_note"] && string(hit[1]["rule"]) == o["old_rule"]) || push!(bad, "wire replacement for $(o["case"]): no single wire entry with the recorded old rule and note")
            for ev in o["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "wire replacement for $(o["case"]): evidence file $ev is missing")
                endswith(ev, ".md") && push!(bad, "wire replacement for $(o["case"]): evidence file $ev is a .md file")
            end
            o["rule"] == "R1" && !occursin("Owner decision of 16 Dec 2026", o["note"]) && push!(bad, "wire replacement for $(o["case"]): an R1 entry without the owner decision")
        end
    end
end
# 16 Dec 2026 (lane JD): setaside_wire_additions_jd.json is pinned too (R1, selection-model Hessian standard errors; owner decision of 16 Dec 2026). Its entries must point to evidence files that exist,
# may not repeat a case of the pinned wire or of the first additions file, and every entry must carry the owner decision.
let af = joinpath(PIN_ROOT, "setaside_wire_additions_jd.json")
    if !isfile(af)
        push!(bad, "setaside_wire_additions_jd.json is missing")
    else
        bytes2hex(SHA.sha256(read(af))) == "408387a595a7289e2d2cb20328b9486d5b4454c884d7a2d2d5a5f7fa1210de03" || push!(bad, "pinned file setaside_wire_additions_jd.json changed")
        wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json"))
        first_add = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire_additions.json"))["additions"]
        for (name, w) in JSON.parsefile(af)["additions"], (rid, xs) in w["cases"], x in xs
            for ev in x["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "set-aside addition (jd) $(x["case"]): evidence file $ev is missing")
            end
            any(y -> strip(string(get(y, "case", ""))) == x["case"], get(get(get(wire, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "set-aside addition (jd) $(x["case"]) repeats an entry of the pinned wire")
            any(y -> strip(string(get(y, "case", ""))) == x["case"], get(get(get(first_add, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "set-aside addition (jd) $(x["case"]) repeats an entry of the first additions file")
            x["rule"] == "R1" || push!(bad, "set-aside addition (jd) $(x["case"]): the rule is not R1")
            occursin("Owner decision of 16 Dec 2026", x["note"]) || push!(bad, "set-aside addition (jd) $(x["case"]): an entry without the owner decision")
        end
    end
end
# 16 Dec 2026 (L2): the Mac-only rma_glmm notice (id glmm-rorder-notice) must be printed on verification.html and on exactly the export pages whose label rests on the
# lme4-order path, and nowhere else; the wording must keep the platform, the libRlapack condition and the switch.
let want = Set(["DeltaMethod", "EmmGrid", "EmmSummary", "addpoly_predict", "addpoly_rma", "as_data_frame_list_rma", "as_matrix", "as_matrix_list_rma", "emmeans", "fit_call", "head_list_rma", "emmprep", "RmaGlmm", "print_rma_glmm", "vcov_mat", "update_rma", "FitStats", "PredictRma"]), pagesof = Dict{String,String}(), has = Set{String}()
    for line in eachline(joinpath(BUILDDIR, "exports.tsv"))
        n, p = split(line, '\t'); pagesof[joinpath(HTML, p)] = n
    end
    for f in files
        occursin("id=\"glmm-rorder-notice\"", read(f, String)) && push!(has, f)
    end
    wantfiles = Set([[f for (f, n) in pagesof if n in want]; joinpath(HTML, "verification.html")])
    has == wantfiles || push!(bad, "glmm-rorder notice on the wrong pages: extra $(sort([relpath(f, HTML) for f in setdiff(has, wantfiles)])), missing $(sort([relpath(f, HTML) for f in setdiff(wantfiles, has)]))")
    vp = read(joinpath(HTML, "verification.html"), String)
    (occursin("Measured on macOS arm64. There, the glmer() fits of rma_glmm use lme4", vp) && occursin("libRlapack", vp) && occursin("METAFOR_GLMM_VECLIB=0 opts out", vp)) || push!(bad, "verification.html: the glmm-rorder notice wording changed")
end
# 16 Dec 2026 (L2, stage 3b): setaside_wire_cmel_16dec.json (CM.EL default Hessian) is pinned by its own sha256; its entries must point to evidence files that exist,
# may not repeat a case of the pinned wire or of setaside_wire_additions.json, must be rule R2 and must cite the owner ruling of 16 Dec 2026.
let cf = joinpath(PIN_ROOT, "setaside_wire_cmel_16dec.json")
    if !isfile(cf)
        push!(bad, "setaside_wire_cmel_16dec.json is missing")
    else
        bytes2hex(SHA.sha256(read(cf))) == "6ef6ed3d53cb1f90ff6f63e606dccb1c026783d89dedee3cf63bd52e71e60de3" || push!(bad, "pinned file setaside_wire_cmel_16dec.json changed")
        wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json")); adds = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire_additions.json"))["additions"]
        for (name, w) in JSON.parsefile(cf)["additions"], (rid, xs) in w["cases"], x in xs
            for ev in x["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "CM.EL set-aside $(x["case"]): evidence file $ev is missing")
            end
            for src in (wire, adds)
                any(y -> strip(string(get(y, "case", ""))) == x["case"], get(get(get(src, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "CM.EL set-aside $(x["case"]) repeats an earlier wire entry")
            end
            (x["rule"] == "R2" && occursin("Owner ruling of 16 Dec 2026", x["note"])) || push!(bad, "CM.EL set-aside $(x["case"]): not an R2 entry citing the owner ruling of 16 Dec 2026")
        end
    end
end
# 16 Dec 2026 (merge C): setaside_wire_hahn_cmel_16dec.json (owner ruling of 16 Dec 2026: R1 for the hahn CM.EL case only) and setaside_wire_removals_glmm_16dec.json (65 stale entries of cases that match R in the
# rerun of 16 Dec 2026) are pinned by sha256. Hahn: one entry, rule R1, case hahn/CM.EL, evidence files exist, the owner ruling is cited, no repeat of another wire file. Removals: every removed case is an entry of the
# pinned wire or of an additions file, every evidence file exists, and the evidence table has one row per removed case, each with old result fail and new result match.
let hf = joinpath(PIN_ROOT, "setaside_wire_hahn_cmel_16dec.json"), rf = joinpath(PIN_ROOT, "setaside_wire_removals_glmm_16dec.json")
    wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json"))
    adds = [JSON.parsefile(joinpath(PIN_ROOT, f))["additions"] for f in ("setaside_wire_additions.json", "setaside_wire_additions_b.json", "setaside_wire_additions_jd.json", "setaside_wire_cmel_16dec.json", "setaside_wire_additions_r7.json") if isfile(joinpath(PIN_ROOT, f))]
    if !isfile(hf)
        push!(bad, "setaside_wire_hahn_cmel_16dec.json is missing")
    else
        bytes2hex(SHA.sha256(read(hf))) == "bde8ed5e33988a83f48c2c12e9399fa20570b255b239aa4be0565523975c7640" || push!(bad, "pinned file setaside_wire_hahn_cmel_16dec.json changed")
        for (name, w) in JSON.parsefile(hf)["additions"], (rid, xs) in w["cases"], x in xs
            (name == "rma_glmm" && rid == "glmm_cmel_jlfix14_hahn" && x["rule"] == "R1" && strip(string(x["case"])) == "hahn/CM.EL") || push!(bad, "hahn wire: R1 is for rma_glmm / hahn/CM.EL only, not $name / $rid / $(x["case"]) / $(x["rule"])")
            occursin("Owner ruling of 16 Dec 2026", x["note"]) || push!(bad, "hahn wire: the owner ruling is not cited")
            for ev in x["evidence"]
                isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "hahn wire: evidence file $ev is missing")
            end
            for src in [wire; adds]
                any(y -> strip(string(get(y, "case", ""))) == x["case"], get(get(get(src, name, Dict()), "cases", Dict()), rid, [])) && push!(bad, "hahn wire: $(x["case"]) repeats an entry of another wire file")
            end
        end
    end
    if !isfile(rf)
        push!(bad, "setaside_wire_removals_glmm_16dec.json is missing")
    else
        bytes2hex(SHA.sha256(read(rf))) == "4fa82b905967bff770ab1027caf8010457e96a59648d75ff789ad2d5dc9427e1" || push!(bad, "pinned file setaside_wire_removals_glmm_16dec.json changed")
        rows = Set{Tuple{String,String,String}}(); evs = Set{String}()
        for (name, w) in JSON.parsefile(rf)["removals"]
            for e in w["evidence"]; push!(evs, string(e)); isfile(joinpath(PIN_ROOT, e)) || push!(bad, "glmm removal ($name): evidence file $e is missing"); end
            for (rid, cs) in w["cases"], c in cs
                inwire = any(src -> any(y -> strip(string(get(y, "case", ""))) == c, get(get(get(src, name, Dict()), "cases", Dict()), rid, [])), [wire; adds])
                inwire || push!(bad, "glmm removal $c ($name / $rid) is not an entry of the pinned wire or the additions files")
                push!(rows, (name, rid, c))
            end
        end
        got = Set{Tuple{String,String,String}}()
        for e in evs, line in eachline(joinpath(PIN_ROOT, e))
            (isempty(line) || startswith(line, "#") || startswith(line, "name\t")) && continue
            f = split(line, '\t'); (f[5] == "fail" && f[7] == "match") || push!(bad, "glmm removal evidence: $(f[1]) / $(f[3]) is not fail then match")
            push!(got, (f[1], f[2], f[3]))
        end
        got == rows || push!(bad, "glmm removal evidence table does not have exactly one row per removed case: $(length(rows)) removals, $(length(got)) rows")
    end
end
# 17 Dec 2026 (lane jl-jg2-16dec): setaside_wire_removals_jg2_17dec.json (2 stale entries of cases that match R in the rerun of their lane on the merged tree, same owner ruling of 16 Dec 2026) is pinned by sha256;
# every removed case is an entry of the pinned wire, every evidence file exists, and the evidence table has exactly one row per removed case, each with old result fail and new result match.
let rf = joinpath(PIN_ROOT, "setaside_wire_removals_jg2_17dec.json")
    if !isfile(rf)
        push!(bad, "setaside_wire_removals_jg2_17dec.json is missing")
    else
        wire = JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json"))
        bytes2hex(SHA.sha256(read(rf))) == "f9d9f41477e288bacf300b50ec44b975e67308ae4dc9f8e79e87003c5d1d85f1" || push!(bad, "pinned file setaside_wire_removals_jg2_17dec.json changed")
        rows = Set{Tuple{String,String,String}}(); evs = Set{String}()
        for (name, w) in JSON.parsefile(rf)["removals"]
            for e in w["evidence"]; push!(evs, string(e)); isfile(joinpath(PIN_ROOT, e)) || push!(bad, "jg2 removal ($name): evidence file $e is missing"); end
            for (rid, cs) in w["cases"], c in cs
                any(y -> strip(string(get(y, "case", ""))) == c, get(get(get(wire, name, Dict()), "cases", Dict()), rid, [])) || push!(bad, "jg2 removal $c ($name / $rid) is not an entry of the pinned wire")
                push!(rows, (name, rid, c))
            end
        end
        got = Set{Tuple{String,String,String}}()
        for e in evs, line in eachline(joinpath(PIN_ROOT, e))
            (isempty(line) || startswith(line, "#") || startswith(line, "name\t")) && continue
            f = split(line, '\t'); (f[5] == "fail" && f[7] == "match") || push!(bad, "jg2 removal evidence: $(f[1]) / $(f[3]) is not fail then match")
            push!(got, (f[1], f[2], f[3]))
        end
        got == rows || push!(bad, "jg2 removal evidence table does not have exactly one row per removed case: $(length(rows)) removals, $(length(got)) rows")
    end
end
# 16 Dec 2026 (merge C, review of merge B): a Julia commit sha on a page must be marked "local commit <sha>" (the porting commits are not on GitHub). Any 7-character hex word with a digit and a letter in the
# text of a page (outside tags) that is not marked is rejected, except 0031b3e, R metafor's own published commit.
let n = 0
    for f in files
        s = replace(read(f, String), r"<script.*?</script>"s => " ", r"<style.*?</style>"s => " ", r"<[^>]*>" => " ")
        for m in eachmatch(r"(?<![0-9A-Za-z./_#-])[0-9a-f]{7}(?![0-9A-Za-z_-])", s)
            w = m.match
            (occursin(r"[0-9]", w) && occursin(r"[a-f]", w)) || continue
            w == "0031b3e" && continue
            pre = s[max(1, m.offset - 13):prevind(s, m.offset)]
            endswith(pre, "local commit ") || (n += 1; n <= 20 && push!(bad, "$(relpath(f, HTML)): commit sha $w is not marked 'local commit'"))
        end
    end
end
# 16 Dec 2026 (merge C, review): the second note-overrides file is pinned by sha256 as a whole (its _note and every old and new text), and no evidence file cited by a new wire file may be ignored by .gitignore
# (a fresh clone would miss it). git check-ignore is asked for every records/ path found in those files; outside a git checkout the question is skipped.
let of = joinpath(PIN_ROOT, "setaside_note_overrides_c.json")
    isfile(of) && (bytes2hex(SHA.sha256(read(of))) == "b3d108b275a1c95fe52e669ecce01e707fe4f6cde078e4138431fd8a7482af8f" || push!(bad, "pinned file setaside_note_overrides_c.json changed"))
    if isdir(joinpath(@__DIR__, "..", ".git"))
        for f in ("setaside_wire_additions.json", "setaside_wire_additions_b.json", "setaside_wire_additions_jd.json", "setaside_wire_cmel_16dec.json", "setaside_wire_additions_r7.json", "setaside_wire_hahn_cmel_16dec.json",
                  "setaside_wire_removals_glmm_16dec.json", "setaside_wire_removals_jg2_17dec.json", "setaside_evidence_paths_c.json", "setaside_note_overrides_c.json",
                  "setaside_wire_additions_17dec.json", "setaside_wire_removals_17dec.json", "noise_wire_removals_17dec.json")
            isfile(joinpath(PIN_ROOT, f)) || continue
            for m in eachmatch(r"records/[A-Za-z0-9_./-]+\.[A-Za-z0-9]+", read(joinpath(PIN_ROOT, f), String))
                p = joinpath(@__DIR__, m.match)
                isfile(p) || continue
                success(`git -C $(@__DIR__) check-ignore -q $p`) && push!(bad, "$f cites $(m.match), which .gitignore ignores (a fresh clone would not have it)")
            end
        end
    end
end

# 17 Dec 2026 (merge D, owner rulings of 17 Dec 2026): three new files are pinned by sha256: setaside_wire_additions_17dec.json (radial/gEL R2; the 8 labbe legend cases R2; update and update_rma: G_bcg_CMEL-level90 R2 and
# LS_bcg-formula_plus_year R1), setaside_wire_removals_17dec.json (the stale R2 entry update/G_bcg_UMFS-formula_ablat) and noise_wire_removals_17dec.json (the 3 stale rma.mv noise entries). Each of them is checked for the exact set of
# entries, for evidence files that exist and are not ignored by .gitignore, and, for the removals, for one evidence row "fail then match" per removed case whose two result files still have the sha256 written in the table. A missing or
# unreadable file is reported as one problem line, never as a traceback. The page checks: the labbe page states the legend fault with the counts 8 of 13, radial and plot_infl no longer carry the old caution and name the drawing check,
# Limitations and News say that the conflict is settled for the two names, and update, update_rma and COMPATIBILITY.md say that the old J31 test fails on one assertion and was left untouched.
let
    wfile = "setaside_wire_additions_17dec.json"; sfile = "setaside_wire_removals_17dec.json"; nfile = "noise_wire_removals_17dec.json"
    PINS17 = (wfile => "12a6cdadef1549f186c731e2546970f871600b1ae34f80350e094b1c61b80c58", sfile => "50bb0996972a9b71df69e151e326b8c8c96301833626eff63767353ddd195e67", nfile => "d424710f27406227d5d753d76e008d8f3479dbe893daa1f9ff0440d4bb6d06b1", "setaside_note_overrides_d.json" => "33f4d8c0f41070074b285b5e49d54cf3905c6942ef8bf483b7a06ece503ab456")
    okfile = Dict{String,Bool}()
    for (f, h) in PINS17
        p = joinpath(PIN_ROOT, f)
        if !isfile(p)
            push!(bad, "$f is missing"); okfile[f] = false
        elseif bytes2hex(SHA.sha256(read(p))) != h
            push!(bad, "pinned file $f changed"); okfile[f] = false
        else
            okfile[f] = true
        end
    end
    readj(f) = try JSON.parsefile(joinpath(PIN_ROOT, f)) catch err; push!(bad, "$f cannot be read: $(first(split(sprint(showerror, err), '\n')))"); nothing end
    evok(f, ev) = (isfile(joinpath(PIN_ROOT, ev)) || push!(bad, "$f: evidence file $ev is missing"))
    labbe8 = ["labbe/lty$(a)-legend-ci$(b)pi$(c)" for a in (3, 4) for b in (0, 1) for c in (0, 1)]
    wantw = Set{Tuple{String,String,String,String}}([("radial", "radial_data_fresh", "radial/gEL", "R2")])
    for c in labbe8; push!(wantw, ("labbe", "labbe_lty_fresh", c, "R2")); end
    for nm in ("update", "update_rma"); push!(wantw, (nm, "update_allclasses_fresh", "update/G_bcg_CMEL-level90", "R2")); push!(wantw, (nm, "update_allclasses_fresh", "update/LS_bcg-formula_plus_year", "R1")); end
    wire17 = isfile(joinpath(PIN_ROOT, "setaside_wire.json")) ? JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json")) : Dict{String,Any}()
    adds17 = [JSON.parsefile(joinpath(PIN_ROOT, f))["additions"] for f in ("setaside_wire_additions.json", "setaside_wire_additions_b.json", "setaside_wire_additions_jd.json", "setaside_wire_cmel_16dec.json", "setaside_wire_additions_r7.json", "setaside_wire_hahn_cmel_16dec.json") if isfile(joinpath(PIN_ROOT, f))]
    inwire17(name, rid, c) = any(src -> any(y -> strip(string(get(y, "case", ""))) == c, get(get(get(src, name, Dict()), "cases", Dict()), rid, [])), [[wire17]; adds17])
    if get(okfile, wfile, false) && (J = readj(wfile)) !== nothing
        gotw = Set{Tuple{String,String,String,String}}()
        try
            for (name, w) in J["additions"], (rid, xs) in w["cases"], x in xs
                push!(gotw, (name, rid, strip(string(x["case"])), string(x["rule"])))
                for ev in x["evidence"]
                    evok(wfile, ev)
                end
                x["rule"] == "R2" && !occursin("Owner ruling of 17 Dec 2026", x["note"]) && push!(bad, "$wfile: $(x["case"]) does not cite the owner ruling of 17 Dec 2026")
                name == "labbe" && !occursin("8 of the 13 live-R calls", x["note"]) && push!(bad, "$wfile: $(x["case"]) does not state the legend fault with the counts 8 of the 13")
                inwire17(name, rid, strip(string(x["case"]))) && push!(bad, "$wfile: $(x["case"]) repeats an entry of another wire file")
            end
        catch err
            push!(bad, "$wfile is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
        gotw == wantw || push!(bad, "$wfile does not hold exactly the expected entries: missing $(sort(collect(setdiff(wantw, gotw)))), extra $(sort(collect(setdiff(gotw, wantw))))")
    end
    # the two removals files
    function evrows17(f, evs)
        rows = Set{Tuple{String,String,String}}()
        for e in evs
            p = joinpath(PIN_ROOT, e)
            (endswith(e, ".tsv") && isfile(p)) || continue
            for line in eachline(p)
                (isempty(line) || startswith(line, "#") || startswith(line, "name\t")) && continue
                g = split(line, '\t')
                if length(g) >= 7 && g[4] == "fail" && g[6] == "match"
                    push!(rows, (String(g[1]), String(g[2]), String(g[3])))
                else
                    push!(bad, "$f: evidence row of $(first(g, 3)) is not fail then match")
                end
            end
            hl = join(filter(l -> startswith(l, "#"), readlines(p)), " ")
            for (fn, key) in (("compare-details-earlier-run.json", "old = compare-details-earlier-run.json (sha256 "), ("compare-details-rerun-17dec.json", "new = compare-details-rerun-17dec.json (sha256 "))
                q = joinpath(dirname(p), fn)
                (isfile(q) && occursin(key * bytes2hex(SHA.sha256(read(q))) * ")", hl)) || push!(bad, "$f: the result file $fn is missing or does not have the sha256 written in $(basename(p))")
            end
        end
        rows
    end
    wantrem = Set{Tuple{String,String,String}}()
    for nm in ("update", "update_rma"), c in ("update/MV_bcg-formula_plus", "update/MV_bcgna-formula_plus", "update/MV_bcgna_m1-formula_plus"); push!(wantrem, (nm, "update_allclasses_fresh", c)); end
    wantsrem = Set{Tuple{String,String,String}}([(nm, "update_allclasses_fresh", "update/G_bcg_UMFS-formula_ablat") for nm in ("update", "update_rma")])
    for (f, want, kind) in ((nfile, wantrem, :noise), (sfile, wantsrem, :setaside))
        get(okfile, f, false) || continue
        (J = readj(f)) === nothing && continue
        rem = Set{Tuple{String,String,String}}(); evs = String[]
        try
            nwire = kind == :noise ? JSON.parsefile(joinpath(PIN_ROOT, "noise_wire.json")) : nothing
            for (name, w) in J["removals"]
                for e in w["evidence"]; push!(evs, string(e)); evok(f, e); end
                isempty(strip(string(get(w, "reason", "")))) && push!(bad, "$f: the entry for $name has no reason")
                for (rid, cs) in w["cases"], c in cs
                    push!(rem, (name, rid, string(c)))
                    if kind == :noise
                        string(c) in [string(x) for x in get(get(get(nwire, name, Dict()), "cases", Dict()), rid, [])] || push!(bad, "$f: $c is not an entry of noise_wire.json for $name")
                    else
                        inwire17(name, rid, string(c)) || push!(bad, "$f: $c is not an entry of the pinned wire for $name")
                    end
                end
            end
        catch err
            push!(bad, "$f is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
        rem == want || push!(bad, "$f does not remove exactly the expected cases: missing $(sort(collect(setdiff(want, rem)))), extra $(sort(collect(setdiff(rem, want))))")
        rows = evrows17(f, unique(evs))
        rows == rem || push!(bad, "$f: the evidence table does not have exactly one row per removed case ($(length(rem)) removals, $(length(rows)) rows)")
    end
    # evidence cited by the page text (drawing check) exists and is not ignored
    for ev in ("records/evidence-17dec/jp-17dec/drawing/draw-check-output.txt", "records/evidence-17dec/jp-17dec/drawing/draw-results.json")
        p = joinpath(@__DIR__, ev)
        isfile(p) || push!(bad, "drawing evidence $ev is missing")
        isfile(p) && isdir(joinpath(@__DIR__, "..", ".git")) && success(`git -C $(@__DIR__) check-ignore -q $p`) && push!(bad, "drawing evidence $ev is ignored by .gitignore (a fresh clone would not have it)")
    end
    # (a) the Mac-only notices: every page that carries a notice must carry its headline and its conditions, not only the id (all pages with either id, not only verification.html)
    nnotice = 0
    for (id, switch) in (("mv-rorder-notice", "METAFOR_MV_VECLIB=0 opts out"), ("glmm-rorder-notice", "METAFOR_GLMM_VECLIB=0 opts out"))
        for f in files
            h = read(f, String)
            occursin("id=\"$id\"", h) || continue
            ms = collect(eachmatch(Regex("<p class=\"note\" id=\"$id\">(.*?)</p>", "s"), h))
            length(ms) == 1 || (push!(bad, "$(relpath(f, HTML)): the notice $id is not exactly one paragraph"); continue)
            t = replace(ms[1].captures[1], r"<[^>]*>" => "")
            nnotice += 1
            (occursin("Platform.", t) && occursin("Measured on macOS arm64.", t) && occursin("libRlapack", t) && occursin(switch, t)) || push!(bad, "$(relpath(f, HTML)): the notice $id lost its headline (Measured on macOS arm64.), its libRlapack condition or its switch")
        end
    end
    nnotice == 30 || push!(bad, "$nnotice Mac-only notices found on the pages (expected 30)")   # merge F: 28 of merge E plus the FitStats and PredictRma pages (port-records)
    # (b) strings that must appear on no page at all (branch and folder names of the porting work, tools, local paths)
    FORBID17 = r"jl-merge-|jl-jp-|jl-jf-|jl-r7-|jl-l2|m2/local-snapshot|codex/|docs-l1c|pkgdown-sites|gh-pages|claude|codex|subagent|anthropic|/private/tmp|scratchpad|/Users/|metafor-work|totoro|dropbox|NOT FOR PUBLISH"i
    nforb = 0
    for f in files
        m = match(FORBID17, read(f, String))
        m === nothing || (nforb += 1; nforb <= 10 && push!(bad, "$(relpath(f, HTML)): forbidden string '$(m.match)' on a page"))
    end
    # page checks
    pagesof17 = Dict{String,String}()
    for line in eachline(joinpath(BUILDDIR, "exports.tsv")); n, p = split(line, '\t'); pagesof17[n] = joinpath(HTML, p); end
    pg(n) = haskey(pagesof17, n) && isfile(pagesof17[n]) ? read(pagesof17[n], String) : (push!(bad, "page of $n not found for the merge D checks"); "")
    pl = pg("labbe"); (occursin("8 of the 13 live-R calls", pl) && occursin("legend", pl) && occursin("R2", pl)) || push!(bad, "labbe page: the legend fault is not stated with the counts 8 of the 13")
    for n in ("radial", "plot_infl")
        pp = pg(n)
        occursin("Drawing check of 17 December 2026", pp) || push!(bad, "$n page: the drawing check of 17 December 2026 is not named")
        occursin(r"records disagree|disagree on whether", pp) && push!(bad, "$n page: the lifted caution (records disagree on the renderer) is still printed")
    end
    for n in ("update", "update_rma")
        pu = pg(n)
        (occursin("runtests_j31_updfam.jl", pu) && occursin("runtests_j31_updfam_jf16.jl", pu)) || push!(bad, "$n page: the old J31 test and its new copy are not named")
    end
    for (fn, must) in (("limitations.html", "A drawing check of 2026-12-17 settles it"), ("news.html", "2026-12-17"))
        p = joinpath(HTML, fn); (isfile(p) && occursin(must, read(p, String))) || push!(bad, "$fn: the text '$must' is missing")
    end
    cm = joinpath(@__DIR__, "..", "COMPATIBILITY.md")
    isfile(cm) && (c = read(cm, String); (occursin("runtests_j31_updfam_jf16.jl", c) && occursin("8 of the 13 calls differ", c) && occursin("17 December 2026", c)) || push!(bad, "COMPATIBILITY.md: the J31 test note or the labbe legend counts are missing"))
end

# 19 Dec 2026 (merge E; owner rulings: stale entries are retired, the CM.EL ruling covers the dat.bcg CM.EL fit read through vcov, summary and predict, the R-order path of rma.ls is the default on macOS arm64 only,
# R1 = R's own movement under the 20-seed relative 1e-12 jitter is at least the gap). New files, each pinned by sha256: the two removals files with their evidence tables and case extracts, the CM.EL read-through
# wire with its table, the R1 wire with its ratio table. Checked: every removed case is an entry of a pinned wire or additions file; the evidence table has exactly one row "fail then match" per removed case;
# every cited evidence file exists and is not ignored by .gitignore; the CM.EL file holds exactly its four entries; the R1 file uses rule R1 only and its ratio table shows a ratio of at least 1 with 20 seeds
# for every element; the notice ls-rorder-notice stands on exactly the pages of LS names and on verification.html with its headline, the libRlapack condition and the switch; COMPATIBILITY.md names the old
# j24 test that fails one assertion by design. A missing or unreadable file is one problem line, never a traceback.
let
    sfile = "setaside_wire_removals_e_19dec.json"; nfile = "noise_wire_removals_e_19dec.json"; cfile = "setaside_wire_cmel_e_19dec.json"; rfile = "setaside_wire_r1_e_19dec.json"
    EE = "records/setaside-evidence-19dec/e-19dec"; EN = "records/noise-evidence-19dec/e-19dec"
    PINS_E = (sfile => "383f78415974b51380df2dbb792763f58c7e1ba544449c4e21bc0a2de67c41d8", nfile => "8f6fb3ed26647a63da71ef665904d98e9d8118a1e512d4360d15b4ffef514696", cfile => "654e3b9c36b39e521875570768bf03a4966eabcfd9b5687f00b46bd2b779e028", rfile => "c91ec326c1b4e299ba8c5f3fab32ee334b5e43e1595096e71191087a22ea2c1e",
              "$EE/evidence-removed-cases.tsv" => "75e407b29846a217d8794ed192e6e8d14f992c28d390f269a901d25723f6ca52", "$EN/evidence-removed-cases.tsv" => "7dd0f5c11b65092a52154bec8b68f79525a40ef12bc53483ab994dd620aff6aa",
              "$EE/case-status-extract.json" => "22a6dab1adcea39a67b2cd200f66d045e94d27ef58119518b38a82930ec51f29", "$EN/case-status-extract.json" => "70fdec1364b2eed2fed2b229ac72570517a0d3a8b773e662cab8c25eec2cc74a",
              "records/setaside-evidence-19dec/cmel-e/cmel-read-through-cases.tsv" => "0a65c4d436b03fc3dcaec08c7dc85a15923cadf0def53a75286d2adeea52dfed",
              "records/setaside-evidence-19dec/r1-e/r1-ratio-table.tsv" => "2bf58ed679fd471e20b45f3f6d32904ab89ea8d86fc873b6da5810ff7343bc4f",
              "setaside_evidence_paths_e.json" => "af0ca1507921b590ba9c672ea16183e0473ae4b130373dbdc7d7ce3b44fcd1bc", "records/setaside-evidence-19dec/permutest-e/permutest.txt" => "da5796483080e669c84f7af8ce191a6bf470a731514111b573d40a6f3e7859cb",
              "records/evidence-19dec/print-token/evidence-print-token-19dec-fresh.jl" => "14beb09d446722487b39d05f3f90b1566fdf38bec8cf3680930c6adc37590c63",
              "records/evidence-20dec/argsweep-glmm/evidence-jl-argsweep-fresh-r4-12dec.jl" => "9a5c1e78abc18c7c4d292521abebf1b0fef5fa59cfc3f68f3d1d7c84db700b2d", "records/evidence-20dec/argsweep-glmm/rows-jl-argsweep.tsv" => "09d6f9ff27255cc14c2cb6d0887c4938c9405d6f039f81c1785b968142e1d239", "records/evidence-20dec/argsweep-glmm/classification.tsv" => "2792ab7c4440738085e9986174c72232450481d3e61f5f296391783f5a1761d2")   # the last three: merge G2, 20 Dec 2026
    okf = Dict{String,Bool}()
    for (f, h) in PINS_E
        q = joinpath(PIN_ROOT, f)
        okf[f] = isfile(q) ? (bytes2hex(SHA.sha256(read(q))) == h || (push!(bad, "pinned file $f changed"); false)) : (push!(bad, "$f is missing"); false)
    end
    readj(f) = try JSON.parsefile(joinpath(PIN_ROOT, f)) catch err; push!(bad, "$f cannot be read: $(first(split(sprint(showerror, err), '\n')))"); nothing end
    ingit = isdir(joinpath(@__DIR__, "..", ".git"))
    function evok(f, ev)
        q = joinpath(PIN_ROOT, ev)
        isfile(q) || (push!(bad, "$f: evidence file $ev is missing"); return)
        q2 = joinpath(@__DIR__, ev)
        ingit && isfile(q2) && success(`git -C $(@__DIR__) check-ignore -q $q2`) && push!(bad, "$f cites $ev, which .gitignore ignores (a fresh clone would not have it)")
    end
    addfiles = ("setaside_wire_additions.json", "setaside_wire_additions_b.json", "setaside_wire_additions_jd.json", "setaside_wire_cmel_16dec.json", "setaside_wire_additions_r7.json", "setaside_wire_hahn_cmel_16dec.json", "setaside_wire_additions_17dec.json")
    wireE = isfile(joinpath(PIN_ROOT, "setaside_wire.json")) ? JSON.parsefile(joinpath(PIN_ROOT, "setaside_wire.json")) : Dict{String,Any}()
    addsE = [JSON.parsefile(joinpath(PIN_ROOT, f))["additions"] for f in addfiles if isfile(joinpath(PIN_ROOT, f))]
    inwire(name, rid, c) = any(src -> any(y -> y isa AbstractDict && strip(string(get(y, "case", ""))) == c, get(get(get(src, name, Dict()), "cases", Dict()), rid, [])), [[wireE]; addsE])
    nwE = isfile(joinpath(PIN_ROOT, "noise_wire.json")) ? JSON.parsefile(joinpath(PIN_ROOT, "noise_wire.json")) : Dict{String,Any}()
    if isfile(joinpath(PIN_ROOT, "noise_wire_additions.json"))
        for (k, v) in JSON.parsefile(joinpath(PIN_ROOT, "noise_wire_additions.json"))["additions"]; nwE[k] = v; end
    end
    innoise(name, rid, c) = string(c) in [string(x) for x in get(get(get(nwE, name, Dict()), "cases", Dict()), rid, [])]
    for (f, kind) in ((sfile, :setaside), (nfile, :noise))
        get(okf, f, false) || continue
        (J = readj(f)) === nothing && continue
        rem = Set{Tuple{String,String,String}}(); evs = String[]
        try
            for (name, w) in J["removals"]
                for e in w["evidence"]; push!(evs, string(e)); evok(f, string(e)); end
                isempty(strip(string(get(w, "reason", "")))) && push!(bad, "$f: the entry for $name has no reason")
                for (rid, cs) in w["cases"], c in cs
                    push!(rem, (name, rid, string(c)))
                    (kind == :noise ? innoise(name, rid, string(c)) : inwire(name, rid, string(c))) || push!(bad, "$f: $c is not an entry of the pinned $(kind == :noise ? "noise" : "set-aside") wire for $name / $rid")
                end
            end
        catch err
            push!(bad, "$f is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
        isempty(rem) && push!(bad, "$f removes nothing")
        rows = Tuple{String,String,String}[]
        for e in unique(evs)
            q = joinpath(PIN_ROOT, e); (endswith(e, ".tsv") && isfile(q)) || continue
            for line in eachline(q)
                (isempty(line) || startswith(line, "#") || startswith(line, "name\t")) && continue
                g = split(line, '\t')
                (length(g) >= 7 && g[4] == "fail" && g[6] == "match") ? push!(rows, (String(g[1]), String(g[2]), String(g[3]))) : push!(bad, "$f: evidence row of $(first(g, 3)) is not fail then match")
            end
        end
        (length(rows) == length(Set(rows)) && Set(rows) == rem) || push!(bad, "$f: the evidence table does not have exactly one row per removed case ($(length(rem)) removals, $(length(rows)) rows)")
    end
    # the CM.EL read-through wire: exactly four entries, rule R2, the owner ruling cited
    if get(okf, cfile, false) && (J = readj(cfile)) !== nothing
        want = Set([("predict", "predict_fresh", "predict/GL_cmel", "R2"), ("vcov", "vcov_fresh", "vcov/GL_cmel", "R2"), ("SummaryRma", "summary_fresh", "summary/GL_cmel", "R2"), ("SummaryRmaX", "summary_fresh", "summary/GL_cmel", "R2")])
        got = Set{Tuple{String,String,String,String}}()
        try
            for (name, w) in J["additions"], (rid, xs) in w["cases"], x in xs
                push!(got, (name, rid, strip(string(x["case"])), string(x["rule"])))
                for ev in x["evidence"]; evok(cfile, string(ev)); end
                occursin("Owner ruling of 16 Dec 2026", x["note"]) && occursin("vcov, summary and predict", x["note"]) || push!(bad, "$cfile: $(x["case"]) does not cite the owner ruling and its extension to vcov, summary and predict")
                inwire(name, rid, strip(string(x["case"]))) && push!(bad, "$cfile: $(x["case"]) repeats an entry of another wire file")
            end
        catch err
            push!(bad, "$cfile is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
        got == want || push!(bad, "$cfile does not hold exactly the expected entries: missing $(sort(collect(setdiff(want, got)))), extra $(sort(collect(setdiff(got, want))))")
    end
    # the R1 wire: rule R1 only; every element row of each case has 20 seeds and a ratio of at least 1
    if get(okf, rfile, false) && (J = readj(rfile)) !== nothing
        try
            for (name, w) in J["additions"], (rid, xs) in w["cases"], x in xs
                x["rule"] == "R1" || push!(bad, "$rfile: $(x["case"]) uses rule $(x["rule"]), not R1")
                for ev in x["evidence"]; evok(rfile, string(ev)); end
                inwire(name, rid, strip(string(x["case"]))) && push!(bad, "$rfile: $(x["case"]) repeats an entry of another wire file")
                tabs = [string(e) for e in x["evidence"] if endswith(string(e), "r1-ratio-table.tsv")]
                n = 0
                for t in tabs, line in (isfile(joinpath(PIN_ROOT, t)) ? eachline(joinpath(PIN_ROOT, t)) : String[])
                    g = split(line, '\t'); (length(g) >= 13 && g[1] == name && g[2] == rid && g[3] == strip(string(x["case"]))) || continue
                    n += 1
                    (length(split(g[12], ';')) == 20 && something(tryparse(Float64, g[9]), 0.0) >= 1.0 && startswith(g[13], "FOUND")) || push!(bad, "$rfile: the ratio table does not show R1 for $(x["case"]), element $(g[4])")
                end
                n > 0 || push!(bad, "$rfile: the ratio table has no row for $name / $rid / $(x["case"])")
            end
        catch err
            push!(bad, "$rfile is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
    end
    # 20 Dec 2026 (lane jl-n-perm): two R1 files measured afresh on the current port values (permutest.rma.ls::att; the two rows of plot.permutest). Pinned files; each file holds exactly its closed
    # list under rule R1; every element row has 20 seeds and a ratio of at least 1.
    for (nf, want, pins) in (("setaside_wire_r1_n_20dec.json", [("permutest", "argsweep_permutest_fresh", "permutest.rma.ls::att")], ("setaside_wire_r1_n_20dec.json" => "b9e64202f9ace08d4ae7d32bf1c910760b62fdf259761b2f0036574cb5dbf9c9", "records/setaside-evidence-20dec/r1-n/r1-ratio-table.tsv" => "07acbbf5f5218408f04926d2dac668943e881c352f3ee551aae2e3fa3c063bb0", "records/setaside-evidence-20dec/r1-n/r1-permutest-ls-att.R" => "bfe6c526b3bd24908fae36a7f291e5145656b958546a44238aef475144dc8534", "records/setaside-evidence-20dec/r1-n/r1-permutest-ls-att-R.json" => "429e6aa5f4b8ca6e57824b7195c5c3bab394323856f26dad9fc27a301e65aa8d", "records/setaside-evidence-20dec/r1-n/make_r1_table.py" => "9a299a3e1215d08f4dce6c2961f4250a340d8a8e4d79c3a318ec946e2de275c9", "records/setaside-evidence-20dec/r1-n/port-att-bc7f90fe.txt" => "3fe4d731fa8166eadae434e62dcaac7c54402a39d5b3743f004a6022a8256cbf")),
                             ("setaside_wire_r1_n_plot_20dec.json", [("plot_permutest", "argsweep_plot_permutest_fresh", "plot.permutest.rma.uni::QS"), ("plot_permutest", "argsweep_plot_permutest_fresh", "plot.permutest.rma.uni::alpha")], ("setaside_wire_r1_n_plot_20dec.json" => "4c4acebc215d7583fa4635d2657e8e2287b0ba5e984206f1a41b295f3c6a3438", "records/setaside-evidence-20dec/r1-n-plot/r1-ratio-table.tsv" => "abb6ae515f4df49faab2aaca930d4d5399ec3c460ce37b1ab33c5ad839215b7c", "records/setaside-evidence-20dec/r1-n-plot/r1-plot-permutest-ls.R" => "fa55840da45e026d0e5a41be6f53ef91009cfaa19df5c7d56bd55faff0f70e82", "records/setaside-evidence-20dec/r1-n-plot/r1-plot-permutest-ls-R.json" => "1c67f905b53e2a080500622d3ed43d5538f22bbe74b06b811cd52e36f5540014", "records/setaside-evidence-20dec/r1-n-plot/make_r1_table.py" => "55a9d911220f0e8575e509fda2fe21362fe6273c5d0805dbb35f647f59756921", "records/setaside-evidence-20dec/r1-n-plot/port-plot-permutest-ls-bc7f90fe.txt" => "398a6ee49c1577a671cde1f06bd5635758b085023a1d1f40dcd651b6b4eb23f0")))
        okn = true
        for (f, h) in pins
            q = joinpath(PIN_ROOT, f)
            isfile(q) ? (bytes2hex(SHA.sha256(read(q))) == h || (push!(bad, "pinned file $f changed"); okn = false)) : (push!(bad, "$f is missing"); okn = false)
        end
        (okn && (J = readj(nf)) !== nothing) || continue
        try
            ents = [(name, rid, x) for (name, w) in J["additions"] for (rid, xs) in w["cases"] for x in xs]
            (sort([(n, r, strip(string(x["case"]))) for (n, r, x) in ents]) == want && all(e -> e[3]["rule"] == "R1", ents)) || push!(bad, "$nf does not hold exactly its expected entries under rule R1")
            for (name, rid, x) in ents
                for ev in x["evidence"]; evok(nf, string(ev)); end
                n = 0
                for t in [string(e) for e in x["evidence"] if endswith(string(e), "r1-ratio-table.tsv")], line in (isfile(joinpath(PIN_ROOT, t)) ? eachline(joinpath(PIN_ROOT, t)) : String[])
                    g = split(line, '\t'); (length(g) >= 13 && g[1] == name && g[2] == rid && g[3] == strip(string(x["case"]))) || continue
                    n += 1
                    (length(split(g[12], ';')) == 20 && something(tryparse(Float64, g[9]), 0.0) >= 1.0 && startswith(g[13], "FOUND")) || push!(bad, "$nf: the ratio table does not show R1 for $(x["case"]), element $(g[4])")
                end
                n > 0 || push!(bad, "$nf: the ratio table has no row for $name / $rid / $(x["case"])")
            end
        catch err
            push!(bad, "$nf is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
    end
    # the Mac-only notice of the rma.ls path
    wantls = Set(["AnovaWald", "rtext", "PermutestRmaUni", "Rma", "RmaLs", "SummaryRma", "SummaryRmaX", "anova", "anova_list", "as_data_frame", "as_data_frame_anova", "as_data_frame_list_anova", "as_data_frame_list_confint", "as_data_frame_vif", "coef", "confint", "fitstats", "permutest", "permutest_ls", "plot_profile", "predict", "profile", "profile_rma_ls", "se", "se_rma", "update", "update_rma", "vcov", "vcov_mat"])
    pagesofE = Dict{String,String}()
    for line in eachline(joinpath(BUILDDIR, "exports.tsv")); n, q = split(line, '\t'); pagesofE[joinpath(HTML, q)] = n; end
    hasls = Set{String}(); nls = 0
    for f in files
        h = read(f, String)
        occursin("id=\"ls-rorder-notice\"", h) || continue
        push!(hasls, f)
        ms = collect(eachmatch(r"<p class=\"note\" id=\"ls-rorder-notice\">(.*?)</p>"s, h))
        length(ms) == 1 || (push!(bad, "$(relpath(f, HTML)): the notice ls-rorder-notice is not exactly one paragraph"); continue)
        t = replace(ms[1].captures[1], r"<[^>]*>" => ""); nls += 1
        (occursin("Platform.", t) && occursin("Measured on macOS arm64.", t) && occursin("libRlapack", t) && occursin("METAFOR_LS_VECLIB=0 opts out", t)) || push!(bad, "$(relpath(f, HTML)): the notice ls-rorder-notice lost its headline (Measured on macOS arm64.), its libRlapack condition or its switch")
    end
    wantfilesE = Set([[f for (f, n) in pagesofE if n in wantls]; joinpath(HTML, "verification.html")])
    hasls == wantfilesE || push!(bad, "ls-rorder notice on the wrong pages: extra $(sort([relpath(f, HTML) for f in setdiff(hasls, wantfilesE)])), missing $(sort([relpath(f, HTML) for f in setdiff(wantfilesE, hasls)]))")
    nls == length(wantfilesE) || push!(bad, "only $nls ls-rorder notices found on the pages (expected $(length(wantfilesE)))")
    # COMPATIBILITY.md and News name what this merge changes by design
    cmE = joinpath(@__DIR__, "..", "COMPATIBILITY.md")
    isfile(cmE) && (c = read(cmE, String); (occursin("runtests_j24_names_digits.jl", c) && occursin("runtests_j24_names_digits_ls17.jl", c) && occursin("prints as -9.24", c)) || push!(bad, "COMPATIBILITY.md: the j24 test whose stored 15-digit inputs print the scale limit as -9.24 and its 17-digit copy are not named"))
    let q = joinpath(HTML, "news.html"); (isfile(q) && occursin("2026-12-19", read(q, String))) || push!(bad, "news.html: the entry of 2026-12-19 is missing"); end
end

# 20 Dec 2026 (merge p100): the files of lanes jl-p100-a (reruns of 20 Dec 2026 on local commit 5fedd0e, R1 for confint ::delta, stale entries) and jl-p100-ruled (owner rulings B1, B2a, B2b, Q10 of 20 Dec 2026),
# and this merge's own removal of the stale noise entry rma/MV_long_two. Every file is pinned by sha256. Checked: each wire file holds exactly its closed list (rules as ruled); every cited evidence file exists and
# is not ignored by .gitignore; every R1 entry's ratio table shows 20 seeds, a ratio of at least 1 and FOUND; every removed case has one row "fail then match" in its table and the result files named in the table's
# sha256 lines still have that sha256; the B1 file names exactly its two older cases and is never printed as a set-aside; the build's wire-set-check.tsv shows no judged pair with an entry that its record does not list
# as unmatched. A missing or unreadable file is one problem line, never a traceback.
let
    PINS_P = ("setaside_wire_p100_removals.json" => "61ee1f8f56848e9fcbe28713fe7bbf3184351542c49d64af5e28a698a8d2f2e5",
              "noise_wire_p100_removals.json" => "f7d9c81c62a239054f8256a5a0cd0b8841c052f67a9e88de8fcd8eef43ad3582",
              "noise_wire_jm_p100_removals.json" => "c6853f5acbc16d54a35dc0acf0b6c76e64f35b4f81b0f5c9cb7942a1690d1c30",
              "setaside_wire_p100_confint.json" => "29a9df99e6b228983f5369c105936d22a2d8d7804939bbb7ad9017ed60097359",
              "setaside_wire_ruled_b2_20dec.json" => "3b35c0c18ef7c6788a4749a3569e0d1eb36414b67cf26fb3b102c9157dc9fd1d",
              "setaside_wire_ruled_cmel_summaryglmm_20dec.json" => "4bbbbf1c126f06428a414b3e1701331b5398f34adc4296d8de54a4cc9544fbbb",
              "setaside_wire_ruled_q10_20dec.json" => "c3f1eb3c13b131eb3900ac15b632a4c567c6e9eae99d5f6d2aa179fd7517d407",
              "comparison_identical_inputs_ruled_b1_20dec.json" => "6bfed08f790b23f104a69a3a728f8a5bc938d0cf2a35eb4858a4e485610072da",
              "records/setaside-evidence-p100/removals/evidence-removed-cases.tsv" => "2894f830eddb10a8ae8f51407c449d6b9766c436c36ca9e07f8779a2d417fe87",
              "records/setaside-evidence-p100/removals-jm/evidence-mv-long-two.tsv" => "b5fb1288773006b49bf9f50c8ae50978bf88423ded83143e269b313595ddb96f",
              "records/setaside-evidence-p100/confint-delta/r1-ratio-table.tsv" => "cd1eb5949b51f6af9900761531f049664e53e018fe22c429a361ed13f7a1fbbd",
              "records/setaside-evidence-ruled-p100/q10-robust-cr3/r1-ratio-table.tsv" => "6690ece53375e029bc9a388bbe454509206f157177050ccb169a8588d8824afb",
              "records/p100/print-token/evidence-print-token-p100-fresh.jl" => "a82510892e9a14a9c405d1fa761053f575a44cfeb6dd0d9b2c006fc2e49578db",
              "evidence_fresh/evidence-jl-sel-identical-inputs-ruled-20dec-fresh.jl" => "9eb89f2879e5b9e3112c0230c9268afb6105fccad56ebb291f6ea6ce18872204",
              "records/ruled-p100/b1-sel-identical-inputs/evidence-jl-sel-identical-inputs-ruled-20dec-fresh.jl" => "9eb89f2879e5b9e3112c0230c9268afb6105fccad56ebb291f6ea6ce18872204",
              "records/ruled-p100/b1-sel-identical-inputs/record-sel-identical-inputs.json" => "b88947cd1a0fe1a210646a87491abdd546fd5aafc37aa92f5792518934f32379",
              "setaside_wire_jm_p100_removals.json" => "f884fb6efe821b163ea3294c8e3ffc30f77bdae80d93e0715ff679f6c071aac9",
              "records/setaside-evidence-p100/removals-jm/evidence-stale-zero-unmatched.tsv" => "97f0b9a1ec58368f140d06441d510911a92263eede2f85a9bd36680852fd8731",
              "setaside_evidence_paths_p100.json" => "9c65cfe77a2df27833f7e656425255280b709785a2c0071eb82d3c557e0ef6b2",
              "records/p100/paths-off/paths-off-lost.tsv" => "a18b3ba7b0c1629baf48825f4cc934c1eb4e3561cf356265bb3fdb25aa38dafb",
              "records/p100/paths-off/paths_off_compare.py" => "e39b80ebbf0add4b2879c5d96d46fd77cfc3ed56d28064cf8825b19caf4c2c7c",
              "records/p100/paths-off/run_off.sh" => "97ad71b105995182d22172e81b2bf2038bd47ce061473077229d7cdeaa0e403a",
              "records/evidence-14dec/jl-glmm-14dec/cmel3/analyse-cmel-elements-script.txt" => "a1f0496dab6078934222ab66aba59b74fc7b168bed7a3f3bfe7d0694f2ad9add",
              "records/evidence-14dec/jl-glmm-14dec/cmel3/julia-elements-v6.json" => "bce117ce8611792c5ab61c25238c3f6b7de6c9acf4886ef0901f7e7b557e11a5",
              "records/evidence-p100/cmel/README.txt" => "2ccfea7034af95499f75c37127a8c1cd74ec3e6beae2569dbc9b2a40dbc4e481",
              "records/evidence-p100/cmel/cmel-tables.txt" => "3202920ecbf28986216e49967fdc759a2c8c43eadd322b627da02a95b4b41397",
              "records/evidence-p100/cmel/julia-cmel.jl" => "678e916ba17027154761da0a33d551183578be9f4b09fc72ee67f7323f3fdb6a",
              "records/evidence-p100/cmel/julia-cmel.tsv" => "cdad1ab547e4c359506fd686676266edef5f12d0d81c842b7c175e0f3a13f8df",
              "records/evidence-p100/cmel/table-script.txt" => "d5ab2ce52a2e45cc3120a7b6f6ea9703162a7b4e66a68ade605e0da492d8f69d",
              "records/setaside-evidence-ruled-p100/q10-robust-cr3/README.txt" => "5aec2a74be5a2c48eb38e37b1c5cabb76316cb0e76e8a6ca34e7166d49c38fda",
              "records/setaside-evidence-ruled-p100/q10-robust-cr3/make_r1_table_script.txt" => "69a4c5b7dadc0a992ad32ada4dcf8279f4660c4e694bff9c79d756a16b447e5b",
              "records/setaside-evidence-ruled-p100/q10-robust-cr3/julia-cr3-seed0.jl" => "33bf4d20088c09dd10e3cb6bf233d9e4642319365367b4011495abb5b890186f",
              "records/p100/paths-off/off-sel/fits/results-jl-fits.json" => "4a72d3dbb64ccc17cb82636ffe01de18b2b15e111217c8c493edda0c8ed999c2",
              "records/p100/paths-off/off-sel/listcoerc/results-jl-w2-listrma-coercion-thin.json" => "1ce08c51b45aa84ee4b5211ffef721d1e2aed91fc121d3b85b31ad9e9825d5f2",
              "records/p100/paths-off/off-sel/mathelp/results-jl-matrix-helpers.json" => "2a6cb0c6aef2d9cb9bfa9bb8a422b9a1bb390b69ad58473d0738f261dcc4fffe",
              "records/p100/paths-off/off-sel/objects/results-jl-w2-summary-sel-matreg-objects.json" => "68bd28589201d892cde5af303028ae2d925bc1d96bb117e8204e4a7b3ef60112",
              "records/p100/paths-off/off-sel/rc4/results-jl-w2-result-classes.json" => "3ba8bea1e514734cac70c4c0d59cd8d616d33f937313a8f5eb2865881bb1a61e",
              "records/p100/paths-off/off-sel/reporter/results-jl-w2-text-formula-utils-r2.json" => "c939e09fa8049a972b2de8ffec33b5df72327c9956eb7b99a181cc01acbdda72",
              "records/p100/paths-off/off-ls/fits/results-jl-fits.json" => "434385d1b33e32ccb91ccadb88bc5ced0a6ce1afd69f7ce9f5e39c7ec80668cd",
              "records/p100/paths-off/off-ls/listcoerc/results-jl-w2-listrma-coercion-thin.json" => "40b0f3092c05c5d4f1659f5364eed0459b83004f20e91c27b5d2d57f6c87aaca",
              "records/p100/paths-off/off-ls/mathelp/results-jl-matrix-helpers.json" => "2ae280f10f269e9da4b7c23da58c2dd4afc7304a7f1eb70dd7581ee1a4ad5fe7",
              "records/p100/paths-off/off-ls/objects/results-jl-w2-summary-sel-matreg-objects.json" => "c78bcedcade196faee4ad13c23ae5cc58cdb20ba5dbec44bfa70e0069ef0cf4e",
              "records/p100/paths-off/off-ls/rc4/results-jl-w2-result-classes.json" => "fa015766036ff952620a058f97989702ece2518f3a735c6f5b4cb932581e6e9d",
              "records/p100/paths-off/off-ls/reporter/results-jl-w2-text-formula-utils-r2.json" => "7d027c22ede44d8cd2915e4209fb47e082c16343f2950566b2d1d81d06f74938",
              "records/p100/rerun/fit-prints/evidence-jl-fit-prints-sel-fresh-r3-fix1.jl" => "3e62eab8feb9670a34749ba2a173235c504bd3c38f65722c58bfe3e60e151110",
              "records/p100/rerun/fit-prints/results-jl-fit-prints-sel.json" => "b81e3c4dda540b81d64f92f2f57610ce992ddb6c3adcbede55138f24bbe05823",
              "records/p100/rerun/fits/aggregate.json" => "481c452c0c1b10416716a05feb3195472ac8b9842891871b14d2a800850173c6",
              "records/p100/rerun/fits/evidence-jl-fits-fresh.jl" => "6749ad4d234b9d09b565979244ed75c65dcb84064680a66e66bad9e7e02422c8",
              "records/p100/rerun/fits/results-jl-fits.json" => "dd67e2558806386fd120ace2beaa86d8edb03245dedb1df0c4ed9bbb49018ae0",
              "records/p100/rerun/l2-objects/evidence-jl-l3-objects-16dec-fresh.jl" => "8f1bb0ab43c79ed3d9bc3fe578f67b213581abbd3abce8b028cf5492858003a5",
              "records/p100/rerun/l2-objects/results-jl-w2-summary-sel-matreg-objects.json" => "155806f36216c94c11da386209c197f3c2d3c38bfeeaaa671a49158cf0b795f1",
              "records/p100/rerun/list-coercion/evidence-jl-w2-listrma-coercion-thin-r3-j21-fresh.jl" => "c0c1c5940e034f3759598d926fea2b1890dc2c036a06f641a64420d27a39f200",
              "records/p100/rerun/list-coercion/results-jl-w2-listrma-coercion-thin.json" => "9498d1b7d74c03049e0f115237e84c9a6cfc2227a8f99a180d5460a6ca2b24fa",
              "records/p100/rerun/matrix-helpers/evidence-jl-matrix-helpers-fresh-r3-fix1.jl" => "80cdad97755be91260cf5dedf32cde10848e280284941b9ad22a547555ef81c0",
              "records/p100/rerun/matrix-helpers/results-jl-matrix-helpers.json" => "7ddbf13972cfd00fda97fe5f6b2fa9f1c4ba76ed2611f22090d8af6d5a613b3b",
              "records/p100/rerun/result-classes/evidence-jl-w2-result-classes-r4-j18-fresh.jl" => "144780bd9e1ddfc7f6b5ed203a6ddc1c1f5ebd9323df989ad34c6b687d5c0dd2",
              "records/p100/rerun/result-classes/results-jl-w2-result-classes.json" => "6bae0d08e2b330858914244b4e02ec9e51d7762a8d18e2c6f5fbce03bcbc4d18",
              "records/p100/rerun/text-formula-utils/evidence-jl-w2-text-formula-utils-r4-12dec-fresh.jl" => "eead237489320aaba02cfd88551848d8611d8f83d7f43fc2649531bd8a7dfb7a",
              "records/p100/rerun/text-formula-utils/results-jl-w2-text-formula-utils-r2.json" => "559edb6b55fd90c80b75e83525a98ab3b4cfd90b24541b2636e4d261576f4243")
    okp = Dict{String,Bool}()
    for (f, hh) in PINS_P
        q = joinpath(PIN_ROOT, f)
        okp[f] = isfile(q) ? (bytes2hex(SHA.sha256(read(q))) == hh || (push!(bad, "pinned file $f changed"); false)) : (push!(bad, "$f is missing"); false)
    end
    readj(f) = try JSON.parsefile(joinpath(PIN_ROOT, f)) catch err; push!(bad, "$f cannot be read: $(first(split(sprint(showerror, err), '\n')))"); nothing end
    function evok(f, ev)
        p = joinpath(PIN_ROOT, string(ev))
        isfile(p) || (push!(bad, "$f: evidence file $ev is missing"); return)
        isdir(joinpath(@__DIR__, "..", ".git")) && success(`git -C $(@__DIR__) check-ignore -q $(joinpath(@__DIR__, string(ev)))`) && push!(bad, "$f cites $ev, which .gitignore ignores (a fresh clone would not have it)")
    end
    # removals
    for (rf, want) in (("setaside_wire_p100_removals.json", 17), ("noise_wire_p100_removals.json", 3), ("setaside_wire_jm_p100_removals.json", 5), ("noise_wire_jm_p100_removals.json", 2))
        get(okp, rf, false) || continue
        (J = readj(rf)) === nothing && continue
        try
            n = 0
            for (name, w) in J["removals"]
                isempty(strip(string(get(w, "reason", "")))) && push!(bad, "$rf: the entry for $name has no reason")
                rows = Set{Tuple{String,String,String}}()
                for ev in w["evidence"]
                    evok(rf, ev); endswith(string(ev), ".tsv") && isfile(joinpath(PIN_ROOT, string(ev))) || continue
                    tab = joinpath(PIN_ROOT, string(ev)); base = occursin("removals-jm", string(ev)) ? joinpath(PIN_ROOT, "records", "p100", "rerun") : joinpath(PIN_ROOT, "records", "p100", "rerun")
                    for line in eachline(tab)
                        m = match(r"^# sha256 ([0-9a-f]{64}) (\S+)$", line)
                        if m !== nothing
                            q = joinpath(base, m[2]); (isfile(q) && bytes2hex(SHA.sha256(read(q))) == m[1]) || push!(bad, "$rf: the result file $(m[2]) named in $(basename(tab)) is missing or does not have its sha256")
                            continue
                        end
                        (startswith(line, "#") || startswith(line, "name\t") || isempty(line)) && continue
                        g = split(line, '\t'); length(g) >= 7 && g[4] == "fail" && g[6] == "match" && push!(rows, (g[1], g[2], g[3]))
                    end
                end
                for (rid, cs) in w["cases"], c in cs
                    n += 1
                    (name, rid, string(c)) in rows || push!(bad, "$rf: no row 'fail then match' for $name / $rid / $c")
                end
            end
            n == want || push!(bad, "$rf: $n removals, $want expected")
        catch err
            push!(bad, "$rf is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
    end
    # additions (closed lists)
    for (af, want, rules) in (("setaside_wire_p100_confint.json", [("confint", "argsweep_confint_fresh", "confint.rma.uni.selmodel::delta")], ("R1",)),
                              ("setaside_wire_ruled_b2_20dec.json", [("Rma", "Rma_fresh", "rma/GL_niel_cmel"), ("Rma", "Rma_fresh", "rma/GL_tzero_cmel"), ("SummaryGlmm", "SummaryGlmm_fresh", "summary/GL_niel_cmel"), ("SummaryGlmm", "SummaryGlmm_fresh", "summary/GL_tzero_cmel")], ("R2",)),
                              ("setaside_wire_ruled_cmel_summaryglmm_20dec.json", [("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/predict"), ("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/print"), ("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/summary"), ("SummaryGlmm", "glmm_methods_fresh", "G_CM.EL/vcov")], ("R2", "R4")),
                              ("setaside_wire_ruled_q10_20dec.json", [("robust", "robust_fresh", "M_assmod/CS/vcov=CR3")], ("R1",)))
        get(okp, af, false) || continue
        (J = readj(af)) === nothing && continue
        try
            ents = [(name, rid, x) for (name, w) in J["additions"] for (rid, xs) in w["cases"] for x in xs]
            (sort([(nn, r, strip(string(x["case"]))) for (nn, r, x) in ents]) == sort(want) && all(e -> string(e[3]["rule"]) in rules, ents)) || push!(bad, "$af does not hold exactly its expected entries under rule(s) $(join(rules, ", "))")
            for (name, rid, x) in ents
                for ev in x["evidence"]; evok(af, ev); end
                x["rule"] == "R1" || continue
                n = 0
                for t in [string(e) for e in x["evidence"] if endswith(string(e), "r1-ratio-table.tsv")], line in (isfile(joinpath(PIN_ROOT, t)) ? eachline(joinpath(PIN_ROOT, t)) : String[])
                    g = split(line, '\t'); (length(g) >= 13 && g[1] == name && g[2] == rid && g[3] == strip(string(x["case"]))) || continue
                    n += 1
                    (length(split(g[12], ';')) == 20 && something(tryparse(Float64, g[9]), 0.0) >= 1.0 && startswith(g[13], "FOUND")) || push!(bad, "$af: the ratio table does not show R1 for $(x["case"]), element $(g[4])")
                end
                n > 0 || push!(bad, "$af: the ratio table has no row for $name / $rid / $(x["case"])")
            end
        catch err
            push!(bad, "$af is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
    end
    # B1: a new comparison, never a set-aside
    bf = "comparison_identical_inputs_ruled_b1_20dec.json"
    if get(okp, bf, false) && (J = readj(bf)) !== nothing
        try
            sort([(sort(String.(r["names"])), r["record"], r["case"]) for r in J["replacements"]]) == sort([(["RmaUniSelmodel", "selmodel"], "selmodel_fresh", "S_negexppow/confint"), (["profile"], "profile_fits_fresh", "S_halfnorm/profile")]) || push!(bad, "$bf does not hold exactly its two older cases")
            for r in J["replacements"], ev in r["evidence"]; evok(bf, ev); end
            any(r -> haskey(r, "rule"), J["replacements"]) && push!(bad, "$bf: an entry carries a set-aside rule")
        catch err
            push!(bad, "$bf is not in the expected form: $(first(split(sprint(showerror, err), '\n')))")
        end
    end
    for f in files
        h = read(f, String)
        (occursin("S_negexppow/confint", h) || occursin("S_halfnorm/profile", h)) && occursin(r"(S_negexppow/confint|S_halfnorm/profile)[^<]{0,200}set aside"i, h) && push!(bad, "$(relpath(f, HTML)): a B1 case is described as set aside")
    end
    # the set comparison of the build
    wf = joinpath(BUILDDIR, "wire-set-check.tsv")
    if !isfile(wf)
        push!(bad, "wire-set-check.tsv is missing from the build folder (gen.jl of merge p100 writes it)")
    else
        for line in Iterators.drop(eachline(wf), 1)
            g = split(line, '\t'); length(g) >= 7 || continue
            g[7] == "judged" && !isempty(g[6]) && push!(bad, "wire-set-check.tsv: $(g[1]) / $(g[2]) has wired case(s) $(g[6]) that the record does not list as unmatched")
            g[7] == "judged" && something(tryparse(Int, g[3]), -1) >= 0 && parse(Int, g[4]) > parse(Int, g[3]) && push!(bad, "wire-set-check.tsv: $(g[1]) / $(g[2]) has more wire entries than unmatched cases")
        end
    end
    # the Mac-only notice of the selection-model path (merge p100): on exactly the pages of SEL names and on verification.html, one paragraph, with its headline, the libRlapack condition and the switch
    wantsel = Set(["Rma", "RmaUniSelmodel", "SummarySelmodel", "as_data_frame", "as_data_frame_list_confint", "profile", "se", "se_rma", "selmodel"])
    pagesofP = Dict{String,String}()
    for line in eachline(joinpath(BUILDDIR, "exports.tsv")); n, q = split(line, '\t'); pagesofP[joinpath(HTML, q)] = n; end
    hassel = Set{String}(); nsel = 0
    for f in files
        h = read(f, String)
        occursin("id=\"sel-rorder-notice\"", h) || continue
        push!(hassel, f)
        ms = collect(eachmatch(r"<p class=\"note\" id=\"sel-rorder-notice\">(.*?)</p>"s, h))
        length(ms) == 1 || (push!(bad, "$(relpath(f, HTML)): the notice sel-rorder-notice is not exactly one paragraph"); continue)
        t = replace(ms[1].captures[1], r"<[^>]*>" => ""); nsel += 1
        (occursin("Platform.", t) && occursin("Measured on macOS arm64.", t) && occursin("libRlapack", t) && occursin("METAFOR_SEL_VECLIB=0 opts out", t)) || push!(bad, "$(relpath(f, HTML)): the notice sel-rorder-notice lost its headline (Measured on macOS arm64.), its libRlapack condition or its switch")
    end
    wantfilesP = Set([[f for (f, n) in pagesofP if n in wantsel]; joinpath(HTML, "verification.html")])
    hassel == wantfilesP || push!(bad, "sel-rorder notice on the wrong pages: extra $(sort([relpath(f, HTML) for f in setdiff(hassel, wantfilesP)])), missing $(sort([relpath(f, HTML) for f in setdiff(wantfilesP, hassel)]))")
    nsel == length(wantfilesP) || push!(bad, "only $nsel sel-rorder notices found on the pages (expected $(length(wantfilesP)))")
end

# 20 Dec 2026 (lane jl-p100-profile2): the record profile_plot_parallel_mv_fresh (59 live-R cases: profile plot output, parallel / ncpus, rma.mv profiles by component) and the
# removal of the note "Not covered: plot output, parallel, the profile of rma.mv beyond one run each." of profile_fits_fresh (NC_SUPERSEDE_20DEC in evidence_fresh.jl). Every file is
# pinned by sha256; the results file must show 59 of 59 cases passing; the build must log the removal. A missing or unreadable file is one problem line, never a traceback.
let
    PINS_PF = ("evidence_fresh/evidence-jl-profile2-20dec-fresh.jl" => "d60f9162c668f70f054bfa37a42618361e4add543e9ee7a9c171bfe2ee8ec07f",
               "records/p100/profile2/evidence-jl-profile2-20dec-fresh.jl" => "d60f9162c668f70f054bfa37a42618361e4add543e9ee7a9c171bfe2ee8ec07f",
               "records/p100/profile2/results-profile2.json" => "2534582fb71f1dd55a7f56fe5050f85a45742ca10dea12eb334f9306ad3f54a1",
               "records/p100/profile2/oracle-profile2.json" => "3e1ccae1e3b95d43d73778cd4f24cf3c0aa98e4c42b3d6f21224728ef821cbf8",
               "records/p100/profile2/results-profile2-before-fixes.json" => "f5c1596149c14afef508ab9878e41b17a956528c22127bab8520a848b8387eb2",
               "records/p100/profile2/SPEC.md" => "fb2693e0d830be815865c834d7d6c8c005e020ad3fce35a4bbba02cdc8b4b18b",
               "records/p100/profile2/REPAIRS.md" => "2d8796ddd7038430259717d166e12cfcec219fb2812daee90d7490826caac1a2",
               "records/p100/profile2/make-profile2.R" => "5da68b25ead04bb1f5f14776b6e1dcd378e596517844e249888bd60faf6954cf",
               "records/p100/profile2/run-profile2.jl" => "76b28e880a217ac5fe887e9f775fbc76f23a737fc67942d3510d82c41c35740c",
               "records/p100/profile2/run-profile2-before-fixes.jl" => "0036eee5f1353ddf84558e807ebc418fae4d41bd4730b18859ecc7602b1aab90",
               "records/p100/profile2/run-profile2-output.txt" => "6d6b5984ac3c1d8b69c2589ed8b72f35d5a2731b3a4628e464b735bbe992309e",
               "records/p100/profile2/trace-lib.R" => "88ccf6811af3aee8cb25a76fb0fdd8d78dee7cee039de82ddcc7d98db9d440a4",
               "records/p100/profile2/compare-trace.jl" => "278f2eb5b1d7ef27b227eb55279153a4bb18686144b71e578be3b6969abbc6ce")
    okpf = true
    for (f, hh) in PINS_PF
        q = joinpath(PIN_ROOT, f)
        isfile(q) || (push!(bad, "$f is missing"); okpf = false; continue)
        bytes2hex(SHA.sha256(read(q))) == hh || (push!(bad, "pinned file $f changed"); okpf = false)
    end
    if okpf
        try
            J = JSON.parsefile(joinpath(PIN_ROOT, "records/p100/profile2/results-profile2.json"))
            (length(J["cases"]) == 59 && all(c -> c["pass"] === true, values(J["cases"]))) || push!(bad, "records/p100/profile2/results-profile2.json: not 59 of 59 cases passing")
        catch err
            push!(bad, "records/p100/profile2/results-profile2.json cannot be read: $(first(split(sprint(showerror, err), '\n')))")
        end
    end
    fw = joinpath(BUILDDIR, "fresh-wiring.txt")
    isfile(fw) && (any(l -> startswith(l, "note of profile_fits_fresh superseded on 20 Dec by profile_plot_parallel_mv_fresh"), eachline(fw)) ||
                   push!(bad, "fresh-wiring.txt: the note of profile_fits_fresh was not superseded by profile_plot_parallel_mv_fresh"))
end

# 20 Dec 2026 (lane jl-p100-profile2): the record profile_ls_identical_inputs_fresh (the 5 profile.rma.ls cases of the argument sweep with identical 17-digit inputs) and the
# supersede of the 8 profile.rma.ls rows of argsweep_profile_fresh (NC_SUPERSEDE_20DEC_ROWS in evidence_fresh.jl). Every file is pinned by sha256; the results must show 5 of 5
# cases matching; the build must log the supersede. A missing or unreadable file is one problem line, never a traceback.
let
    PINS_LS = ("evidence_fresh/evidence-jl-profile-ls-exact17-20dec-fresh.jl" => "c6a9053f5e3cf817139840260ae6cc9580bc1d5b4c943010dac1c360a5a7b761",
               "records/p100/profile-ls-exact17/SPEC.md" => "30008d08e05c65e9346fd13bc84751d5b0ad5215527df3bfc0c156cd38bf1f85",
               "records/p100/profile-ls-exact17/compare-profile.py" => "62175d4563bf99e2d82615406dc0b1d97d10af561cc54ee3af24d0744d97731a",
               "records/p100/profile-ls-exact17/compare.txt" => "faa90612cee1e6dfed234140df676cbfdad355d4fdfbf4215a13c5e1dc26374b",
               "records/p100/profile-ls-exact17/data-jl-argsweep-exact17.json" => "97079168521f913f3712361b97ad1ae8129f10dfa59b350c38e9eb032c9d9241",
               "records/p100/profile-ls-exact17/evidence-jl-profile-ls-exact17-20dec-fresh.jl" => "c6a9053f5e3cf817139840260ae6cc9580bc1d5b4c943010dac1c360a5a7b761",
               "records/p100/profile-ls-exact17/exact-inputs.R" => "faf0c4d9c983dec63a9ef41bb540be51efea28c0269d6afedb7c5a035e15551f",
               "records/p100/profile-ls-exact17/exact-inputs.tsv" => "c71790ad4dafd5d64ea719b21b8f688c11535bc4ac8660857b00c39229aa0d2d",
               "records/p100/profile-ls-exact17/oracle-profile-ls.json" => "d8a6d8a19c40f9608fb4fa1b331f604782078a45027286b870566ac1eb9cb6ca",
               "records/p100/profile-ls-exact17/per-function-counts.tsv" => "e4c44d54096c9e971ee9b6119e067dac548cac5142512cfacaa417b23b61d59a",
               "records/p100/profile-ls-exact17/port-jl-argsweep.json" => "7ef0e48855e6eb99fd338703601d7b9191cd8d7326eaf52f4cdae7e99d18df01",
               "records/p100/profile-ls-exact17/results-jl-argsweep.json" => "08b0fc7163ac73ef4150d6d5f0a4a1343bafae2ca7abbbc557bf9def4873e939",
               "records/p100/profile-ls-exact17/rows-jl-argsweep.tsv" => "d615b3a6fed78695215d8d4ce9245a337e475b943c8245fcde72cb467d712a56",
               "records/p100/profile-ls-exact17/run-port.txt" => "0377922ee38b90c12a292aa0940102fe7f1af8f58eb941d54314dca6d02ce191",
               "records/p100/profile-ls-exact17/run-profile-ls17.jl" => "2e8c8f66cf3f80486e359404f8e8ef6a07495dcfb39d773b3105c05d359c5a60",
               "records/p100/profile-ls-exact17/spec-jl-argsweep.json" => "3e3803f0c862f9c4f0495463b70958a71e0f8482caf09bdbfada6d311357522b",
               "records/p100/profile-ls-exact17/spec-profile.json" => "f6175cb93529797241a5b3b56cee390bc1f87029b8947bab8a2f9ec2d4a1e498")
    okls = true
    for (f, hh) in PINS_LS
        q = joinpath(PIN_ROOT, f)
        isfile(q) || (push!(bad, "$f is missing"); okls = false; continue)
        bytes2hex(SHA.sha256(read(q))) == hh || (push!(bad, "pinned file $f changed"); okls = false)
    end
    if okls
        try
            J = JSON.parsefile(joinpath(PIN_ROOT, "records/p100/profile-ls-exact17/results-jl-argsweep.json"))
            (length(J["cases"]) == 5 && all(c -> c["verdict"] == "match", values(J["cases"]))) || push!(bad, "records/p100/profile-ls-exact17/results-jl-argsweep.json: not 5 of 5 cases matching")
        catch err
            push!(bad, "records/p100/profile-ls-exact17/results-jl-argsweep.json cannot be read: $(first(split(sprint(showerror, err), '\n')))")
        end
    end
    fw = joinpath(BUILDDIR, "fresh-wiring.txt")
    isfile(fw) && (any(l -> startswith(l, "rows of argsweep_profile_fresh superseded on 20 Dec by profile_ls_identical_inputs_fresh"), eachline(fw)) ||
                   push!(bad, "fresh-wiring.txt: the 8 profile.rma.ls rows of argsweep_profile_fresh were not superseded"))
end

if isempty(bad)
    println("LINK CHECK PASSED")
else
    foreach(println, first(bad, parse(Int, get(ENV, "CHECK_SHOW", "50")))); println(length(bad), " problem(s)"); exit(1)
end
