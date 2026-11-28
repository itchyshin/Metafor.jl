# SPDX-License-Identifier: GPL-2.0-or-later
# Two extra pages built only from data files: "Base functions" (base-functions.json) and
# "Compared with R" (comparison/*.json). Called once from gen.jl:
#   extra_pages!(write_page!, NAMEMAP, SECTIONS, exports, fname)
# Status words are copied from the data; nothing here changes a number.
using JSON

const _XP_ROOT = @__DIR__

_xe(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
_xslug(s) = replace(lowercase(string(s)), r"[^a-z0-9]+" => "-")

# plain wording for data text (the word "port", file paths and internal names stay off the page)
const _XP_RULES = [
    r"\bPort of " => "Julia translation of ",
    r"\bHand port of\b" => "Hand-written Julia translation of",
    r"custom port of" => "custom Julia translation of",
    r"hand port of" => "hand-written Julia translation of",
    r"\(hand port\)" => "(hand-written Julia translation)",
    r"in the port\b" => "in metafor for Julia",
    r"\bport converts" => "metafor for Julia converts",
    r"in src/port\." => "in the source folder.",
    r"\bsrc/port\b" => "the source folder",
    r"NotImplementedInPort" => "NotImplementedInPort",
    r"\bthe port\b" => "metafor for Julia",
    r"\bport\b" => "metafor for Julia",
    r"[\w/]+\.jl:\d+" => "the package source",
    r"\bSame value; " => "Meant to give the same value (not compared with R here); ",
    r"\bSame semantics\." => "Meant to behave the same way (not compared with R here).",
    r"\bAs above; " => "Same remark as the row above; ",
]
function _xp(s)
    s = string(s)
    for (a, b) in _XP_RULES; s = replace(s, a => b); end
    s
end

# Julia names an entry's native_name refers to: the first word, plus any "also a, b" list
function _xp_natives(native::AbstractString)
    cands = String[string(first(split(native, r"[ (]")))]
    mm = match(r"also ([^)]*)\)", native)
    mm === nothing || append!(cands, strip.(split(mm.captures[1], ",")))
    filter!(!isempty, cands)
    cands
end
# Label of one recorded entry, from its wording, under the same policy as the evidence groups (gen.jl):
# "Measured" needs a tolerance and an "N of M" count with N <= M and no gaps; otherwise it is weaker.
function _xp_text_kind(m::AbstractString)
    t = lowercase(strip(m))
    startswith(t, "not verified") && return :none
    occursin("not reconciled", t) && return :unrec
    startswith(t, "recorded as matching") && return :recorded
    startswith(t, "measured with gaps") && return :gaps
    if startswith(t, "measured")
        mc = match(r"(\d+) of (\d+)", t)
        tol = occursin(_XP_TOL, t) && mc !== nothing && parse(Int, mc[1]) <= parse(Int, mc[2])
        gap = occursin(r"\bgaps?\b|not implemented|unmatched", replace(t, r"no gaps (?:reported|recorded)" => ""))
        return !tol ? :recorded : gap ? :gaps : :measured
    end
    :none
end
# the one label of a Compared with R entry: the label of the Julia name(s) it describes (gen.jl KIND), else its own wording
function _xp_entry_kind(text, native, kinds)
    ks = native === nothing ? Symbol[] : Symbol[kinds[c] for c in _xp_natives(string(native)) if haskey(kinds, c)]
    isempty(ks) || return ks[argmin([KIND_RANK[k] for k in ks])]
    k = _xp_text_kind(string(text))
    KIND_RANK[k] > KIND_RANK[:scope] && return :scope   # no callable function of this name: a recorded match is for helpers
    k
end

# ------------------------------------------------------------ base functions
const _XP_THEMES = [
    ("Distributions", r"^(qnorm|pnorm|dnorm|qt|pt|pchisq|qchisq|pf|dbinom|lgamma|choose|qlogis|exp, log)"),
    ("Optimisation and root finding", r"^(uniroot|optim|optimHess|optimize|integrate)"),
    ("Linear algebra", r"^(chol2inv|solve|eigen|qr, svd)"),
    ("Vectors and summaries", r"^(median|diff|is\.na|order)"),
    ("Random numbers and smoothing", r"^(set\.seed|density)"),
]
function _xp_theme(r)
    for (t, re) in _XP_THEMES; occursin(re, r) && return t; end
    "Other"
end

function base_functions_body()
    rows = JSON.parsefile(joinpath(_XP_ROOT, "base-functions.json"))
    order = [t for (t, _) in _XP_THEMES]
    io = IOBuffer()
    println(io, "<h1>Base functions</h1>")
    println(io, "<p class=\"lead\">R's metafor leans on R's own built-in functions (for normal and t probabilities, optimisers, matrix algebra and random numbers). Julia has its own versions of most of these, and where a Julia function does the same job, metafor for Julia calls it directly instead of re-writing R's code. Where no equivalent exists, or where the numbers had to match R's exactly, the R routine was translated into Julia instead.</p>")
    println(io, "<p>This page lists, for each R function, the Julia function the code uses and what is different. Three kinds of difference come up again and again:</p>")
    println(io, "<ul><li><strong>Missing values.</strong> R writes a missing number as <code>NA</code>. Julia uses <code>missing</code> for a missing value and <code>NaN</code> for an undefined number, and these are not the same thing; the code converts between them where it matters.</li>",
        "<li><strong>Index start.</strong> Both R and Julia count from 1, so no index shift is needed.</li>",
        "<li><strong>Random numbers.</strong> Julia's own generators give different draws than R's for the same seed. The records show that metafor for Julia carries its own copy of R's Mersenne Twister generator, and that it is used for <code>permutest</code> (\"random draws use R's own generator\"). The records do not show it used anywhere else: the qqnorm envelope and the random subsets of gosh need R's random draws and are not implemented, and no other function here is recorded as using random numbers.</li></ul>")
    println(io, "<p><strong>Not compared with R.</strong> No row on this page claims that the step-by-step values (iterates) of <code>uniroot</code>, <code>optimize</code> or <code>optim</code> were compared with R's: the optimiser and root-finder rows say only that the Julia code is a translation of R's routine. Their step-by-step agreement with R is not compared. Only the final results of the models that use them are compared with R (see Verification).</p>")
    println(io, "<p>Rows marked <strong>not confirmed yet</strong> are ones where no matching Julia function has been found in the code. No claim is made for them.</p>")
    toc = String[]
    for t in vcat(order, ["Other"])
        any(r -> _xp_theme(r["r"]) == t, rows) || continue
        push!(toc, "<li><a href=\"#base-$(_xslug(t))\">$(_xe(t))</a></li>")
    end
    println(io, "<ul class=\"toc-list\">", join(toc, "\n"), "</ul>")
    for t in vcat(order, ["Other"])
        sub = [r for r in rows if _xp_theme(r["r"]) == t]
        isempty(sub) && continue
        println(io, "<h2 id=\"base-$(_xslug(t))\">$(_xe(t))</h2>")
        println(io, "<table class=\"ref\"><thead><tr><th>R base function</th><th>Julia function the code uses</th><th>What differs</th></tr></thead><tbody>")
        for r in sub
            unconf = get(r, "status", "") != "confirmed"
            jl = isempty(strip(r["julia"])) ? "<em>not confirmed yet</em>" : "<code>$(_xe(_xp(r["julia"])))</code>"
            note = _xe(_xp(r["note"]))
            unconf && (note = "<strong>Not confirmed yet.</strong> " * note)
            println(io, "<tr><td><code>$(_xe(r["r"]))</code></td><td>$jl</td><td>$note</td></tr>")
        end
        println(io, "</tbody></table>")
    end
    String(take!(io))
end

# ------------------------------------------------------------ comparison with R

# Cautions added to the recorded entries when the page is built (wording only; no recorded number is changed).
const _XP_TOL = r"(relative tolerance|\brtol\b|at 1e-\d+|within 1e-\d+|1e-\d+\))"
_xp_ev(id) = EVIDENCE[findfirst(e -> e.id == id, EVIDENCE)]
_xp_conflict(id) = " " * NOT_RECONCILED * " " * count_conflict(_xp_ev(id))
const _XP_ADD = Dict(
    "escalc" => () -> _xp_conflict("escalc"),
    "hatvalues.rma.mv" => () -> " Caution: the records disagree. The influence-family record lists rma.mv among its cases, while the Limitations page says hatvalues for rma.mv is missing. A match with R for rma.mv is not established.",
    "ranef" => () -> " Caution for rma.mv: the Limitations page says ranef for rma.mv is missing, so a match with R for rma.mv is not established.",
    "fitstats" => () -> " Caution: logLik and AIC from this function were compared with R in one worked example only (Examples: pooling the BCG trials), not in the recorded test reports.",
    "plot.profile.rma" => () -> " Caution: only the plot's data and shapes were compared with R ($(_xp_ev("plot_profile").rcases) cases). The profile computation behind the plot is recorded separately under the profile rows ($(_xp_ev("profile").julia)), but the record does not say that these are the cases used for the plot, so the profile computation for this plot is not separately verified.",
    "rma.glmm" => () -> _xp_conflict("glmm") * " Gap sizes are relative differences written as fractions: 0.73 means 73%, and 35 means 3500%.",
)
const _XP_INFL = Set(["leave1out", "hatvalues", "rstandard", "rstudent", "influence", "cooks_distance", "dfbetas"])
function _xp_fix(e)
    m = string(e["match_with_R"])
    if startswith(m, "measured within tolerance")
        if occursin(_XP_TOL, m) && !occursin("lead re-ran only 2 aggregate", m)
            # tolerance is recorded in the entry itself: keep
        else
            m = replace(m, "measured within tolerance" => "recorded as matching R; tolerance not recorded"; count = 1)
            occursin("lead re-ran only 2 aggregate", m) && (m *= " Caution: no tolerance and no per-case pass count are recorded, only the word 'all'.")
        end
    end
    if occursin("1120 R cases", m) || occursin("1120 R reference cases", m)
        m *= _xp_conflict("helpers")
    end
    if occursin("978 of 978", m) || occursin("978 pass", m) || occursin("978 R reference cases", m)
        # the Verification page records no tolerance for this group, so a tolerance stated only here is not used
        m = replace(m, "measured within tolerance" => "recorded as matching R"; count = 1)
        m = replace(m, r" at relative tolerance 1e-\d+" => "")
        m *= _xp_conflict("reshape") * " No tolerance is recorded for this group on the Verification page."
    end
    if haskey(_XP_ADD, e["r_name"])
        m *= _XP_ADD[e["r_name"]]()
    end
    if occursin("446 of 446", m)
        nn = e["native_name"]
        m *= nn in _XP_INFL ?
            " Caution: the influence-group match was measured through a newer set of functions that is not exported. The exported function of this name is the earlier version, which that match does not cover (see Limitations)." * (nn == "leave1out" ? " Apart from that, the only comparison with R of the exported leave1out is the worked BCG example on the Examples page; that is one example, not a test group." : " No test group measures the exported function of this name against R.") :
            " Caution: the influence-group match was measured through a separate module that is not exported, and the record does not say that the exported function of this name is the code that was tested. Part of it was counted at a looser tolerance (see the Verification page)."
    end
    m = replace(m, "Plot half only: the profile computation itself is measured under the profile rows." => "Plot half only.")
    m = replace(m, "UM.RS se 0.4 to 3.7%" => "UM.RS se 0.4 to 3.7% relative difference")
    e = copy(e); e["match_with_R"] = m
    e
end
function _xp_load_comparison()
    out = Any[]
    for f in sort(filter(x -> endswith(x, ".json"), readdir(joinpath(_XP_ROOT, "comparison"); join = true)))
        append!(out, [_xp_fix(e) for e in JSON.parsefile(f)])
    end
    out
end

function compared_body(NAMEMAP, SECTIONS, exports, fname, kinds)
    entries = _xp_load_comparison()
    titles = [s[1] for s in SECTIONS]
    byr = Dict{String,String}()
    for (_, v) in NAMEMAP, r in v["r_names"]
        haskey(byr, r) || (byr[r] = string(v["section"]))
    end
    page_of = Dict(e.name => fname(e.name, e.istype) for e in exports)
    OTHER = "Not placed in a reference section yet"
    function sec(e)
        nn = e["native_name"]
        if nn !== nothing && haskey(NAMEMAP, nn) && NAMEMAP[nn]["section"] !== nothing
            return string(NAMEMAP[nn]["section"])
        end
        haskey(byr, e["r_name"]) && return byr[e["r_name"]]
        s = get(e, "section", nothing)
        s isa Integer && 1 <= s <= length(titles) && return titles[s]
        return OTHER
    end
    groups = Dict{String,Vector{Any}}()
    for e in entries; push!(get!(groups, sec(e), Any[]), e); end
    io = IOBuffer()
    println(io, "<h1>Compared with R</h1>")
    println(io, "<p class=\"lead\">For each R function: what it is called here, which arguments were renamed, how the results differ, and what was actually compared with R.</p>")
    println(io, "<p>The <strong>status</strong> says what has been measured. It is worked out by one rule that is also used on the <a href=\"reference/index.html\">Reference</a> and <a href=\"verification.html\">Verification</a> pages, so one function has one label everywhere. A label is the weaker of what the group record supports and what this page's own wording supports.</p>")
    println(io, "<ul>", join(["<li><strong>$(STATUS_LABEL[k])</strong>: $d</li>" for (k, d) in (
        (:measured, "the record has a tolerance, an R case count at or above the matched count, and no listed gaps."),
        (:recorded, "the record says every case matched R, but it gives no tolerance or no usable case count, and lists no gaps."),
        (:gaps, "the record has a count, but some cases did not match, or it lists gaps, or a caution names a feature that is not available in Julia yet. The gaps can be unmatched cases or missing features."),
        (:unrec, "$(NOT_RECONCILED)"),
        (:scope, "the group was compared, but the record is not shown to describe this function's own code, or this function's own cases are NOT VERIFIED."),
        (:loose, "the function is named in a tested group, but the record gives no figures of its own."),
        (:none, "no comparison with R is recorded for this function."))], ""), "</ul>")
    println(io, "<p>Order from strongest to weakest: the list above, top to bottom. Where two records speak about one function, the lower one in the list is shown.</p>")
    let ev = _xp_ev("methods"), (c, p) = ev_counts(_xp_ev("methods"))
        println(io, "<p>Counts such as \"$p matched of $c R cases\" (the figures of one group on the Verification page) are the number of R test cases where Julia matched R, and they are usually for a whole group of functions, not for the one function in the row. A tolerance such as <code>1e-10</code> is the largest relative difference allowed (0.0000000001 of the value). Relative and absolute differences are different units; the entries say which one is meant.</p>")
    end
    allsecs = vcat(titles, [OTHER])
    toc = String[]
    for t in allsecs
        haskey(groups, t) || continue
        push!(toc, "<li><a href=\"#cmp-$(_xslug(t))\">$(_xe(t))</a> ($(length(groups[t])))</li>")
    end
    println(io, "<h2>Sections</h2><ul class=\"toc-list\">", join(toc, "\n"), "</ul>")
    println(io, "<h2>All R functions</h2><p>One link per function, in alphabetical order.</p><p class=\"anchor-list\">")
    anchors = String[]
    for t in allsecs, e in get(groups, t, Any[])
        push!(anchors, "<a href=\"#cmp-fn-$(_xslug(e["r_name"]))\"><code>$(_xe(e["r_name"]))</code></a>")
    end
    println(io, join(sort(unique(anchors)), " · "), "</p>")
    seen = Set{String}()
    for t in allsecs
        haskey(groups, t) || continue
        println(io, "<h2 id=\"cmp-$(_xslug(t))\">$(_xe(t))</h2>")
        for e in sort(groups[t]; by = x -> x["r_name"])
            rn = e["r_name"]; nn = e["native_name"]
            id = "cmp-fn-$(_xslug(rn))"
            id in seen && (id *= "-2"); push!(seen, id)
            kind = _xp_entry_kind(e["match_with_R"], nn, kinds); label = STATUS_LABEL[kind]
            nname = nn === nothing ? "<em>no function of this name here</em>" :
                    haskey(page_of, nn) ? "<a href=\"reference/$(page_of[nn])\"><code>$(_xe(nn))</code></a>" : "<code>$(_xe(nn))</code>"
            println(io, "<div class=\"cmp-entry\" id=\"$id\" data-native=\"$(_xe(something(nn, "")))\">")
            println(io, "<h3><code>$(_xe(rn))</code></h3>")
            println(io, "<table class=\"ref\"><tbody>")
            println(io, "<tr><th>R name</th><td><code>$(_xe(rn))</code></td></tr>")
            println(io, "<tr><th>Name here</th><td>$nname</td></tr>")
            ren = e["argument_renames"]
            println(io, "<tr><th>Argument renames</th><td>", isempty(ren) ? "none recorded" :
                join(["<code>$(_xe(a[1]))</code> becomes <code>$(_xe(a[2]))</code>" for a in ren], "; "), "</td></tr>")
            println(io, "<tr><th>How results differ</th><td>$(_xe(_xp(e["returns_difference"])))</td></tr>")
            bd = e["behaviour_differences"]
            println(io, "<tr><th>Behaviour differences</th><td>", isempty(bd) ? "none recorded" :
                "<ul>" * join(["<li>$(_xe(_xp(b)))</li>" for b in bd], "") * "</ul>", "</td></tr>")
            println(io, "<tr><th>Status</th><td><strong class=\"cmp-status\">$label</strong>", kind == _xp_text_kind(string(e["match_with_R"])) ? "" : " <span class=\"small\">(This is the label the function has on every page. It is weaker than the record's own wording below, which is quoted as recorded.)</span>", "<br>Record: $(_xe(_xp(e["match_with_R"])))</td></tr>")
            println(io, "</tbody></table></div>")
        end
    end
    String(take!(io))
end

function extra_pages!(write_page!, NAMEMAP, SECTIONS, exports, fname; kinds = Dict{String,Symbol}())
    write_page!("base-functions.html", "Base functions", base_functions_body())
    write_page!("compared-with-r.html", "Compared with R", compared_body(NAMEMAP, SECTIONS, exports, fname, kinds))
end
