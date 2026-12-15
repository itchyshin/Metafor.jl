# SPDX-License-Identifier: GPL-2.0-only
# Two extra pages built only from data files: "Base functions" (base-functions.json) and
# "Compared with R" (comparison/*.json). Called once from gen.jl:
#   extra_pages!(write_page!, NAMEMAP, SECTIONS, exports, fname)
# Record text is quoted from the data; status labels are derived from it by the one rule in gen.jl. Nothing here changes a number.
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
    r"\s*\((?:the )?[\w/]+\.jl:\d+(?:, [\w/]+\.jl:\d+)*(?: pattern)?\)" => "",
    r"NaN guarded in [\w/]+\.jl:\d+" => "NaN guarded by the package code",
    r"([Aa])lso [\w/]+\.jl:\d+" => s"\1lso used elsewhere in the package",
    r"; see [\w/]+\.jl:\d+ which only supports BFGS" => "; the selection-model code only supports BFGS",
    r"second variant at [\w/]+\.jl:\d+" => "a second variant is used in the transformation functions",
    r"(\. )[\w/]+\.jl:\d+ (guards|switches|only uses)" => s"\1The package \2",
    r"(?<![\w/\"])[\w/]+\.jl:\d+ (guards|switches|only uses)" => s"the package \1",
    r"[\w/]+\.jl:\d+" => "the package source",
    r"the package source(?:, the package source)+" => "the package source",
    r"\bSame value; " => "Meant to give the same value (not compared with R here); ",
    r"\bSame semantics\." => "Meant to behave the same way (not compared with R here).",
    r"\bPorted directly\b" => "Translated directly", r"\bported directly\b" => "translated directly", r"\b[Pp]orted\b" => "translated",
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
    # the record says this name has no figures of its own
    (occursin(r"this (?:function|method) is (?:not itemised|a group member that is not itemised)", t) || startswith(t, "measured with gaps (group member, not itemised)")) && return :loose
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
# The record's own opening status words ("measured with gaps:", "not verified (...)") are an older wording, not a label of
# this site. They are dropped on display, so that an entry shows one label only: the one from the rule. The wording is still
# read by _xp_text_kind above, and can only make the label more cautious.
const _XP_RECORD_PREFIX = [
    r"^not verified as a generic\b"i => "No comparison with R is recorded as a generic",
    r"^not verified\b\s*:?\s*"i => "No comparison with R is recorded for this entry. ",
    r"^measured with gaps\b\s*:?\s*"i => "",
    r"^recorded as matching R(?:; tolerance not recorded)?\s*:?\s*"i => "",
    r"^measured within tolerance\b\s*:?\s*"i => "",
    r"^measured\b\s*:?\s*"i => "",
]
function _xp_record_display(m)
    s = strip(string(m))
    for (re, rp) in _XP_RECORD_PREFIX
        if occursin(re, s); s = replace(s, re => rp; count = 1); break; end
    end
    s = strip(s)
    isempty(s) && return "No further details are recorded."
    uppercase(s[1:1]) * s[nextind(s, 1):end]
end
# the one label of a Compared with R entry: the label of the Julia name(s) it describes (gen.jl KIND), else its own wording
function _xp_entry_kind(text, native, kinds)
    ks = native === nothing ? Symbol[] : Symbol[kinds[c] for c in _xp_natives(string(native)) if haskey(kinds, c)]
    isempty(ks) || return ks[argmin([KIND_RANK[k] for k in ks])]
    k = _xp_text_kind(string(text))
    KIND_RANK[k] > KIND_RANK[:scope] && return :scope   # no callable function of this name: a recorded match is for helpers
    k
end

# the label shown for an entry: the label of its most cautious Julia name (with that name's counts), else from its wording
function _xp_entry_label(text, native, kinds)
    cs = native === nothing ? String[] : String[c for c in _xp_natives(string(native)) if haskey(kinds, c)]
    isempty(cs) && return STATUS_LABEL[_xp_entry_kind(text, native, kinds)]
    glabel(cs[argmin([KIND_RANK[kinds[c]] for c in cs])])
end
# exported functions that R's help pages (rd/*.json) or the name map tie to an R name; used when an entry was written
# before its Julia function existed, so that the entry links the function instead of saying there is none
function _xp_rd_natives(rn)
    spec = sort(String[n for n in EXPORT_NAMES if (r = nmget(n, "primary_r")) !== nothing && string(r) == rn])
    isempty(spec) || return spec
    sort(String[n for (n, fs) in RD_OF if n in EXPORT_NAMES && any(f -> rn in clean_rnames(f[2]), fs)])
end
function _xp_effective!(e, page_of)
    nn = e["native_name"]
    ok = nn !== nothing && any(c -> haskey(page_of, c), _xp_natives(string(nn)))
    up = ok ? String[] : _xp_rd_natives(string(e["r_name"]))
    e["_new_natives"] = up
    e["_native"] = isempty(up) ? nn : (length(up) == 1 ? up[1] : up[1] * " (also " * join(up[2:end], ", ") * ")")
    e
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
    println(io, "<p class=\"check-badge\">This is a developer page. It is about R's built-in functions and how Julia's versions differ, so it names R throughout. It is not part of the learning path and is listed with the <a href=\"r-check/index.html#aboutr\">R checks</a>.</p>")
    println(io, "<p class=\"lead\">R's metafor leans on R's own built-in functions (for normal and t probabilities, optimisers, matrix algebra and random numbers). Julia has its own versions of most of these, and where a Julia function does the same job, metafor for Julia calls it directly instead of re-writing R's code. Where no equivalent exists, or where the numbers had to match R's exactly, the R routine was translated into Julia instead.</p>")
    println(io, "<p>This page lists, for each R function, the Julia function the code uses and what is different. Three kinds of difference come up again and again:</p>")
    println(io, "<ul><li><strong>Missing values.</strong> R writes a missing number as <code>NA</code>. Julia uses <code>missing</code> for a missing value and <code>NaN</code> for an undefined number, and these are not the same thing; the code converts between them where it matters.</li>",
        "<li><strong>Index start.</strong> Both R and Julia count from 1, so no index shift is needed.</li>",
        "<li><strong>Random numbers.</strong> Julia's own generators give different draws than R's for the same seed. The records show that metafor for Julia carries its own copy of R's Mersenne Twister generator, and that it is used for <code>permutest</code> (\"random draws use R's own generator\"). The records do not show it used anywhere else: the qqnorm envelope and the random subsets of gosh need R's random draws and are not implemented, and no other function here is recorded as using random numbers.</li></ul>")
    println(io, "<p><strong>Not compared with R.</strong> No row on this page claims that the step-by-step values (iterates) of <code>uniroot</code>, <code>optimize</code> or <code>optim</code> were compared with R's: the optimiser and root-finder rows say only that the Julia code is a translation of R's routine. Their step-by-step agreement with R is not compared. Only the final results of the models that use them are compared with R (see Verification).</p>")
    println(io, "<p><strong>Nelder-Mead.</strong> The <code>optim(method='Nelder-Mead')</code> row below is the Julia translation of R's general Nelder-Mead routine, which <code>rma_mv</code> can use (see Compared with R). The older selmodel record said that the Nelder-Mead choice was not implemented for selection models; it is available since (see Limitations). The row below is the general routine, which rma_mv can use; selmodel has its own Nelder-Mead option.</p>")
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
            haskey(_XP_NOTE_FIX, r["r"]) && (note = _xe(_XP_NOTE_FIX[r["r"]]))
            println(io, "<tr><td><code>$(_xe(r["r"]))</code></td><td>$jl</td><td>$note</td></tr>")
        end
        println(io, "</tbody></table>")
    end
    String(take!(io))
end

# ------------------------------------------------------------ comparison with R

# Cautions added to the recorded entries when the page is built (wording only; no recorded number is changed).
# only a stated tolerance counts; a bare "at 1e-10" or "(1e-10)" does not say whether it is a tolerance or the largest difference found
const _XP_TOL = r"(relative tolerance|\brtol\b|within \d(?:\.\d+)?e-\d+)"
_xp_ev(id) = evrec(id)
# the count-conflict sentence of the group that holds the name now (a fresh record is judged by its own counts, so it usually has none)
function _xp_conflict_of(name)
    i = findfirst(e -> name in e.names || name in e.loose, EVIDENCE)
    (i === nothing || isempty(count_conflict(EVIDENCE[i]))) && return ""
    " " * NOT_RECONCILED * " " * count_conflict(EVIDENCE[i])
end
# the same for an old record that is still on the site (it holds names the fresh run did not cover); an entry about other names gets nothing
function _xp_conflict(id, natives = String[])
    i = findfirst(e -> e.id == id, EVIDENCE)
    i === nothing && return ""
    ev = EVIDENCE[i]
    (!isempty(natives) && !any(n -> n in ev.names || n in ev.loose, natives)) && return ""
    isempty(count_conflict(ev)) ? "" : " " * NOT_RECONCILED * " " * count_conflict(ev)
end
const _XP_ADD = Dict(
    "escalc" => () -> _xp_conflict_of("escalc"),
    "hatvalues.rma.mv" => () -> " Note: older records disagreed about rma.mv here (one listed it among its cases, another as not done). The 1 December ledger lists hatvalues for rma.mv as Done; the one note is that reestimate=TRUE needs a looser tolerance (rtol 1e-4, gap 2.7e-5) because R's nlminb and the translation round differently.",
    "ranef" => () -> " For rma.mv fits the 1 December ledger records a second-person check on 7 fresh fits (R argument, two-term models, GEN, GDIAG, spatial, gcd) that equals R to 4.8e-7 or better; for GEN fits the layout differs from R's list of data frames. It is not available for fits without a recorded call.",
    "fitstats" => () -> " Caution: " * fitstats_story("fitstats"),
    "plot.profile.rma" => () -> " Caution: only the plot's data and shapes were compared with R ($(_xp_ev("plot_profile").rcases) cases). The profile computation behind the plot is recorded separately under the profile rows ($(_xp_ev("profile").julia)), but the record does not say that these are the cases used for the plot, so the profile computation for this plot is not separately verified.",
    "rma.glmm" => () -> (let c = _xp_conflict_of("rma_glmm"); isempty(c) ? "" : c * " The gaps above are given in percent. A second record of the same cases, with gap sizes written as fractions of R's value, is on the three-way comparison page (section 9)." end),
)
# the group under which this site lists an exported influence name (its label comes from there)
function _xp_home_group(nn)
    i = findfirst(e -> e.id != "influence_family" && (nn in e.names || nn in e.loose), EVIDENCE)
    i === nothing && return ""
    " On this site the exported $(nn) is listed under the group '$(EVIDENCE[i].title)' (Verification page)" * (nn in EVIDENCE[i].loose ? ", as a member without figures of its own" : "") * "; its label comes from there, not from the influence-family group named in this record."
end
const _XP_NOTE_FIX = Dict(
    "qnorm(p, lower.tail=FALSE)" => "The upper tail is the negated lower quantile for p at or below 0.5. A NaN input gives NaN (R gives NA); the calling code checks for NaN explicitly.",
    "pnorm(z, lower.tail=FALSE) two-sided p" => "The complementary distribution function keeps precision in the tail, like R's lower.tail=FALSE. Missing values are handled explicitly by the calling code.",
    "qt(p, df, lower.tail=FALSE)" => "R accepts df=Inf, but Julia's TDist(Inf) is not guaranteed to work, so the code switches to the normal distribution when the degrees of freedom are infinite.",
    "pt(t, df, lower.tail=FALSE)*2" => "Same remark as the row above: infinite degrees of freedom switch to the normal distribution, and NaN is guarded.",
    "pchisq(q, df, lower.tail=FALSE)" => "Julia requires df above 0 (R gives NaN), so the calling code checks that the degrees of freedom are positive.",
    "pf(q, df1, df2, lower.tail=FALSE)" => "Also used by the matrix regression function.",
    "choose(n, k)" => "binomial(BigInt, BigInt) is used to avoid integer overflow in the bias and plot code; one other place only uses the degenerate binomial(m+1, m+1).",
    "uniroot(f, c(lower, upper), tol, maxiter)" => "Not Roots.jl: a hand-written Julia translation of R's zeroin routine, without interval extension. It is used for the confidence interval of tau2.",
    "optim(method='BFGS')" => "Not Optim.jl: a Julia translation of R's BFGS routine. The selection-model code only supports BFGS.",
    "optimize(f, interval)" => "A Julia translation of Brent's fmin; a second variant is used in the transformation functions.",
    "integrate(f, lower, upper) (QUADPACK qagi)" => "A Julia translation of QUADPACK dqagi, also used in the bias code. Not QuadGK.",
    "model.matrix / model.frame (formula mods, scale)" => "A hand-written Julia translation that supports + - * : ^ I() poly() factor() as R does. StatsModels' @formula and modelmatrix are used only in the legacy code; they differ from R in poly(), column names and some term handling. model_matrix_rma is the accessor for model.matrix.rma.",
    "order(x, decreasing=TRUE)" => "1-based like R. Julia's sortperm is stable by default (ties keep their original order), and R documents order() as stable for its default method too, so ties should come out in the same order. This was not compared with R here.",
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
        m *= _xp_conflict("helpers", _xp_natives(string(e["native_name"])))
    end
    if occursin("978 of 978", m) || occursin("978 pass", m) || occursin("978 R reference cases", m)
        # the Verification page records no tolerance for this group, so a tolerance stated only here is not used
        m = replace(m, "measured within tolerance" => "recorded as matching R"; count = 1)
        m = replace(m, r" at relative tolerance 1e-\d+" => "")
        m *= (c = _xp_conflict("reshape", _xp_natives(string(e["native_name"]))); isempty(c) ? "" : c * " No tolerance is recorded for this group on the Verification page.")
    end
    if haskey(_XP_ADD, e["r_name"])
        m *= _XP_ADD[e["r_name"]]()
    end
    if occursin("446 of 446", m)
        nn = e["native_name"]
        fi = nn === nothing ? nothing : findfirst(g -> is_fresh(g) && string(nn) in g.names, EVIDENCE)
        if fi !== nothing
            # a fresh record measures the exported function itself: the older caution no longer applies
            g = EVIDENCE[fi]; (c, p) = ev_counts(g)
            m *= " The 446 of 446 is the older record of a set of functions that is not exported. The exported $(nn) was compared with R directly on $(startswith(get(FRESH_LANE, g.id, ""), "jl-l3-") ? "16 December" : "4 December") 2026 (group '$(g.title)': " * (c === nothing || p === nothing ? "see the Verification page" : "$p of $c cases matched") * "; Verification page)."
        else
        m *= nn in _XP_INFL ?
            " Caution: the influence-group match was measured through a newer set of functions that is not exported. The exported function of this name is the earlier version, which that match does not cover (see Limitations)." * (nn == "leave1out" ? " Apart from that, the only comparison with R of the exported leave1out is the worked BCG example on the Examples page; that is one example, not a test group." : " No test group measures the exported function of this name against R.") * _xp_home_group(nn) :
            " Caution: the influence-group match was measured through a separate module that is not exported, and the record does not say that the exported function of this name is the code that was tested. Part of it was counted at a looser tolerance (see the Verification page)."
        end
    end
    m = replace(m, "Plot half only: the profile computation itself is measured under the profile rows." => "Plot half only.")
    m = replace(m, "UM.RS se 0.4 to 3.7%" => "UM.RS se 0.4 to 3.7% relative difference")
    m = rw(m)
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
    for e in entries; _xp_effective!(e, page_of); end
    for e in entries
        string(e["r_name"]) in SUPERSEDED_ENTRIES && (e["match_with_R"] = string(e["match_with_R"]) * " This entry records the comparison of 27 November. Its names have since been measured again (3 and 4 December$(let nn = e["native_name"]; (nn !== nothing && any(g -> is_fresh(g) && string(nn) in g.names && startswith(get(FRESH_LANE, g.id, ""), "jl-l3-"), EVIDENCE)) ? ", and for this name 16 December" : ""; end)); their label comes from that fresh group, not from this entry's wording.")
    end
    OTHER = "Not placed in a reference section yet"
    function sec(e)
        nn = e["_native"]
        if nn !== nothing
            cs = _xp_natives(string(nn)); nn = isempty(cs) ? nothing : first(cs)
        end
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
    println(io, "<p>The <strong>status</strong> says what has been measured. Each entry shows one label, the same one its function has on every page; the recorded details below it are quoted without the record's own status words. The label is derived from the records by one rule that is also used on the <a href=\"reference/index.html\">Reference</a> and <a href=\"verification.html\">Verification</a> pages, so one function has one label everywhere. An entry that describes several Julia names shows the weakest of their labels. An entry with no Julia name of its own takes its label from its recorded wording, and is never shown stronger than Group result only. A group of functions gets the label of the first step that applies:</p>")
    println(io, rule_html(k -> "<strong>$(STATUS_LABEL[k])</strong>"))
    let ev = _xp_ev("rma_mh_peto_fresh"), (c, p) = ev_counts(_xp_ev("rma_mh_peto_fresh"))   # an example of a group record (methods_fresh, used here before, was split per function on 4 Dec 2026)
        println(io, "<p>Counts such as \"$p matched of $c R cases\" (the figures of one group on the Verification page) are the number of R test cases where Julia matched R, and they are usually for a whole group of functions, not for the one function in the row. A tolerance is the largest difference from R that is accepted; this site counts a number as a tolerance only where the record says so (\"rtol\", \"relative tolerance\" or \"within\"). A number written without that word, such as \"pass at 1e-10\" or \"(1e-10)\", may be a tolerance or the largest difference found, and the record does not say whether it is relative or absolute, so it is not used as a tolerance. Relative and absolute differences are different units; where an entry says which one is meant, it is stated.</p>")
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
            rn = e["r_name"]; nn = e["_native"]; up = e["_new_natives"]
            id = "cmp-fn-$(_xslug(rn))"
            id in seen && (id *= "-2"); push!(seen, id)
            label = _xp_entry_label(e["match_with_R"], nn, kinds)
            nname = !isempty(up) ? join(["<a href=\"reference/$(page_of[c])\"><code>$(_xe(c))</code></a>" for c in up], ", ") :
                    nn === nothing ? "<em>no function of this name here</em>" :
                    haskey(page_of, nn) ? "<a href=\"reference/$(page_of[nn])\"><code>$(_xe(nn))</code></a>" :
                    (c = first(vcat(_xp_natives(string(nn)), [""])); haskey(page_of, c) ? "<a href=\"reference/$(page_of[c])\"><code>$(_xe(nn))</code></a>" : "<code>$(_xe(nn))</code>")
            println(io, "<div class=\"cmp-entry\" id=\"$id\" data-native=\"$(_xe(something(nn, "")))\">")
            println(io, "<h3><code>$(_xe(rn))</code></h3>")
            println(io, "<table class=\"ref\"><tbody>")
            println(io, "<tr><th>R name</th><td><code>$(_xe(rn))</code></td></tr>")
            println(io, "<tr><th>Name here</th><td>$nname</td></tr>")
            isempty(up) || println(io, "<tr><th>Note</th><td>This entry was written before the Julia function existed, so the text below may still say that there is none. The function now exists: ", join(["<a href=\"reference/$(page_of[c])\"><code>$(_xe(c))</code></a>" for c in up], ", "), " (its R help topic names it). The status is the function's own label.</td></tr>")
            ren = e["argument_renames"]
            println(io, "<tr><th>Argument renames</th><td>", isempty(ren) ? "none recorded" :
                join(["<code>$(_xe(a[1]))</code> becomes <code>$(_xe(a[2]))</code>" for a in ren], "; "), "</td></tr>")
            println(io, "<tr><th>How results differ</th><td>$(_xe(_xp(e["returns_difference"])))</td></tr>")
            bd = e["behaviour_differences"]
            println(io, "<tr><th>Behaviour differences</th><td>", isempty(bd) ? "none recorded" :
                "<ul>" * join(["<li>$(_xe(_xp(b)))</li>" for b in bd], "") * "</ul>", "</td></tr>")
            bcls = startswith(label, "Measured") ? "ok" : startswith(label, "Matches R") ? "match" : startswith(label, "Partly") ? "partial" : startswith(label, "Translation test") ? "tr" : startswith(label, "Not verified") ? "nv" : "caution"
            println(io, "<tr><th>Status</th><td><strong class=\"cmp-status badge $bcls\">$(_xe(label))</strong></td></tr>")
            println(io, "<tr><th>What was recorded</th><td class=\"cmp-record\">$(_xe(_xp_record_display(_xp(e["match_with_R"]))))</td></tr>")
            println(io, "</tbody></table></div>")
        end
    end
    String(take!(io))
end

function extra_pages!(write_page!, NAMEMAP, SECTIONS, exports, fname; kinds = Dict{String,Symbol}())
    write_page!("base-functions.html", "Base functions", base_functions_body())
    write_page!("compared-with-r.html", "Compared with R", compared_body(NAMEMAP, SECTIONS, exports, fname, kinds))
end
