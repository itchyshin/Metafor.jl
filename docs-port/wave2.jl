# Wave 2: the root Tips page and the Cheat sheet become Julia-only lessons with an evidence twin under r-check/.
# Included by gen.jl after content_pages.jl. Called from the SPECIAL loop of content_pages!.

# --------------------------------------------------------------------------- Tips (tips.html)
# Sentences of the shared text that talk about R are rewritten for the lesson; the full text stays on r-check/tips.html.
const W2_TIP_FIX = Dict{Int,Vector{Pair{String,String}}}(
    1 => ["In R you write bare column names, because the data argument is searched for them. Julia has no such lookup, so you pass the name as a value:" => "Julia does not look names up inside the data argument, so you pass the name as a value:",
          " The values below are the effect size and variance of the first BCG study, and they agree with R." => " The values below are the effect size and variance of the first BCG study."],
    4 => ["R takes a one-sided formula such as `~ ablat`. In Julia you write the same formula inside quotation marks, and the package parses it, so" => "Write a one-sided formula such as `~ ablat` inside quotation marks; the package parses it, so"],
    5 => [" (in R, `~ factor(alloc) - 1`)" => ""],
    6 => ["Positions given to `subset` follow R, so the first study is number 1, not 0." => "Positions given to `subset` start at 1, so the first study is number 1, not 0.",
          " If you mix `subset` with your own slicing, keep one convention in mind: inside metafor calls the numbering is R's, outside it is the language's." => ""],
    7 => ["are left out of the fit, as in R, and" => "are left out of the fit, and"],
    8 => [" The argument is spelled the same in R and Julia, so this is one of the easiest habits to carry over from R." => ""],
    9 => [" In R you pass the function `exp`; in Julia pass `exp`." => " Pass the function itself, for example `transf=exp`."],
    10 => ["They agree with R, and the plot itself is the part to inspect by eye." => "The plot itself is the part to inspect by eye."],
    11 => [" In R this is a list and in Julia a named tuple." => " Pass it as a named tuple."],
    12 => ["such as `dat\$district` in R and `d.district` in Julia" => "such as `d.district`"],
    13 => ["Move an R script over line by line" => "Write a call with the usual argument names",
           "Most of a typical R script translates with three rules: dots in names become underscores (`rma.uni` becomes `rma_uni`), `TRUE`, `FALSE` and `NULL` become the language's own values, and columns are named with a symbol." => "A typical call follows three rules: dots in names become underscores (`rma_uni`, not `rma.uni`), `true`, `false` and `nothing` are the language's own values, and columns are named with a symbol.",
           " Fit the model in R and in your language, and compare tau squared, I squared and the interval before you trust the rest of the script. The numbers should agree to many digits. If a call fails or differs, check the cheat sheet in this section and then report the case." => " Check tau squared, I squared and the interval first: they show that the model is the one you meant. If a call fails, look at the cheat sheet."],
)
const W2_TIP_READ = Dict{Int,String}(
    1 => "The first BCG study has a log risk ratio of -0.889 (less disease in the vaccinated group) and a sampling variance of 0.326.",
    2 => "The three pooled values are -0.715 (log risk ratio), -0.745 (log odds ratio) and -0.0252 (risk difference). All three are negative, so the vaccine lowers the risk on each scale; only the sign and the size relative to the standard error carry over from one scale to another.",
    3 => "The estimates of tau squared run from 0.280 (ML) to 0.329 (HE), and REML gives 0.313. The spread is small next to the size of tau squared, so the choice of estimator does not change the story for these data.",
    4 => "The intercept is 0.251 and the slope is -0.0291 per degree of absolute latitude, so each degree further from the equator lowers the log risk ratio by about 0.03. The moderator test has p = 5.2e-05, so latitude explains a real part of the heterogeneity.",
    5 => "The three pooled log risk ratios are -0.518 (alternate), -0.966 (random) and -0.429 (systematic). They are group means, not differences from a reference group.",
    6 => "The fit used 5 studies and the pooled log risk ratio is -1.059, which is stronger than the value for all 13 studies (-0.715): the first five studies are not typical of the whole set.",
    7 => "With one study blanked the fit uses 12 studies instead of 13 and the pooled log risk ratio moves from -0.715 to -0.654.",
    8 => "The Knapp and Hartung interval runs from -1.108 to -0.321. It excludes zero, and it is wider than the interval from the default z test because it allows for the uncertainty in tau squared.",
    9 => "The pooled risk ratio is 0.489 (95% CI 0.344 to 0.696), so the risk is about half as high in the vaccinated group. The prediction interval of 0.155 to 1.549 includes 1: in a new trial the vaccine could do much better, or no better than nothing.",
    10 => "The layout has 13 rows and the x axis runs from -4.85 to 4.12. Inspect the figure itself in the saved file.",
    11 => "The default optimiser (nlminb) gives variance components of 0.06506 and 0.03274 and BFGS gives 0.06506 and 0.03273, so the two agree and the model is well determined by the data.",
    12 => "The cluster-robust standard error of the overall effect is 0.0845, almost the same as the model-based one (0.0846), so the variance model is a good description here.",
    13 => "Tau squared is 0.309 and I squared is 92.1 percent. The 90 percent confidence interval runs from -1.036 to -0.392.",
    14 => "The regression test gives p = 0.42, so there is no clear sign of asymmetry, and trim and fill adds 1 study. Neither result proves or rules out publication bias.",
    15 => "The leave-one-out estimates range from -0.795 to -0.628, against -0.715 for the full data, so no single trial moves the result much.",
)
# the numbers of the "Quantity | Julia | R" tables: how many values, the largest difference, how many differ by more than the tolerance
function w2_tip_stats(md)
    n = 0; mx = 0.0; bad = 0; tol = 1e-6
    for ln in split(md, "\n")
        startswith(ln, "|") || continue
        c = String.(strip.(split(strip(ln), "|")[2:end-1]))
        length(c) == 3 || continue
        a = tryparse(Float64, c[2]); b = tryparse(Float64, c[3])
        (a === nothing || b === nothing) && continue
        d = abs(a - b); n += 1; mx = max(mx, d); d > tol && (bad += 1)
    end
    (n = n, maxdiff = mx, bad = bad, tol = tol)
end
function w2_tips!(write_page!, rest0)
    parts = split(rest0, r"(?m)^(?=### Tip \d+\.)")
    intro = strip(parts[1])
    stats = w2_tip_stats(rest0)
    wolf = "<p class=\"small r-link-line\">Wolfgang Viechtbauer's pages: <a href=\"https://wviechtb.github.io/metafor/reference/index.html\">every metafor function, one page each</a>; <a href=\"https://www.metafor-project.org/doku.php/metafor\">the metafor project site</a>.</p>"
    lines = String[]
    push!(lines, "15 short tips for people who are new to metafor for Julia or to meta-analysis. Each snippet runs as it stands, in a fresh session, and the output under it is what it prints. Every number below comes from running that code.", "")
    for (k, p) in enumerate(parts[2:end])
        m = match(r"^### Tip (\d+)\. ([^\n]*)\n(.*)\z"s, p)
        m === nothing && continue
        num = parse(Int, m.captures[1]); title = m.captures[2]; body = m.captures[3]
        code = match(r"```julia\n(.*?)```"s, body)
        prose = strip(split(body, "```julia")[1])
        for (a, b) in get(W2_TIP_FIX, num, Pair{String,String}[]); title = replace(title, a => b); prose = replace(prose, a => b); end
        printed = cs_printed("tipsroot-$num")
        push!(lines, "### Tip $num. $title", "", prose, "")
        code === nothing || push!(lines, "```julia\n" * code.captures[1] * "```", "")
        isempty(printed) || push!(lines, replace(cs_output_md(printed), "### Output" => "#### Output"), "")
        push!(lines, "#### How to read this", "", W2_TIP_READ[num], "")
    end
    h = cs_fold_output(cs_html(join(lines, "\n"); svgsrc = ""))
    badge = "<p class=\"check-badge\">Checked against R metafor 5.3-4: $(stats.n) values, largest difference $(cs_fmt_e(stats.maxdiff)) (tolerance $(cs_fmt_e(stats.tol)))" *
            (stats.bad == 0 ? "" : "; $(stats.bad) of them differ by more than the tolerance (optimiser choice in Tip 11)") * ". <a href=\"r-check/tips.html\">Details</a></p>"
    write_page!("tips.html", "Tips", "<h1>Tips</h1>" * badge * "<p>Argument names that differ from R are listed on the <a href=\"cheat-sheet.html\">Cheat sheet</a>.</p>" * wolf * h * CS_LICENCE; verbatim = true)
    ev = cs_html(rest0; svgsrc = "")
    write_page!("r-check/tips.html", "Numbers checked against R: Tips",
        "<p class=\"crumb\"><a href=\"index.html\">R checks</a> / Tips</p><h1>Numbers checked against R: Tips</h1>" *
        "<p>This page is for readers who want to see how closely metafor for Julia matches R metafor 5.3-4 on the 15 tips. The lesson <a href=\"../tips.html\">Tips</a> shows each snippet in Julia and how to read it; here each tip also shows the R code and the table of Julia and R values.</p>" *
        "<p class=\"check-badge\">$(stats.n) values compared; largest difference $(cs_fmt_e(stats.maxdiff)); tolerance $(cs_fmt_e(stats.tol)); $(stats.bad == 0 ? "no value is above the tolerance" : "$(stats.bad) value(s) above the tolerance (the BFGS rows of Tip 11, where the optimiser stops at a slightly different point)").</p>" *
        ev * "<p><a href=\"../tips.html\">Back to the lesson: Tips</a></p>" * CS_LICENCE; root = "../", verbatim = true)
    push!(RCHECK_PAGES, (path = "r-check/tips.html", title = "Tips", lesson = "tips.html", kind = "pages", stats = stats))
    2
end

# --------------------------------------------------------------------------- Cheat sheet (cheat-sheet.html)
# columns of the first table found after the heading line `head`, keeping the columns in `keep`
function w2_table_cols(md, head, keep)
    ls = split(md, "\n"); i = findfirst(l -> startswith(l, head), ls); i === nothing && return ""
    j = findnext(l -> startswith(l, "|"), ls, i); j === nothing && return ""
    out = String[]
    while j <= length(ls) && startswith(ls[j], "|")
        c = split(strip(ls[j]), "|")[2:end-1]
        push!(out, "|" * join([c[k] for k in keep], "|") * "|")
        j += 1
    end
    join(out, "\n")
end
function w2_cheatsheet!(write_page!, rest0)
    wolf = "<p class=\"small r-link-line\">Wolfgang Viechtbauer's pages: <a href=\"https://wviechtb.github.io/metafor/reference/index.html\">every metafor function, one page each</a>.</p>"
    t1 = w2_table_cols(rest0, "### Rule 1", [2, 3, 4])
    md = """## Rule 1: dots become underscores

In Julia a dot means member access, so every dot in a function name or an argument name is written as an underscore (`rma_uni`, `transf_ilogit`, `var_names`). That is the only change for most arguments. The arguments below are the ones that carry such an underscore, with the number of functions that take each as a named parameter.

$(t1)

## Rule 2: other conventions

- Logical and missing values are `true`, `false`, `nothing` (no value) and `NaN` or `missing` (a missing number).
- Columns of a data frame are passed as symbols: `rma(:yi, :vi, data=dat)`. You can also pass the vectors themselves.
- Moderators are a formula in a string: `mods="~ ablat + factor(alloc)"`.
- Vectors are written `[1, 2, 3]`, and positions start at 1: `subset=1:5`.
- Settings that go in a list elsewhere are a named tuple, `control=(optimizer="nlminb",)`, or a `Dict`.
- Results are read with a dot: `res.beta`, `res.tau2`. Columns of a data frame are `dat.yi` or `dat[:, :yi]`.
- A function is passed as it is: `transf=exp`. Function names use underscores: `rma_uni(...)`, `transf_ilogit(x)`.

## Argument names of the main functions

Functions that collect their keywords (`rma_uni`, `escalc`, `predict`, `forest`, `funnel`, `rma_mv`, `regtest`, `robust`, `permutest`) take the metafor argument names with dots written as underscores. The reference page of each function lists its arguments.

## How to read this

Follow the two rules in this order: change every dot to an underscore, then check the conventions in Rule 2 for the data, the formula and the settings. If a name still does not work, look the function up in the reference pages of this site.
"""
    badge = "<p class=\"check-badge\">The same rules with the R names beside them are on the <a href=\"r-check/cheat-sheet.html\">R to Julia page</a>.</p>"
    write_page!("cheat-sheet.html", "Cheat sheet", "<h1>Cheat sheet</h1>" * badge * wolf * cs_html(md; svgsrc = "") * CS_LICENCE; verbatim = true)
    write_page!("r-check/cheat-sheet.html", "R to Julia: the Cheat sheet with R names",
        "<p class=\"crumb\"><a href=\"index.html\">R checks</a> / Cheat sheet</p><h1>R to Julia: the Cheat sheet with R names</h1>" *
        "<p>This page sets the R names beside the Julia names. The lesson <a href=\"../cheat-sheet.html\">Cheat sheet</a> gives the rules in Julia alone.</p>" *
        cs_html(rest0; svgsrc = "") * "<p><a href=\"../cheat-sheet.html\">Back to the lesson: Cheat sheet</a></p>" * CS_LICENCE; root = "../", verbatim = true)
    push!(RCHECK_PAGES, (path = "r-check/cheat-sheet.html", title = "Cheat sheet", lesson = "cheat-sheet.html", kind = "pages", stats = nothing))
    2
end

# --------------------------------------------------------------------------- Julia-only wording of a lesson
# Sentences that compare with R (or name R files, R versions or the R check page) go to the evidence page; what is left must still read well.
const W2_RMENTION = r"\bR\b(?!\^| squared|2\b)|\.R\b|results file|R check page"
const W2_RPAREN = r"\s*\((?:[^()]|\(\))*\bR\b(?!\^| squared|2\b)(?:[^()]|\(\))*\)"
function w2_scrub(md)
    # 1. join wrapped lines of a paragraph or list item
    ls = split(md, "\n"); blocks = String[]; incode = false
    for ln in ls
        if startswith(ln, "```"); incode = !incode; push!(blocks, ln); continue; end
        special = incode || isempty(strip(ln)) || startswith(ln, "|") || startswith(ln, "#") || startswith(ln, "<") || startswith(ln, "!")
        item = occursin(r"^\s*(?:- |\d+\. )", ln)
        if !special && !item && !isempty(blocks) && !isempty(strip(blocks[end])) && !startswith(blocks[end], "|") && !startswith(blocks[end], "#") && !startswith(blocks[end], "```") && !startswith(blocks[end], "<") && !startswith(blocks[end], "!")
            blocks[end] *= " " * strip(ln)
        else
            push!(blocks, ln)
        end
    end
    out = String[]; incode = false; skiplvl = 0
    for ln in blocks
        if startswith(ln, "```"); skiplvl == 0 && push!(out, ln); incode = !incode; continue; end
        if !incode && (hm = match(r"^(#+) ", ln)) !== nothing
            lvl = length(hm.captures[1])
            skiplvl > 0 && lvl > skiplvl && continue
            skiplvl = 0
            ln = replace(ln, " (R 5.3-4 values)" => "")
            if occursin(W2_RMENTION, ln); skiplvl = lvl; continue; end
        end
        skiplvl > 0 && continue
        if incode || isempty(strip(ln)) || startswith(ln, "|") || startswith(ln, "#") || startswith(ln, "<") || startswith(ln, "!") || !occursin(W2_RMENTION, ln)
            push!(out, ln); continue
        end
        pre = match(r"^(\s*(?:- |\d+\. )?)", ln).captures[1]
        body = replace(ln[length(pre)+1:end], " (R 5.3-4)" => "", r",? as in R\b" => "", r",? like R\b" => "", W2_RPAREN => "")
        sents = split(body, r"(?<=[.!?]) (?=[A-Z`*(])")
        keep = [s for s in sents if !occursin(W2_RMENTION, s) || occursin("Wolfgang", s) || occursin("Inspired by", s) || occursin("original for the R version", s) || occursin("metafor project page", s)]
        isempty(keep) || push!(out, pre * join(keep, " "))
    end
    # 2. number the steps of a list again after items were dropped
    k = 0
    for i in eachindex(out)
        m = match(r"^(\d+)\. (.*)$"s, out[i])
        if m !== nothing
            k += 1; out[i] = "$k. " * m.captures[2]
        elseif !isempty(strip(out[i])) && !startswith(out[i], " ")
            k = 0
        end
    end
    replace(join(out, "\n"), r"\n{3,}" => "\n\n")
end
