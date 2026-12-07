# SPDX-License-Identifier: GPL-2.0-only
# Plot gallery and one page per plot (Julia and R figures side by side, code tabs, parity note). This site shows Julia and R only;
# the side-by-side view of all three versions is three-way.html.
# Included by gen.jl. Reads figures and scripts from the shared folder; writes the site assets itself.

const PLOTS_SHARED = get(ENV, "METAFOR_PLOTS_SHARED", joinpath(get(ENV, "METAFOR_WORK", joinpath(homedir(), "metafor-work")), "plots-shared"))
const LANGS = [("jl", "Julia", "Julia"), ("r", "R", "R")]   # own version first, R (the reference) second
const SCRIPT_EXT = Dict("r" => "R", "py" => "py", "jl" => "jl")

# id, page title, R function, Julia function pages, figure ids, what it shows, what to look for, known differences
const PLOT_SPECS = [
 (id = "forest", title = "Forest plot", rfun = "forest()", jl = ["forest", "addpoly", "forest_trace"], figs = ["forest"],
  shows = "One row per study: the effect size as a square and its 95% confidence interval as a line, with the pooled estimate drawn as a diamond at the bottom. Here the effect is the risk ratio of tuberculosis in vaccinated against unvaccinated groups in 13 trials, and the four count columns on the left show the raw data behind each row.",
  look = "Look at whether the intervals cross the line at 1 (no effect), and how far the trial estimates spread around the diamond.",
  diffs = ["The default axis label differs (Julia says Observed Outcome), so both scripts set the label to Risk Ratio and the right-hand header to Risk Ratio [95% CI]. With these settings the labels read the same in both figures.",
           "In Julia the header argument must be a vector, not a single string.",
           "In Julia the x axis label is centred under the whole figure, not under the axis itself.",
           "Julia redraws R's list of drawing steps, so fonts and marker sizes differ slightly from R."]),
 (id = "funnel", title = "Funnel plot", rfun = "funnel()", jl = ["funnel", "funnel_trace"], figs = ["funnel"],
  shows = "Each study is a point, with its effect size across and its standard error up the side (small standard error means a large study, drawn at the top). The shaded regions mark where a study would fall if the true effect were the pooled value and only chance acted.",
  look = "Look for symmetry. A lopsided cloud, with small studies missing on one side, is a warning of small-study effects or publication bias.",
  diffs = ["The tick marks on the standard-error axis (0, 0.182, 0.365, 0.547, 0.73) are the same in R and Julia; they are not round numbers in either. The x label reads Log Risk Ratio in R and in Julia, because the Julia script sets it.",
           "The Julia legend outlines every key box, so the white band (0.10 < p ≤ 1.00) shows as an empty box, and writes the single symbol ≤, as R does."]),
 (id = "radial", title = "Radial (Galbraith) plot", rfun = "radial()", jl = ["radial"], figs = ["radial"],
  shows = "Each study is plotted as its standardised effect against its precision. The line through the origin has the pooled effect as its slope, and a band of plus and minus two units around it shows where most studies should fall. The arc on the right reads the effect size off a study's position.",
  look = "Look for points outside the band, which signal more spread between studies than chance alone would give.",
  diffs = ["Julia leaves a larger empty band above the data than R does, and places the arc scale further to the right. The content (line, band, arc labels) is the same."]),
 (id = "labbe", title = "L'Abbe plot", rfun = "labbe()", jl = ["labbe"], figs = ["labbe"],
  shows = "Each trial is a point whose position gives the event risk in the control group (across) and in the vaccinated group (up). The size of the point reflects the trial's weight.",
  look = "Points below the diagonal line are trials where the vaccinated group had the lower risk. A cloud well below the line means a consistent benefit.",
  diffs = ["No differences beyond the general ones were recorded. Compare the two panels by eye."]),
 (id = "baujat", title = "Baujat plot", rfun = "baujat()", jl = ["baujat"], figs = ["baujat"],
  shows = "Each study is placed by its contribution to the overall heterogeneity (across) and by its influence on the pooled estimate (up).",
  look = "Studies in the top right corner both drive the heterogeneity and move the pooled estimate, so they deserve a closer look.",
  diffs = ["No differences beyond the general ones were recorded. R labels points with study numbers by default."]),
 (id = "qqnorm", title = "Normal quantile-quantile plot", rfun = "qqnorm()", jl = ["qqnorm"], figs = ["qqnorm"],
  shows = "The standardised residuals of the model are plotted against the values a normal distribution would give. Points near the straight line mean the residuals look normal.",
  look = "Look for points that curve away from the line at either end, which suggest outlying studies or non-normal effects.",
  diffs = ["The R title is Random-Effects Model. The Julia function has no title argument in this recipe, so its title reads Normal Q-Q Plot.",
           "No simulation envelope is drawn in either figure. Julia does not implement the envelope option at all."]),
 (id = "regplot", title = "Meta-regression plot", rfun = "regplot()", jl = ["regplot"], figs = ["regplot"],
  shows = "A bubble plot of a meta-regression: each study is a bubble placed by the moderator (absolute latitude of the trial site) and its effect size, with bubble size showing weight. The line is the fitted regression and the dashed lines are its confidence band.",
  look = "Look at the slope of the line and at whether the bubbles scatter tightly around it.",
  diffs = ["R picks the moderator by name. In Julia the moderator is picked by its column in the design matrix, where the intercept is column 1, so the latitude moderator is column 2. Using column 1 draws only a flat line for the intercept.",
           "The y label reads Risk Ratio (log scale) in both figures, because the scripts set it. The y axis tick at 1 reads 1 in Julia and 1.0 in R."]),
 (id = "cumul", title = "Cumulative meta-analysis plots", rfun = "cumul(), forest() and plot()", jl = ["cumul", "plot_cumul", "forest_cumul_trace"], figs = ["cumul-forest", "cumul-plot"],
  shows = "The trials are added one at a time in order of year, and the pooled estimate is recomputed after each addition. The forest version shows each running estimate with its interval. The second figure follows the estimate and the between-trial variance together as trials accumulate.",
  look = "Look for the point where the running estimate settles, and for any trial that moves it a lot.",
  diffs = ["In Julia the cumulative result replaces the study labels with Study 1, Study 2 and so on. The script converts the result and restores the author and year labels. This looks like a fix the package itself should make.",
           "The scripts for the forest version set the x label to Risk Ratio (log scale) and the header to Risk Ratio [95% CI], so the labels in the Julia figure match R. The Julia figure has no axis line under the tick marks. In the second figure the scripts do not set the x label: R reads Risk Ratio, and Julia reads its default, Overall Estimate. In that figure the first point, where the variance estimate is zero, sits far to the left of the later path; this is how R draws it too."]),
 (id = "influence", title = "Influence diagnostics plot", rfun = "plot.infl.rma.uni()", jl = ["influence", "plot_infl"], figs = ["influence"],
  shows = "Eight leave-one-out diagnostics, one panel each, with a point per study: studentised residual, DFFITS, Cook's distance, covariance ratio, leave-one-out variance estimate, leave-one-out heterogeneity test, hat value and weight.",
  look = "Look for studies that stand out in several panels at once, and for points beyond the dotted cut-off lines.",
  diffs = ["R is set to a grid of 4 rows by 2 columns. Julia draws the eight panels in a grid of 3 by 3, with the last slot empty, so the layout differs from R. Julia's panel titles are the plain names (rstudent, dffits and so on).",
           "Julia redraws R's drawing steps; fonts and spacing differ a little."]),
 (id = "profile", title = "Profile likelihood plot", rfun = "profile()", jl = ["profile", "plot_profile", "profile_rma_uni"], figs = ["profile"],
  shows = "The log-likelihood of the model is traced over a grid of values of the between-trial variance (tau squared). The peak is the maximum likelihood estimate and the dotted lines mark the 95% confidence cut.",
  look = "A flat, wide peak means the variance is poorly determined; a sharp peak means it is well determined.",
  diffs = ["The first grid point (tau squared equal to 0) has a very low log-likelihood, about -71, which stretches the vertical axis. R and Julia draw it that way.",
           "R and Julia both join the points with a line, as the recorded call asks (type = \"o\"). The title and axis labels read the same as R's. The numbers were not compared with R."]),
 (id = "gosh", title = "GOSH plot", rfun = "gosh() and plot()", jl = ["gosh", "plot_gosh"], figs = ["gosh"],
  shows = "The model is refitted to every possible subset of the trials (8191 subsets for 13 trials, equal-effects model). Each point shows the pooled estimate and the heterogeneity (I squared) of one subset.",
  look = "Look for clusters or separate clouds. They suggest that a few studies pull the result in different directions.",
  diffs = ["The horizontal axis reads Log Risk Ratio in R and Overall Estimate in Julia, because the Julia script does not set the label.",
           "The page shows the full enumeration; random subsets, which gosh now also supports, were not run for this page."]),
 (id = "plotrma", title = "Default plot of a fitted model", rfun = "plot.rma()", jl = ["plot_rma"], figs = ["plotrma"],
  shows = "Four panels at once: a forest plot, a funnel plot, a radial plot and a line plot of the standardised residuals by study.",
  look = "Use it as a quick first look at a fitted model before choosing the individual plots.",
  diffs = ["The fourth panel is the residual line plot in both figures (a normal quantile panel needs a separate option).",
           "The forest panel is on the log scale, with no back-transformation, in both figures; this differs from the single forest plot recipe on purpose.",
           "In Julia the forest panel has the title Forest Plot, the header Study and Estimate [95% CI], and the axis label Observed Outcome. R's forest panel also has the header Study, but its right-hand header reads Log[RR] [95% CI] and its axis label reads Log Risk Ratio.",
           "The residual panel of R's plot.rma leaves out the axis label 11 on the horizontal axis. This is ordinary thinning of crowded tick labels in R base graphics."])]

# Gallery groups, in order. The first twelve plots (PLOT_SPECS) are "Start here".
const PLOT_GROUPS = [
 ("start-here", "Start here", "The twelve basic plots, all drawn from the 13 BCG vaccine trials and one random-effects model."),
 ("forest-variations", "Forest plot variations", "Extra columns, subgroups, several interval levels, a moved text column, superscripts in labels, and many estimates per study."),
 ("orchard-caterpillar", "Orchard and caterpillar plots", "Many estimates at once: grouped dots with pooled diamonds, and a long sorted list of estimates."),
 ("data-handling", "Data handling", "Exact intervals beside the usual ones, one aggregated estimate per study, and rows with missing data.")]

# Batch 2: caption, alt text, what to look for and the parity note come from plots-shared/captions/<id>.md.
# Here: id, page title, R function, Julia function pages, gallery group, what to look for (when the caption has none),
# and, for a language with no figure, the reason.
const PLOT_SPECS_B2 = [
 (id = "forest-het", title = "Forest plot with counts and heterogeneity", rfun = "forest()", jl = ["forest_trace", "forest", "rma"], group = "forest-variations",
  look = "Read the counts beside each trial to see which estimates rest on few cases, and use the line under the pooled row to judge how much the trials disagree."),
 (id = "forest-subgroups", title = "Forest plot by subgroup", rfun = "forest() and addpoly()", jl = ["forest_trace", "addpoly_rma", "rma"], group = "forest-variations",
  look = "Compare the group diamonds with each other and with the overall diamond, then read the subgroup test on the last line."),
 (id = "forest-multici", title = "Forest plot with two interval levels", rfun = "forest() and addpoly()", jl = ["forest_trace", "addpoly_rma", "rma"], group = "forest-variations",
  look = "The thick 80% line shows where most of each trial's uncertainty lies; the thin 95% line shows the usual interval."),
 (id = "forest-textpos", title = "Forest plot with a moved text column", rfun = "forest()", jl = ["forest_trace", "forest", "rma"], group = "forest-variations",
  look = "Check that the moved annotation column sits next to the count columns and that the plot panel keeps its width."),
 (id = "forest-superscript", title = "Forest plot with superscript labels", rfun = "forest()", jl = ["forest_trace", "forest", "rma"], group = "forest-variations",
  look = "Check that each study label carries its reference number as a superscript and that the pooled row keeps its plain label."),
 (id = "forest-grouped", title = "Forest plot of many estimates per study", rfun = "forest() and rma.mv()", jl = ["forest_default_trace", "addpoly_default", "rma_mv", "vcalc"], group = "forest-variations",
  look = "Look at how much the estimates vary within a study compared with the variation between studies."),
 (id = "orchard", title = "Orchard-style forest plot", rfun = "forest() and addpoly()", jl = ["forest_default_trace", "addpoly_rma", "rma"], group = "orchard-caterpillar", look = ""),
 (id = "caterpillar", title = "Caterpillar plot", rfun = "forest() and addpoly()", jl = ["forest_default_trace", "addpoly_rma", "rma"], group = "orchard-caterpillar", look = ""),
 (id = "exact-ci", title = "Wald and exact confidence intervals", rfun = "forest() and addpoly()", jl = ["forest_default_trace", "addpoly_rma", "escalc", "rma"], group = "data-handling", look = ""),
 (id = "aggregated", title = "Forest plot of aggregated estimates", rfun = "aggregate(), rma.mv() and forest()", jl = ["aggregate", "vcalc", "rma_mv", "vcov", "forest_trace"], group = "data-handling", look = ""),
 (id = "missing", title = "Forest plot that keeps missing data", rfun = "forest() with na.action = \"na.pass\"", jl = ["forest_trace", "forest", "rma"], group = "data-handling", look = "",
  why = Dict("jl" => "The Julia functions forest_trace and forest_default_trace always leave out rows with a missing estimate, so this figure cannot be drawn yet."))]

const CAPTION_KEYS = "Title|Caption|Alt text|What to look for|Parity note"
function caption_fields(id)
    t = read(joinpath(PLOTS_SHARED, "captions", id * ".md"), String)
    d = Dict{String,String}()
    for m in eachmatch(Regex("\\*\\*($(CAPTION_KEYS))[.:]\\*\\*\\s*(.*?)(?=\\n\\s*\\*\\*(?:$(CAPTION_KEYS))[.:]\\*\\*|\\z)", "s"), t)
        d[m.captures[1]] = cap_clean(m.captures[2])
    end
    d
end
# caption text as shown: one line, no notes about the canvas or about working files, helper files named by their own name
function cap_clean(s)
    s = replace(strip(s), r"\s+" => " ", "\u2014" => ", ")
    s = replace(s, r"\s*See FINDINGS\.md\.?" => "", r"\s*Canvas 9 x 9 in [^.]*\." => "")
    s = replace(s, "`scripts/jl/xlab_under_axis.jl`" => "`xlab_under_axis.jl`, shown under the Julia tab")
    String(strip(s))
end
# escaped text with `code` spans
inline_html(s) = replace(esc(s), r"`([^`]+)`" => s"<code>\1</code>")

# Parity notes for this site (Julia against R). The shared captions in plots-shared/captions/ describe R, Python and Julia
# together; these say the same for Julia alone, as the figures stand after the renderer fixes of 2026-12-01 (text size,
# italic headings and text colour now follow R).
const JL_XLAB = "The Julia axis title is placed under the axis by a helper in the script (`xlab_under_axis.jl`, shown under the Julia tab), because the Julia renderer centres it on the whole panel; the same helper scales the Julia tick labels by `cex` as R does."
const JL_PARITY = Dict(
 "forest-het" => "Both figures use the same fit and give the same numbers (pooled risk ratio 0.49 [0.34, 0.70]; Q = 152.23, I-squared = 92.2%, tau-squared = 0.3132). Real differences: the heterogeneity line is plain text in both, so I2 and tau2 are written without superscripts or Greek letters, and its p-value part is the fixed string \"p < 0.0001\" (the actual value is far smaller); Julia has a tighter left edge. Headers and group headings are bold in both. " * JL_XLAB,
 "forest-subgroups" => "Both figures show the same estimates (group summaries 0.65, 0.38 and 0.58; all trials 0.49; QM = 1.77 on 2 degrees of freedom, p = 0.41), and both read the degrees of freedom from the fitted model. Real differences: the Julia text columns reach closer to the page edge than R's. " * JL_XLAB * " R takes the subgroup fits with `subset=`, Julia the same through a logical mask; the subgroup test uses `mods=~alloc` in R and two indicator columns in Julia (same test, same result).",
 "forest-multici" => "Both figures give the same intervals (pooled 0.49 [0.31, 0.78] at 99%). The 80% segments are added with line primitives after one forest call, the same in both. For Comstock & Webster, 1969 the 80% interval ends almost exactly at the axis limit, so in both figures the thick line covers most of the arrowhead of the 95% interval. Real differences: the arrowhead is drawn with a slightly different size. The key is placed at the same data coordinates in both. " * JL_XLAB,
 "forest-textpos" => "Same fit and same numbers in both. Real differences: the annotation column is right-aligned at x = -4 in both, so the numbers end just left of the plot panel; the Julia axis title sits closer to the tick labels. Headers and group headings are bold in both. " * JL_XLAB,
 "forest-superscript" => "The main difference is how the superscript is made. R uses plotmath expressions as study labels (true superscripts). Julia has no way to pass a formatted label through the recorded plot calls, so the figure uses Unicode superscript digits (`Aronson¹`); these are small characters in the font rather than a raised, scaled number, and a font without those glyphs would show boxes. In the Julia figure they are smaller than the raised numbers in R, and the two-digit numbers 10 to 13 are hard to read once the figure is scaled down to page width. " * JL_XLAB * " All numbers match.",
 "forest-grouped" => "Both fits give the same pooled estimate (0.368, 95% interval 0.179 to 0.557) and the same variance components (0.0807 between studies, 0.1545 within studies), printed separately from each fit and checked against R; the figures themselves do not print these numbers (`annotate=FALSE`), so they show only the diamond near 0.37. In both the \"Study\" header sits directly on the header rule, as R places it. " * JL_XLAB * " Julia has no `addpoly` method for a multilevel fit, so the diamond is drawn with the default addpoly function from the estimate and interval taken from the fit (same result). The R figure keeps the interval lines to the axis limit of 4 and none runs off it.",
 "orchard" => "Both figures use the same fits (one REML fit per group), the same fixed offsets and the same axis limits, and the pooled values agree. Real differences: the shape of the arrow heads and cap ticks, line widths and the size of the margins: the Julia figure starts the band labels closer to the left edge than R. The band labels are bold in both. " * JL_XLAB * " The rule at the top is drawn one row higher than the default (`top=2`) so that it clears the first band label. Julia needs `slab=[NaN]` and `colci=fill(missing, k)` to mean R's `NA`, and its `forest_default_trace` returns a record whose `rec` field is passed to later `addpoly_rma` and `text!` calls. This recipe fits each group separately; a single multilevel model with group-specific variances, as used for large data sets, was not tried.",
 "caterpillar" => "Same data, same sort order (by estimate), same axis range and ticks, and the same pooled value in both. Real differences: arrowheads at the clipped intervals differ in size; fonts, margins and the position of the pooled-estimate label differ. " * JL_XLAB * " The row labels are hidden in both (`slab=NA` in R, `[NaN]` in Julia).",
 "exact-ci" => "Both figures compute the same 13 exact intervals, each by its own route (R `fisher.test`; Julia a root search on the non-central hypergeometric distribution from Distributions), and they agree to the two decimals printed. Real differences: the Julia script needs Distributions, which the package itself does not wrap; fonts, line weights and margins differ. The \"(exact)\" row labels and their numbers are red like their dots and intervals in both figures. Headers are bold in both. " * JL_XLAB * " This figure is 9 x 9 in (26 rows), not the 9 x 7 in used for other forest plots. An exact pooled estimate from `rma.glmm(model=\"CM.EL\")` is not drawn in either, because that R model needs the BiasedUrn package, which is not installed in the R library used here.",
 "aggregated" => "The aggregated estimates, their intervals and the pooled value (0.37, 95% CI 0.18 to 0.56) agree in Julia and R. Real differences: fonts, line weights and margins. The column headers are bold in both. " * JL_XLAB * " Both take the marginal covariance with `vcov(res, type=\"obs\")`; the multilevel model is written as a formula in R and as the string `\"~ 1 | study/esid\"` in Julia.",
 "missing" => "This figure exists in R only. The Julia forest functions `forest_trace` and `forest_default_trace` always omit rows with missing estimates, whatever the model's `na_action` was, so the comparison is not possible with the current functions.")
function b2_spec(b)
    c = caption_fields(b.id)
    look = isempty(b.look) ? get(c, "What to look for", "") : b.look
    look = isempty(look) ? look : uppercase(look[1:1]) * look[2:end]
    (id = b.id, title = b.title, rfun = b.rfun, jl = b.jl, figs = [b.id], group = b.group, b2 = true,
     shows = c["Caption"], look = endswith(look, ".") ? look : look * ".", alt = c["Alt text"], diffs = [get(JL_PARITY, b.id, c["Parity note"])],
     why = haskey(b, :why) ? b.why : Dict{String,String}())
end
all_plot_specs() = vcat(Any[s for s in PLOT_SPECS], Any[b2_spec(b) for b in PLOT_SPECS_B2])
plot_group(s) = haskey(s, :group) ? s.group : "start-here"

web_name(f) = replace(f, ".png" => "-web.png")
thumb_name(f) = replace(f, ".png" => "-thumb.png")

function plots_assets!()
    out = joinpath(BUILD, "assets", "plots"); mkpath(out)
    for (code, _, _) in LANGS, f in sort(readdir(joinpath(PLOTS_SHARED, "img", code)))   # Julia and R figures only
        endswith(f, ".png") || continue
        src = joinpath(PLOTS_SHARED, "img", code, f)
        cp(src, joinpath(out, f); force = true)
        if filesize(src) > 300_000
            run(pipeline(`sips -Z 1200 $src --out $(joinpath(out, web_name(f)))`; stdout = devnull, stderr = devnull))
        end
        run(pipeline(`sips -Z 360 $src --out $(joinpath(out, thumb_name(f)))`; stdout = devnull, stderr = devnull))   # thumbnails of both: the gallery shows the Julia figure
    end
end

function figure_dates(V, id; jl_only::Bool = false)
    d(code) = (x = V["dates"][code]; id in x.ids ? x.b2 : x.first)
    lab(code, name) = (t = d(code); isempty(t) ? "$name (date not recorded)" : "$name $t")
    jl_only ? d("jl") : join([lab("jl", "Julia"), lab("r", "R")], ", ")
end

function plot_versions()
    v = Dict{String,Any}()
    r = read(joinpath(PLOTS_SHARED, "scripts", "r", "VERSION.txt"), String)
    v["r"] = "R package metafor " * something(match(r"metafor (\S+?)(?:,|\s)", r), (captures = ["5.3-4"],)).captures[1]
    g(rx, s) = (m = match(rx, s); m === nothing ? "?" : m.captures[1])
    j = read(joinpath(PLOTS_SHARED, "scripts", "jl", "VERSION.txt"), String)
    v["jl"] = "metafor for Julia (Metafor $(g(r"Metafor version = \"([^\"]+)\"", j))), Julia $(g(r"julia version (\S+)", j)), CairoMakie $(g(r"CairoMakie version = \"([^\"]+)\"", j))"
    # one "figures generated" line per batch: the plain one is the first batch, the one with "for: <ids>" is the second
    dates(txt) = begin
        first_d = ""; b2_d = ""; b2_ids = String[]
        for l in split(txt, '\n')
            m = match(r"figures generated (\d{4}-\d{2}-\d{2})", l); m === nothing && continue
            if occursin(" for:", l)
                b2_d = m.captures[1]; b2_ids = split(strip(split(l, " for:")[2]))
            else
                first_d = m.captures[1]
            end
        end
        (first = first_d, b2 = b2_d, ids = b2_ids)
    end
    v["dates"] = Dict("r" => dates(r), "jl" => dates(j))
    v
end

# the script as shown: lines that hold local folder paths or run commands for this machine are dropped
function clean_script(s; lesson::Bool = false)
    keep = String[]
    for l in split(s, '\n')
        startswith(strip(l), "#") && occursin(r"/Users/|/private/|<worktree>|JULIA_LOAD_PATH|JULIA_NUM_THREADS|julia --project|PYTHONPATH|scratch|run1\.sh|run-jl\.sh|run-b2\.sh|FINDINGS\.md|^\s*# Run from", l) && continue
        l = replace(l, r"\s*\(see SPEC\.md\)" => "", r"\s*See SPEC\.md\." => "", r"\s*\(see batch2-plots-b\d/FINDINGS\.md[^)]*\)" => "")
        push!(keep, l)
    end
    s = join(keep, "\n")
    s = replace(s, "# Run from plots-shared/:\n" => "")
    s = replace(s, "(same primitives in all three languages)" => "(same primitives in Julia and R)")   # a comment written for the three scripts
    s = replace(s, r"\"/Users/[^\"]*\"" => "\"path/to/your/R-library\"")
    lesson && return lesson_script(strip(s)) * "\n"
    "# Run it from the folder that holds img/ and scripts/, with the package environment active.\n" * strip(s) * "\n"
end
# On a lesson the code opens with the code: the build-script comments (where to run it, canvas size, which batch drew it) are left out,
# and the comments that name R are put in Julia-only words. The evidence page keeps the script as it was.
function lesson_script(s)
    keep = String[]
    for l in split(s, '\n')
        occursin(r"^\s*# (?:Run it from|Run from|Julia figure:|Canvas \d|Helper for the batch|Output:)", l) && continue
        l = replace(l, r"(# x-axis title centred under the axis), as in R" => s"\1",
                       "as R's forest() does" => "as forest() does", "as R does" => "")
        push!(keep, l)
    end
    strip(join(keep, "\n"))
end

function figure_html(pid, code, lname, spec, root)
    f = "$(pid)-$(code).png"
    src = joinpath(PLOTS_SHARED, "img", code, f)
    b2 = haskey(spec, :alt)
    cap = b2 ? "$(lname): $(lowercase(spec.title))." :
        "$(lname): $(lowercase(spec.title)) of the 13 BCG trials" * (pid == "cumul-plot" ? " (running estimate and variance)" : "") * "."
    if !isfile(src)
        why = let m = joinpath(PLOTS_SHARED, "img", code, "$(pid)-$(code).MISSING.txt")
            haskey(spec, :why) && haskey(spec.why, code) ? spec.why[code] :
            isfile(m) ? strip(read(m, String)) : "the figure has not been generated yet"
        end
        return """<figure class="plotfig missing" id="fig-$(pid)-$(code)"><div class="missingbox" role="note"><strong>Not yet available in $(lname).</strong> $(esc(why))</div><figcaption>$(esc(lname)): figure not yet available.</figcaption></figure>"""
    end
    big = joinpath(BUILD, "assets", "plots", f)
    web = isfile(joinpath(BUILD, "assets", "plots", web_name(f))) ? web_name(f) : f
    alt = b2 ? "$(lname) figure, drawn with $(lname == "R" ? "R metafor" : "metafor for $(lname)"). $(spec.alt)" :
        "$(lname) figure: $(lowercase(spec.title)) for the BCG vaccine trials, drawn with $(lname == "R" ? "R metafor" : "metafor for $(lname)")."
    """<figure class="plotfig" id="fig-$(pid)-$(code)"><a href="$(root)assets/plots/$(f)"><img src="$(root)assets/plots/$(web)" alt="$(esc(alt))" loading="lazy"></a><figcaption>$(esc(cap)) Click for the full-size image.</figcaption></figure>"""
end

const COUNT_WORDS = ["one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve", "thirteen",
                     "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty", "twenty-one", "twenty-two",
                     "twenty-three", "twenty-four", "twenty-five"]
count_word(n) = n <= length(COUNT_WORDS) ? COUNT_WORDS[n] : string(n)

function plot_gallery_html(root)
    specs = all_plot_specs()
    nr = count(s -> all(c -> isfile(joinpath(PLOTS_SHARED, "img", c, "$(s.figs[1])-$(c).png")), ("r", "jl")), specs)
    io = IOBuffer()
    println(io, "<h1>Plots</h1>")
    w = count_word(length(specs)); w = uppercase(w[1:1]) * w[2:end]
    println(io, "<p>$(w) plots from R's metafor, each drawn in Julia with the same data and the same model as R metafor 5.3-4. The twelve under Start here use 13 trials of the BCG vaccine against tuberculosis; the later groups also use larger data sets where the plot needs them. Each page shows the Julia figure, the script that draws it and how to read it, with a link to a page that sets it beside the R figure. $(count_word(nr) == "one" ? "One" : uppercase(count_word(nr)[1:1]) * count_word(nr)[2:end]) of the $(length(specs)) plots are drawn in Julia; the page of any other plot says why Julia cannot draw it yet. Further plot pages (worked plot recipes from the R project) are listed under More plot pages at the bottom of this page, so the sidebar shows more pages than this gallery has tiles.</p>")
    for (gid, gtitle, gtext) in PLOT_GROUPS
        gs = [s for s in specs if plot_group(s) == gid]
        isempty(gs) && continue
        println(io, "<h2 id=\"$(gid)\">$(esc(gtitle))</h2><p>$(esc(gtext))</p><ul class=\"plotgrid\">")
        for s in gs
            tc = isfile(joinpath(PLOTS_SHARED, "img", "jl", "$(s.figs[1])-jl.png")) ? "jl" : "r"   # the port's own figure; R's only where Julia cannot draw it yet
            println(io, "<li><a href=\"$(root)plots/$(s.id).html\"><img src=\"$(root)assets/plots/$(thumb_name("$(s.figs[1])-$(tc).png"))\" alt=\"Small copy of the $(tc == "jl" ? "Julia" : "R") figure: $(esc(lowercase(s.title)))\" loading=\"lazy\"><strong>$(esc(s.title))</strong>$(tc == "jl" ? "<span>Julia: " * join(["<code>$(esc(j))</code>" for j in first(s.jl, 2)], ", ") * "</span>" : "")<span>R: <code>$(esc(s.rfun))</code></span></a></li>")
        end
        println(io, "</ul>")
    end
    println(io, "<p class=\"note\">The thumbnails are small copies of the Julia figures (R's figure where Julia cannot draw the plot yet). How each Julia function is checked against R is listed in the status table below.</p><h2 id=\"status\">Status of each plot function</h2>")
    String(take!(io))
end

# R's own page for the same plot (the metafor project site; each address checked: HTTP 200 and the page exists) and R's reference page
const PLOT_DOKU = Dict("forest" => "plots:forest_plot", "funnel" => "plots:funnel_plot_variations", "radial" => "plots:radial_plot", "labbe" => "plots:labbe_plot",
    "baujat" => "plots:baujat_plot", "qqnorm" => "plots:normal_qq_plots", "regplot" => "plots:meta_analytic_scatterplot", "cumul" => "plots:plot_of_cumulative_results",
    "influence" => "plots:plot_of_influence_diagnostics", "gosh" => "plots:gosh_plot", "forest-subgroups" => "plots:forest_plot_with_subgroups",
    "forest-multici" => "plots:forest_plot_with_multiple_cis", "forest-textpos" => "plots:forest_plot_with_textpos", "forest-superscript" => "plots:forest_plot_with_superscripts",
    "forest-grouped" => "plots:forest_plot_with_grouped_estimates", "orchard" => "plots:forest_plot_orchard_style", "caterpillar" => "plots:caterpillar_plot",
    "exact-ci" => "tips:forest_plot_with_exact_cis", "aggregated" => "tips:forest_plot_with_aggregated_values", "missing" => "tips:handling_missing_data")
function plot_r_link(s; lesson::Bool = false)
    fn = match(r"^[A-Za-z0-9._]+", string(s.rfun)).match   # the first R function named
    fn = get(Dict("aggregate" => "aggregate.escalc", "profile" => "profile.rma", "qqnorm" => "qqnorm.rma"), fn, fn)   # the help topic that documents the method
    ref = "<a href=\"https://wviechtb.github.io/metafor/reference/$(fn).html\">$(esc(fn)) in the metafor reference</a>"
    lesson && return haskey(PLOT_DOKU, s.id) ?
        "<p class=\"small r-link-line\">Wolfgang Viechtbauer's pages for this plot: <a href=\"https://www.metafor-project.org/doku.php/$(PLOT_DOKU[s.id])\">metafor project site</a> and $(ref).</p>" :
        "<p class=\"small r-link-line\">Wolfgang Viechtbauer's reference page for this function: $(ref).</p>"
    haskey(PLOT_DOKU, s.id) ?
        "<p class=\"small r-link-line\">R's own page for this plot: <a href=\"https://www.metafor-project.org/doku.php/$(PLOT_DOKU[s.id])\">metafor project site</a>; $(ref).</p>" :
        "<p class=\"small r-link-line\">R's own page for this function: $(ref). The metafor project site has no page for this plot.</p>"
end
function plot_page!(write_page!, s, exportnames, V; evidence::Bool = false)
    root = evidence ? "../../" : "../"
    io = IOBuffer()
    if evidence
        println(io, "<p class=\"crumb\"><a href=\"$(root)r-check/index.html\">R checks</a> / $(esc(s.title))</p>")
        println(io, "<h1>Figures checked against R: $(esc(s.title))</h1><p>This page is for readers who want to see the Julia figure beside R's. The lesson <a href=\"../../plots/$(s.id).html\">$(esc(s.title))</a> shows the Julia figure, the Julia code and how to read the plot. Here both figures, both scripts and the known differences are shown.</p>")
    else
        println(io, "<p class=\"crumb\"><a href=\"../plots.html\">Plots</a> / $(esc(s.title))</p>")
        println(io, "<h1>$(esc(s.title))</h1>")
        println(io, "<p class=\"check-badge\">Checked against R metafor 5.3-4 by eye, not by numbers: the Julia and R figures were put side by side and no values were extracted. <a href=\"../r-check/plots/$(s.id).html\">Details</a></p>")
    end
    println(io, "<h2 id=\"what-it-shows\">What it shows</h2><p>$(inline_html(s.shows))</p>$((isempty(s.look) || !evidence) ? "" : "<p><strong>What to look for.</strong> " * inline_html(s.look) * "</p>")$(evidence ? "<p>R function: <code>$(esc(s.rfun))</code>.</p>" : "")")
    println(io, plot_r_link(s; lesson = !evidence))
    for fg in s.figs
        sp = (title = s.title,)
        println(io, "<h2 id=\"figure$(length(s.figs) > 1 ? "-" * fg : "")\">Figure$(length(s.figs) > 1 ? ": " * replace(fg, "-" => " ") : "")</h2><div class=\"plotrow\">")
        for (code, lname, _) in (evidence ? LANGS : filter(l -> l[1] == "jl", LANGS))
            sp = haskey(s, :b2) ? s : (title = length(s.figs) > 1 ? (fg == "cumul-forest" ? "cumulative forest plot" : "cumulative plot") : s.title,)
            println(io, figure_html(fg, code, lname, sp, root))
        end
        println(io, "</div>")
    end
    langs = evidence ? LANGS : filter(l -> l[1] == "jl", LANGS)
    println(io, "<h2 id=\"code\">Code</h2><p>$(evidence ? "Each tab holds the complete script for that language." : "The complete script.") $(evidence || length(s.figs) > 1 ? "The scripts draw every figure above and nothing else." : "The script draws the figure above and nothing else.")</p>$(evidence ? "<div class=\"tabs\">" : "<div>")")
    for (i, (code, lname, _)) in enumerate(langs)
        evidence || continue
        println(io, "<input type=\"radio\" name=\"codetab\" id=\"tab-$(code)\" class=\"tab-$(code)\"$(i == 1 ? " checked" : "")><label for=\"tab-$(code)\">$(lname)</label>")
    end
    for (code, lname, _) in langs
        println(io, evidence ? "<div class=\"pane pane-$(code)\">" : "<div>")
        for fg in s.figs
            f = joinpath(PLOTS_SHARED, "scripts", code, "$(fg)-$(code).$(SCRIPT_EXT[code])")
            if isfile(f)
                length(s.figs) > 1 && println(io, "<p class=\"small\">Script for the $(replace(fg, "-" => " ")) figure.</p>")
                txt = read(f, String)
                println(io, "<pre class=\"code\"><code>$(esc(clean_script(txt; lesson = !evidence)))</code></pre>")
                # a helper file the script loads is shown too, so the code is complete
                for h in ("xlab_under_axis.jl",)
                    hf = joinpath(PLOTS_SHARED, "scripts", code, h)
                    occursin(h, txt) && isfile(hf) || continue
                    println(io, "<p class=\"small\">Helper file <code>$(h)</code>, loaded by the script above from the same folder.</p>")
                    println(io, "<pre class=\"code\"><code>$(esc(clean_script(read(hf, String); lesson = !evidence)))</code></pre>")
                end
            else
                why = haskey(s, :why) && haskey(s.why, code) ? " " * esc(s.why[code]) : " No script was written for this figure."
                println(io, "<div class=\"missingbox\" role=\"note\"><strong>Not yet available in $(lname).</strong>$(why)</div>")
            end
        end
        println(io, "</div>")
    end
    println(io, "</div>")
    if !evidence
        isempty(s.look) || println(io, "<h2 id=\"how-to-read\">How to read this</h2><p>$(inline_html(s.look))</p>")
        println(io, "<p>Julia: $(esc(V["jl"])). Figures made on $(esc(figure_dates(V, s.id; jl_only = true))).</p>")
        @goto related
    end
    println(io, "<h2 id=\"parity-note\">Parity note</h2><ul>")
    println(io, "<li>Reference: $(esc(V["r"])). Figures made on $(esc(figure_dates(V, s.id))); this page was built on $(BUILD_DATE).</li>")
    println(io, "<li>Julia: $(esc(V["jl"])).</li>")
    if haskey(s, :b2)
        println(io, "<li>Julia redraws the list of drawing steps that R makes, so fonts and marker sizes differ a little even when the content agrees.</li>")
        for d in s.diffs
            println(io, "<li><strong>Known differences.</strong> $(inline_html(d))</li>")
        end
    else
        println(io, "<li>Same data (<code>dat.bcg</code>, log risk ratio), same random-effects model fitted by REML, and the same canvas size and axis limits in Julia and R. Julia redraws the list of drawing steps that R makes, so fonts and marker sizes differ a little even when the content agrees.</li>")
        for d in s.diffs
            println(io, "<li><strong>Known difference.</strong> $(esc(d))</li>")
        end
    end
    println(io, "</ul>")
    @label related
    println(io, "<h2 id=\"related\">Related reference pages</h2><ul>")
    for n in s.jl
        n in exportnames && println(io, "<li><a href=\"$(root)reference/$(fname(n, false))\"><code>$(esc(n))</code></a></li>")
    end
    haskey(s, :b2) || ("rma_uni" in exportnames && println(io, "<li><a href=\"$(root)reference/rma_uni.html\"><code>rma_uni</code></a> (the model that is plotted)</li>"))
    println(io, "</ul>")
    if evidence
        write_page!("r-check/plots/$(s.id).html", "Figures checked against R: $(s.title)", String(take!(io)); root = root, verbatim = true)
        push!(RCHECK_PAGES, (path = "r-check/plots/$(s.id).html", title = s.title, lesson = "plots/$(s.id).html", kind = "plots", stats = nothing))
    else
        write_page!("plots/$(s.id).html", s.title, String(take!(io)); root = root, verbatim = true)
    end
end

function plot_pages!(write_page!, exportnames)
    plots_assets!()
    V = plot_versions()
    for s in all_plot_specs()
        plot_page!(write_page!, s, exportnames, V)
        plot_page!(write_page!, s, exportnames, V; evidence = true)
    end
end
