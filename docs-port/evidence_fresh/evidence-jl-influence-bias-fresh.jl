# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for the influence diagnostics and the bias tests of the Julia port, in the SAME format as
# Metafor.jl-m2/docs-port/evidence.jl (struct Ev(id, title, names, loose, rcases, julia, gaps, source; note)). NOT wired into any generator:
# the old records ("influence_family", "bias", and the influence names under "methods") are untouched. An integration owner would replace
# "influence_family" and "bias" by these 17 records and drop the names listed here from the old "methods" loose list.
#
# Every number below is read from results-jl-influence-bias.json (run-jl-influence-bias.jl, 3 December 2026) against
# oracle-jl-influence-bias.json (make-jl-influence-bias.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64). 913 R cases in all, same inputs both sides.
# Tolerance, written in the R script before the first run and never changed per case:
#   kind A (closed form, or the same algorithm on both sides): rtol 1e-9 plus atol 1e-12.
#   kind B (rma.mv fits with estimated variance components, and leave-one-out refits that re-estimate them): rtol 1e-4 plus atol 1e-6.
#   exact: names, logicals, text, ids, NA / Inf positions (NA and NaN not told apart), the error raised and its message (whitespace normalised).
# The ids end in "_fresh" because gen.jl's count_conflict has hard-coded branches for some old ids; the new ids avoid them.
# Compared domain: every element of R's result list EXCEPT bookkeeping elements the port does not keep and that print methods use:
#   regtest: fit, ret.fit;  cumul: data, ids, slab.null, level, measure, test;  influence: ids, not.na.   (named in each record's note)

struct Ev
    id::String
    title::String
    names::Vector{String}
    loose::Vector{String}
    rcases::String
    julia::String
    gaps::String
    source::String
    note::String
end
Ev(id, title, names, loose, rcases, julia, gaps, source; note="") = Ev(id, title, names, loose, rcases, julia, gaps, source, note)

const TOLTXT = "rtol 1e-9 (plus atol 1e-12) for closed-form values; rtol 1e-4 (plus atol 1e-6) only for rma.mv fits with estimated variance components and re-estimating refits"
const SRC = "fresh run 3 Dec 2026: planning/w5/jl-influence-bias/results-jl-influence-bias.json"
const MODELS_INFL = "rma.uni (FE, DL, REML, ML, moderators, knha, unweighted; bcg, hackshaw1998, molloy2014; NA rows, k = 1, 2, 3, ties, large heterogeneity), rma.mh and rma.peto (OR, RR, RD, zero cells), rma.mv (konstantopoulos2011, fixed and estimated variance components)"
const NOTE_INFL = "Scope: " * MODELS_INFL * "; na.action na.omit, na.exclude, na.pass and na.fail. The port returns an R logical (is.infl, inf flags) as 0/1; the truth values agree in every compared element. Cluster ids, orders and slab are compared as text. Not covered: rma.ls and rma.glmm fits, rma.mv with random slopes or structured covariances, progbar, plot data (plot_infl, plot_cumul are separate groups), x86-64."

const EVIDENCE_FRESH = Ev[
    Ev("infl_hatvalues_fresh", "hatvalues", ["hatvalues"], String[],
       "50 (fresh R 5.3-4 calls, type diagonal and matrix, rma.uni, rma.mv; 9 of them are R errors); " * TOLTXT,
       "41 of 50 matched (fresh run): 40 of 41 successes within tolerance (largest relative gap among them 1.4e-9 over all influence and bias values with |R| >= 1e-3, largest absolute gap 7.2e-11); 1 of 9 R errors reproduced with R's exact message.",
       "9 cases. (1) rma.mh and rma.peto, 6 cases: R stops with \"no applicable method for 'hatvalues' applied to an object of class \"c('rma.mh', 'rma')\"\"; the port stops too, with \"Method not available for objects of class \"rma.mh\".\" (text differs). (2) type = \"foo\", 2 cases: R's message has curly double quotes (“diagonal”, “matrix”), the port's has straight single quotes. (3) 1 numeric: type = \"matrix\", rma(mods = ~ ablat + year) on bcg, element 108: R -1.35454466002845e-5, port -1.3545445455965852e-5 (absolute 1.1e-12 against atol 1e-12; largest absolute gap in the case 2.1e-12).",
       SRC, note = NOTE_INFL),
    Ev("infl_weights_fresh", "weights (rma.uni, rma.mh, rma.peto)", ["weights"], String[],
       "37 (fresh R 5.3-4 calls, type diagonal and matrix; 2 of them are R errors); " * TOLTXT,
       "36 of 37 matched (fresh run): 35 of 35 successes within tolerance, 1 of 2 R errors reproduced with R's exact message.",
       "1 case: type = \"foo\": R's message has curly double quotes, the port's has straight single quotes.",
       SRC, note = NOTE_INFL),
    Ev("infl_rstandard_fresh", "rstandard", ["rstandard"], String[],
       "52 (fresh R 5.3-4 calls, type marginal and conditional, digits, na.action; rma.uni, rma.mh, rma.peto, rma.mv with and without cluster; 4 of them are R errors; 4 printed tables); " * TOLTXT,
       "46 of 52 matched (fresh run): 44 of 48 successes within tolerance; printed text equal in 0 of 4 printed calls (see gaps); 2 of 4 R errors reproduced with R's exact message.",
       "6 cases. (1) Printed text, 4 cases (bcg REML, bcg with ablat, rma.mh, rma.peto): R prints a table (columns resid se z); the port prints a Julia dictionary (\"Dict{String, Any} with 5 entries\"). The values in those 4 cases match. (2) na.action = na.fail on a model without missing values: R 5.3.4 stops with \"object 'out' not found\" (an R fault in that path); the port returns the result. (3) type = \"foo\": curly double quotes in R, straight single quotes in the port.",
       SRC, note = NOTE_INFL),
    Ev("infl_rstudent_fresh", "rstudent", ["rstudent"], String[],
       "40 (fresh R 5.3-4 calls, digits, na.action; rma.uni, rma.mh, rma.peto, rma.mv reestimate TRUE and FALSE with and without cluster; 3 of them are R errors; 2 printed tables); " * TOLTXT,
       "36 of 40 matched (fresh run): 35 of 37 successes within tolerance (rma.mv with estimated components and re-estimation within the kind B tolerance); 1 of 3 R errors reproduced with R's exact message.",
       "4 cases. (1) Printed text, 2 cases (bcg REML, bcg with ablat): R prints a table, the port prints a Julia dictionary; values match. (2) na.action = na.fail: R 5.3.4 stops with \"object 'out' not found\" for a model without missing values (the port returns the result) and for a model with missing values (the port stops with \"Missing values in results.\").",
       SRC, note = NOTE_INFL),
    Ev("infl_cooks_distance_fresh", "cooks.distance", ["cooks_distance"], String[],
       "39 (fresh R 5.3-4 calls, btt, na.action, cluster; rma.uni, rma.mh, rma.peto, rma.mv; 9 of them are R errors); " * TOLTXT,
       "28 of 39 matched (fresh run): 26 of 30 successes within tolerance; 2 of 9 R errors reproduced with R's exact message.",
       "11 cases. (1) rma.mh and rma.peto, 6 cases: R has no method (\"no applicable method for 'cooks.distance' ...\"); the port stops with its own text. (2) na.fail, 1 case: R \"object 'out' not found\", port \"Missing values in results.\". (3) 4 numeric cases above rtol 1e-9, largest relative gap 2.4e-9 (absolute 1.5e-10): bcg rma(mods = ~ ablat + year) (case 058); rma.mv with fixed sigma2 = (0.06, 0.03), mods = ~ year, reestimate = FALSE, three variants (default, cluster = district, btt = 2).",
       SRC, note = NOTE_INFL),
    Ev("infl_dfbetas_fresh", "dfbetas", ["dfbetas"], String[],
       "35 (fresh R 5.3-4 calls, na.action, cluster; rma.uni, rma.mh, rma.peto, rma.mv; 8 of them are R errors); " * TOLTXT,
       "26 of 35 matched (fresh run): 25 of 27 successes within tolerance; 1 of 8 R errors reproduced with R's exact message.",
       "9 cases. (1) rma.mh and rma.peto, 6 cases: R has no method; the port stops with its own text. (2) na.fail, 1 case: R \"object 'out' not found\", port \"Missing values in results.\". (3) 2 numeric cases above rtol 1e-9, largest relative gap 8.9e-9 (absolute 6.8e-11): rma.mv with fixed sigma2 = (0.06, 0.03), mods = ~ year, reestimate = FALSE, default and cluster = district.",
       SRC, note = NOTE_INFL),
    Ev("infl_influence_fresh", "influence (and print of influence results)", ["influence"], String[],
       "34 (fresh R 5.3-4 calls, btt, na.action; rma.uni, rma.mh, rma.peto, rma.mv; 10 of them are R errors; 4 printed outputs); " * TOLTXT,
       "23 of 34 matched (fresh run): 22 of 24 successes within tolerance; printed text equal in 4 of 4 printed calls; 1 of 10 R errors reproduced with R's exact message.",
       "11 cases. (1) rma.mh, rma.peto (6) and rma.mv (1): R has no method; the port stops with its own text. (2) na.fail, 2 cases: R \"object 'out' not found\"; the port returns a result (no missing values) or stops with \"Missing values in results.\". (3) 2 numeric cases: bcg rma(mods = ~ ablat + year), default and btt = 2, dffits[11]: R -0.00299499203638625, port -0.002994992176718607 (relative 4.7e-8, absolute 1.4e-10).",
       SRC, note = NOTE_INFL * " Elements ids and not.na of R's result are not compared."),
    Ev("infl_leave1out_fresh", "leave1out", ["leave1out"], String[],
       "37 (fresh R 5.3-4 calls, transf, digits, cluster, na.action; rma.uni, rma.mh, rma.peto; 3 of them are R errors; 4 printed tables); " * TOLTXT,
       "32 of 37 matched (fresh run): 30 of 34 successes within tolerance (printed text equal in 0 of 4 printed tables), 2 of 3 R errors with R's exact message.",
       "5 cases. (1) Printed text, 4 of 4 printed tables (bcg REML, hackshaw REML, rma.mh, rma.peto): the port's table lacks the last columns (I2 and H2 for rma.uni, H2 for rma.mh and rma.peto); the values match. (2) rma.mv: R has no method, the port stops with its own text (1 case).",
       SRC, note = NOTE_INFL),
    Ev("infl_cumul_fresh", "cumul", ["cumul"], String[],
       "34 (fresh R 5.3-4 calls, order, transf, decreasing, collapse, digits, na.action; rma.uni, rma.mh, rma.peto; 4 of them are R errors; 4 printed tables); " * TOLTXT,
       "29 of 34 matched (fresh run): 26 of 30 successes within tolerance (printed text equal in 0 of 4 printed tables; largest relative gap among cumul values 4.9e-11), 3 of 4 R errors with R's exact message.",
       "5 cases. (1) Printed text, 4 of 4 printed tables: the port's table lacks the last columns (I2 and H2 for rma.uni, H2 for rma.mh and rma.peto); the values match. (2) rma.mv: R has no method, the port stops with its own text (1 case).",
       SRC, note = NOTE_INFL * " Elements data, ids, slab.null, level, measure and test of R's result are not compared (the port does not keep data, level, measure and test in the result; order is returned as text)."),
    Ev("bias_regtest_fresh", "regtest", ["regtest"], String[],
       "149 (fresh R 5.3-4 calls, model rma and lm, predictors sei, vi, ni, ninv, sqrtni, sqrtninv, level, digits; model and vector forms; 18 of them are R errors; 4 printed outputs); " * TOLTXT,
       "145 of 149 matched (fresh run): 130 successes compared on zval, pval, dfs, ddf, method, model, predictor, est, ci.lb, ci.ub (within tolerance); printed text equal in 4 of 4; 15 of 18 R errors reproduced with R's exact message.",
       "4 cases. (1) model = \"lm\", k = 2: R returns a result; the port stops with DomainError (TDist: nu > 0 not satisfied). (2) model = \"lm\" with a zero sampling variance: R \"NA/NaN/Inf in 'x'\", port \"matrix contains Infs or NaNs\". (3) predictor = \"foo\" and model = \"foo\": curly double quotes in R, curly single quotes in the port. NOT COMPARED in any case: the element fit (the fitted meta-regression) and the flag ret.fit, which the port does not keep (documented in its source).",
       SRC, note = "Models: rma.uni on bcg, hackshaw1998, molloy2014 (FE, DL, REML, ML; moderators), rma.mh, rma.peto, rma.mv; vectors with vi or sei. The port's regtest needs ni as an argument (rma_uni does not keep it): the run passes the data set's ni. R's rma(..., ni = ) keeps it in the model."),
    Ev("bias_ranktest_fresh", "ranktest", ["ranktest"], String[],
       "55 (fresh R 5.3-4 calls, model and vector forms, exact TRUE and FALSE, digits, ties, k = 1, 2, 3; 12 of them are R errors; 2 printed outputs); " * TOLTXT,
       "55 of 55 matched (fresh run): 43 successes within tolerance, printed text equal in 2 of 2, 12 of 12 R errors reproduced with R's exact message.",
       "none",
       SRC, note = "Ties in yi and vi were included (R warns that the exact p-value cannot be computed); presence of warnings agreed except as listed in the report. Models as for regtest."),
    Ev("bias_fsn_fresh", "fsn", ["fsn"], String[],
       "97 (fresh R 5.3-4 calls, types Rosenthal, Orwin, Rosenberg and General, alpha, target, exact, model and vector forms; 23 of them are R errors; 1 printed output); " * TOLTXT,
       "97 of 97 matched (fresh run): 74 successes within tolerance, printed text equal in 1 of 1, 23 of 23 R errors reproduced with R's exact message.",
       "none",
       SRC, note = "Models as for regtest. General with method REML/ML on the bcg and hackshaw data. Not covered: the weighted option, the iteration controls (rel.tol, maxint) and subset/data arguments."),
    Ev("bias_tes_fresh", "tes", ["tes"], String[],
       "91 (fresh R 5.3-4 calls, alternatives, H0, alpha, test chi2, binom and exact, tau2, theta, digits; model and vector forms; 4 of them are R errors; 2 printed outputs); " * TOLTXT,
       "82 of 91 matched (fresh run): 81 successes within tolerance, printed text equal in 2 of 2, 1 of 4 R errors reproduced with R's exact message.",
       "9 cases. (1) digits = 2: R accepts it; the port stops (MethodError: tes() has no keyword digits), 6 cases. (2) A data set with a zero sampling variance: R stops with \"missing value where TRUE/FALSE needed\" (port returns a result) and with \"Could not integrate over density in study 2.\" (port: \"non-finite function value\"). (3) alternative = \"foo\": curly double quotes in R, curly single quotes in the port.",
       SRC, note = "test = \"exact\" was not run on hackshaw1998 (k = 37): the first run of that call did not finish in R within several minutes."),
    Ev("bias_trimfill_fresh", "trimfill", ["trimfill"], String[],
       "80 (fresh R 5.3-4 calls, estimators L0, R0, Q0, side left and right, maxiter, ilim; model forms, plus 18 calls on a vector; 32 of them are R errors); " * TOLTXT,
       "60 of 80 matched (fresh run): compared on k0, se.k0, side, k0.est, p.k0, k.all, fill, ids, the filled yi and vi, beta, se, zval, pval, ci.lb, ci.ub, tau2, QE, I2, H2 in 48 successes (within tolerance); 12 of 32 R errors reproduced with R's exact message.",
       "20 cases. (1) trimfill(yi, vi = vi) and trimfill(yi, sei = sei) on a numeric vector, 18 cases: R 5.3.4 has no such method (\"no applicable method for 'trimfill' applied to an object of class \"c('double', 'numeric')\"\"); the port stops with an internal KeyError (\"key nothing not found\"). (2) estimator = \"foo\" and side = \"foo\": curly double quotes in R, curly single quotes in the port.",
       SRC, note = "Not covered: verbose, models with moderators beyond the R error they give (compared), printing of the result. A model with missing values was run (R error cases and results compared)."),
    Ev("bias_hc_fresh", "hc", ["hc"], String[],
       "30 (fresh R 5.3-4 calls, transf exp, methods FE, DL, REML, ML; moderator models and rma.mh, rma.peto (R errors); 10 of them are R errors; 2 printed outputs); " * TOLTXT,
       "29 of 30 matched (fresh run): 20 successes within tolerance, printed text equal in 2 of 2, 9 of 10 R errors reproduced with R's exact message.",
       "1 case: transf = exp with targs = list(1): R \"2 arguments passed to 'exp' which requires 1\"; the port stops with a MethodError (exp does not take keyword arguments).",
       SRC, note = "Not covered: the control argument."),
    Ev("bias_hettest_fresh", "hettest", ["hettest"], String[],
       "42 (fresh R 5.3-4 calls, boot = FALSE, test score and LRT, method REML, ML and DL; 13 of them are R errors; 2 printed outputs); " * TOLTXT,
       "40 of 42 matched (fresh run): 27 successes within tolerance, printed text equal in 2 of 2, 13 of 13 R errors reproduced with R's exact message.",
       "2 cases, both k = 2 (yi = (0.3, 0.5), vi = (0.04, 0.09)), FE and REML: statistic R 0.249630177514793, port 0.2631702759007038 (relative 5.4e-2); p-value R 0.617335601263601, port 0.607950450806247. Minimal reproduction: hettest(rma(c(.3, .5), c(.04, .09)), boot = FALSE) in R; hettest(rma_uni([0.3, 0.5], [0.04, 0.09]; method = \"REML\"); boot = false) in Julia.",
       SRC, note = "boot = TRUE (bootstrap p-value, needs R's random numbers) was not run. R gave a warning in 5 cases where the port did not."),
    Ev("bias_vif_fresh", "vif", ["vif"], String[],
       "11 (fresh R 5.3-4 calls, btt, table, rma.uni with two moderators, rma.mv with fixed and estimated components; 4 of them are R errors; 1 printed output); " * TOLTXT,
       "11 of 11 matched (fresh run): 7 successes compared on vifs, names, spec, coefname, m, sif, bttspec and the table estimates and standard errors within tolerance (rma.mv with estimated components within kind B), printed text equal in 1 of 1, 4 of 4 R errors reproduced with R's exact message.",
       "none",
       SRC, note = "Not covered: reestimate = TRUE and sim = TRUE (not ported), rma.ls and att."),
]
