# Cheat sheet: metafor in R and Julia

The 60 most used metafor calls, with the R call next to the Julia call. This Julia package follows the R package **metafor** by Wolfgang Viechtbauer: the functions, their arguments and their printed output are modelled on metafor, so most of what you know from metafor carries over. Please cite metafor (Viechtbauer, 2010, *Journal of Statistical Software*, 36(3), 1-48, https://doi.org/10.18637/jss.v036.i03) when you use these methods.

**How this page was checked.** Every call in the tables was run on the made-up data below in R metafor 5.3-4 (R 4.6.0) and in
Julia, on 2026-11-28. The last column says what was compared: *same numbers* means every number the Julia call
printed agrees with R's printout after rounding to the digits shown; a note number means the comparison used
named fields because the printout differs (see the notes under each table); *runs* means a plot call that ran
without error (plots are not compared number by number).

## How names change from R

- **Dots become underscores.** `rma.mv` is `rma_mv`, `cooks.distance` is `cooks_distance`, and arguments
  follow the same rule: `var.names` is `var_names`, `ilab.xpos` is `ilab_xpos`, `tau2.levels` is
  `tau2_levels`.
- **Keywords after a semicolon.** Arguments other than the leading data vectors are keyword arguments:
  `rma(es.yi, es.vi; method="DL")`. In `escalc` the measure comes first: `escalc("RR"; ai=..., ...)`.
- **Columns are vectors.** Pass `es.yi` rather than a column name. Formulas are strings and look up their
  variables in `data=` (a `NamedTuple` or `Dict`): `mods="~ x + grp", data=dat`.
- **Reserved words get an underscore.** `struct` is `struct_`.
- **Functions as arguments.** `transf = exp` becomes `transf=exp`.
- **Vectors.** `c(10, 40)` becomes `[10, 40]`; `NA` becomes `NaN` (for example `sigma2=[0, NaN]`). A contrast
  matrix row is written `[1 -1 0]`.
- **Printing.** `display(x)` shows R's layout for most results. For some result types use
  `print(rtext(x))`; the notes below say which.

## The data used on this page

All numbers are invented. Twelve two-group studies (`dat`), their log risk ratios (`es`), a few fitted models, and a second small data set (`mv`) with two outcomes per study.

```julia
using Metafor

dat = (
    study = collect(1:12),
    ai   = [6, 14, 20, 9, 8, 30, 4, 18, 22, 3, 25, 11],
    n1i  = [100, 80, 150, 120, 60, 200, 90, 110, 160, 70, 140, 95],
    ci   = [18, 12, 25, 20, 9, 38, 15, 16, 30, 12, 21, 17],
    n2i  = [100, 85, 150, 115, 65, 210, 90, 105, 155, 75, 140, 100],
    m1i  = [24.1, 22.8, 26.5, 23.0, 21.7, 27.9, 22.4, 25.3, 26.1, 21.9, 24.8, 23.6],
    sd1i = [4.2, 3.9, 5.1, 4.4, 3.6, 5.5, 4.0, 4.8, 5.0, 3.7, 4.5, 4.1],
    m2i  = [22.0, 22.1, 23.9, 21.2, 21.5, 24.0, 21.0, 23.8, 23.5, 21.6, 22.9, 22.4],
    sd2i = [4.0, 4.1, 4.9, 4.3, 3.8, 5.2, 4.2, 4.6, 4.8, 3.9, 4.4, 4.0],
    ri   = [0.32, 0.15, 0.41, 0.27, 0.05, 0.48, 0.22, 0.36, 0.30, 0.10, 0.39, 0.25],
    t1i  = [250, 200, 380, 300, 150, 520, 230, 270, 400, 180, 350, 240],
    t2i  = [260, 210, 370, 290, 160, 540, 225, 265, 390, 185, 345, 250],
    x    = [12, 25, 8, 30, 45, 5, 38, 20, 15, 50, 10, 28],
    grp  = repeat(["A", "B", "C"], 4),
)
es    = escalc("RR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat)
res   = rma(es.yi, es.vi)
res_x = rma(es.yi, es.vi; mods="~ x", data=dat)
res_g = rma(es.yi, es.vi; mods="~ grp - 1", data=dat)
full  = rma(es.yi, es.vi; mods="~ x + grp", data=dat, method="ML")
red   = rma(es.yi, es.vi; mods="~ x", data=dat, method="ML")
mv = (
    study   = repeat(1:8, inner=2),
    esid    = collect(1:16),
    outcome = repeat(["growth", "survival"], 8),
    yi = [0.35, 0.12, 0.52, 0.30, 0.10, -0.05, 0.61, 0.44, 0.28, 0.20, 0.45, 0.05, 0.70, 0.51, 0.22, 0.18],
    vi = [0.030, 0.045, 0.025, 0.040, 0.050, 0.060, 0.020, 0.035, 0.040, 0.050, 0.030, 0.045, 0.022, 0.030, 0.035, 0.040],
)
V      = vcalc(mv.vi, mv.study; obs=mv.esid, rho=0.6)
res_mv = rma_mv(mv.yi, V; random="~ 1 | study/esid", data=mv)
```

The same objects in R:

```r
dat <- data.frame(
  study = 1:12,
  ai   = c(6, 14, 20, 9, 8, 30, 4, 18, 22, 3, 25, 11),
  n1i  = c(100, 80, 150, 120, 60, 200, 90, 110, 160, 70, 140, 95),
  ci   = c(18, 12, 25, 20, 9, 38, 15, 16, 30, 12, 21, 17),
  n2i  = c(100, 85, 150, 115, 65, 210, 90, 105, 155, 75, 140, 100),
  m1i  = c(24.1, 22.8, 26.5, 23.0, 21.7, 27.9, 22.4, 25.3, 26.1, 21.9, 24.8, 23.6),
  sd1i = c(4.2, 3.9, 5.1, 4.4, 3.6, 5.5, 4.0, 4.8, 5.0, 3.7, 4.5, 4.1),
  m2i  = c(22.0, 22.1, 23.9, 21.2, 21.5, 24.0, 21.0, 23.8, 23.5, 21.6, 22.9, 22.4),
  sd2i = c(4.0, 4.1, 4.9, 4.3, 3.8, 5.2, 4.2, 4.6, 4.8, 3.9, 4.4, 4.0),
  ri   = c(0.32, 0.15, 0.41, 0.27, 0.05, 0.48, 0.22, 0.36, 0.30, 0.10, 0.39, 0.25),
  t1i  = c(250, 200, 380, 300, 150, 520, 230, 270, 400, 180, 350, 240),
  t2i  = c(260, 210, 370, 290, 160, 540, 225, 265, 390, 185, 345, 250),
  x    = c(12, 25, 8, 30, 45, 5, 38, 20, 15, 50, 10, 28),
  grp  = rep(c("A", "B", "C"), 4))
es    <- escalc(measure = "RR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)
res   <- rma(yi, vi, data = es)
res_x <- rma(yi, vi, mods = ~ x, data = es)
res_g <- rma(yi, vi, mods = ~ grp - 1, data = es)
full  <- rma(yi, vi, mods = ~ x + grp, data = es, method = "ML")
red   <- rma(yi, vi, mods = ~ x, data = es, method = "ML")
mv <- data.frame(
  study   = rep(1:8, each = 2),
  esid    = 1:16,
  outcome = rep(c("growth", "survival"), 8),
  yi = c(0.35, 0.12, 0.52, 0.30, 0.10, -0.05, 0.61, 0.44, 0.28, 0.20, 0.45, 0.05, 0.70, 0.51, 0.22, 0.18),
  vi = c(0.030, 0.045, 0.025, 0.040, 0.050, 0.060, 0.020, 0.035, 0.040, 0.050, 0.030, 0.045, 0.022, 0.030, 0.035, 0.040))
V      <- vcalc(vi, cluster = study, obs = esid, rho = 0.6, data = mv)
res_mv <- rma.mv(yi, V, random = ~ 1 | study/esid, data = mv)
```

## Effect sizes

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| Log risk ratio | `escalc(measure = "RR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)` | `escalc("RR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat)` | same numbers (note 1) |
| Log odds ratio | `escalc(measure = "OR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)` | `escalc("OR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat)` | same numbers |
| Risk difference | `escalc(measure = "RD", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)` | `escalc("RD"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat)` | same numbers |
| Standardised mean difference (Hedges' g) | `escalc(measure = "SMD", m1i = m1i, sd1i = sd1i, n1i = n1i, m2i = m2i, sd2i = sd2i, n2i = n2i, data = dat)` | `escalc("SMD"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dat)` | same numbers |
| Raw mean difference | `escalc(measure = "MD", m1i = m1i, sd1i = sd1i, n1i = n1i, m2i = m2i, sd2i = sd2i, n2i = n2i, data = dat)` | `escalc("MD"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dat)` | same numbers |
| Log response ratio | `escalc(measure = "ROM", m1i = m1i, sd1i = sd1i, n1i = n1i, m2i = m2i, sd2i = sd2i, n2i = n2i, data = dat)` | `escalc("ROM"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dat)` | same numbers |
| Fisher's z-transformed correlation | `escalc(measure = "ZCOR", ri = ri, ni = n1i, data = dat)` | `escalc("ZCOR"; ri=:ri, ni=:n1i, data=dat)` | same numbers |
| Raw correlation | `escalc(measure = "COR", ri = ri, ni = n1i, data = dat)` | `escalc("COR"; ri=:ri, ni=:n1i, data=dat)` | same numbers |
| Logit of a proportion | `escalc(measure = "PLO", xi = ai, ni = n1i, data = dat)` | `escalc("PLO"; xi=:ai, ni=:n1i, data=dat)` | same numbers |
| Log incidence rate ratio | `escalc(measure = "IRR", x1i = ai, t1i = t1i, x2i = ci, t2i = t2i, data = dat)` | `escalc("IRR"; x1i=:ai, t1i=:t1i, x2i=:ci, t2i=:t2i, data=dat)` | same numbers |
| Confidence interval for each study | `summary(es)` | `summary(es)` | same numbers |

Notes:

1. Columns of `data` are named with symbols (`ai=:ai`); `data` is a `NamedTuple` or `Dict`. As in R, the result is the data with `yi` and `vi` added. The measure is the first, positional argument.


## Fitting models

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| Random effects, REML (the default) | `rma(yi, vi, data = es)` | `rma(es.yi, es.vi)` | same numbers |
| Equal effects (common effect) | `rma(yi, vi, data = es, method = "EE")` | `rma(es.yi, es.vi; method="EE")` | same numbers |
| DerSimonian and Laird | `rma(yi, vi, data = es, method = "DL")` | `rma(es.yi, es.vi; method="DL")` | same numbers |
| Hunter and Schmidt | `rma(yi, vi, data = es, method = "HS")` | `rma(es.yi, es.vi; method="HS")` | same numbers |
| Sidik and Jonkman | `rma(yi, vi, data = es, method = "SJ")` | `rma(es.yi, es.vi; method="SJ")` | same numbers |
| Maximum likelihood | `rma(yi, vi, data = es, method = "ML")` | `rma(es.yi, es.vi; method="ML")` | same numbers |
| Empirical Bayes | `rma(yi, vi, data = es, method = "EB")` | `rma(es.yi, es.vi; method="EB")` | same numbers |
| Paule and Mandel | `rma(yi, vi, data = es, method = "PM")` | `rma(es.yi, es.vi; method="PM")` | same numbers |
| Knapp and Hartung adjustment | `rma(yi, vi, data = es, test = "knha")` | `rma(es.yi, es.vi; test="knha")` | same numbers |
| 90% intervals instead of 95% | `rma(yi, vi, data = es, level = 90)` | `rma(es.yi, es.vi; level=90)` | same numbers |
| Effect sizes computed inside rma | `rma(measure = "RR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)` | `rma(; measure="RR", ai=dat.ai, n1i=dat.n1i, ci=dat.ci, n2i=dat.n2i)` | same numbers |
| Mantel and Haenszel | `rma.mh(measure = "OR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)` | `rma_mh(; measure="OR", ai=dat.ai, n1i=dat.n1i, ci=dat.ci, n2i=dat.n2i)` | same numbers (note 1) |
| Peto's method | `rma.peto(ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)` | `rma_peto(; ai=dat.ai, n1i=dat.n1i, ci=dat.ci, n2i=dat.n2i)` | same numbers |

Notes:

1. `display()` shows the raw result; `print(rtext(x))` gives R's layout, and that is what was compared. The same holds for the next row.


## Moderators

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| One continuous moderator | `rma(yi, vi, mods = ~ x, data = es)` | `rma(es.yi, es.vi; mods="~ x", data=dat)` | same numbers |
| A categorical moderator | `rma(yi, vi, mods = ~ grp, data = es)` | `rma(es.yi, es.vi; mods="~ grp", data=dat)` | same numbers |
| One mean per group (no intercept) | `rma(yi, vi, mods = ~ grp - 1, data = es)` | `rma(es.yi, es.vi; mods="~ grp - 1", data=dat)` | same numbers |
| Interaction | `rma(yi, vi, mods = ~ x * grp, data = es)` | `rma(es.yi, es.vi; mods="~ x * grp", data=dat)` | same numbers |
| Moderators as a matrix | `rma(yi, vi, mods = cbind(x), data = es)` | `rma(es.yi, es.vi; mods=reshape(dat.x, :, 1))` | same numbers |
| Location-scale model | `rma(yi, vi, scale = ~ x, data = es)` | `rma(es.yi, es.vi; scale="~ x", data=dat)` | same numbers (note 1) |
| Test some coefficients (Wald test) | `anova(full, btt = 3:4)` | `anova(full; btt=3:4)` | same numbers |
| Compare two nested models (likelihood ratio test) | `anova(full, red)` | `anova(full, red)` | same numbers (note 2) |
| Linear contrast of coefficients | `anova(res_g, X = c(1, -1, 0))` | `anova(res_g; X=[1 -1 0])` | same numbers (note 3) |

Notes:

1. Use `print(rtext(x))` for R's layout.
2. Use `print(rtext(x))` for R's layout.
3. Use `print(rtext(x))` for R's layout. `X` is a row matrix, `[1 -1 0]`.


## Results

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| Coefficients | `coef(res_x)` | `coef(res_x)` | same numbers |
| Variance-covariance matrix of the coefficients | `vcov(res_x)` | `vcov(res_x)` | same numbers |
| Confidence intervals for tau^2, tau, I^2, H^2 | `confint(res)` | `confint(res)` | same numbers |
| Pooled estimate with prediction interval | `predict(res)` | `predict(res)` | same numbers |
| Back-transform (log ratio to ratio) | `predict(res, transf = exp)` | `predict(res; transf=exp)` | same numbers |
| Predicted effect at chosen moderator values | `predict(res_x, newmods = c(10, 40))` | `predict(res_x; newmods=[10, 40])` | same numbers |
| Fit statistics (logLik, AIC, BIC) | `fitstats(res)` | `fitstats(res)` | same numbers |
| Study weights (%) | `weights(res)` | `weights(res)` | same numbers (note 1) |
| Best linear unbiased predictions | `blup(res)` | `blup(res)` | same numbers |
| Standardised residuals | `rstandard(res)` | `rstandard(res)` | same numbers (note 2) |

Notes:

1. Returns a plain vector without study names.
2. Returns a dictionary with `"resid"`, `"se"` and `"z"`; these were compared. The same holds for `rstudent`.


## Plots

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| Forest plot | `forest(res)` | `forest(res)` | runs (note 1) |
| Funnel plot | `funnel(res)` | `funnel(res)` | runs (note 2) |
| Bubble plot for a meta-regression | `regplot(res_x)` | `regplot(res_x)` | runs (note 3) |

Notes:

1. Drawing needs CairoMakie; without it the call returns the plot layout as a named tuple, which is the form that was run here.
2. As for the forest plot.
3. As for the forest plot.


## Diagnostics

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| Leave-one-out analysis | `leave1out(res)` | `leave1out(res)` | same numbers (note 1) |
| Influence diagnostics | `influence(res)` | `influence(res)` | same numbers (note 2) |
| Cook's distances | `cooks.distance(res)` | `cooks_distance(res)` | same numbers |
| Studentised deleted residuals | `rstudent(res)` | `rstudent(res)` | same numbers |
| Cumulative meta-analysis | `cumul(res)` | `cumul(res)` | same numbers (note 3) |

Notes:

1. The printout always uses four decimals and wraps the wide table.
2. Returns a dictionary; `influence(res)["inf"]` holds R's table columns (`"rstudent"`, `"cook.d"`, `"hat"`, ...), which were compared.
3. Returns a dictionary (keys `"estimate"`, `"se"`, `"pval"`, `"ci.lb"`, `"tau2"`, `"I2"` and so on); these were compared.


## Small-study effects and publication bias

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| Egger-type regression test | `regtest(res)` | `regtest(res)` | same numbers (note 1) |
| Rank correlation test | `ranktest(res)` | `ranktest(res)` | same numbers |
| Trim and fill | `trimfill(res)` | `trimfill(res)` | same numbers (note 2) |
| Fail-safe N | `fsn(yi, vi, data = es)` | `fsn(es.yi; vi=es.vi)` | same numbers (note 3) |

Notes:

1. Returns a dictionary: `rt["zval"]`, `rt["pval"]`, `rt["est"]`; these were compared.
2. Returns a dictionary: `tf["k0"]`, `tf["se.k0"]` and the refitted model `tf["fit"]`; these were compared.
3. `vi` is a keyword argument. Returns a dictionary: `f["fsnum"]`, `f["pval"]`.


## Several effects per study

| Task | R | Julia | Check |
|:---|:---|:---|:---|
| Effects nested in studies (multilevel) | `rma.mv(yi, vi, random = ~ 1 \| study/esid, data = mv)` | `rma_mv(mv.yi, mv.vi; random="~ 1 \| study/esid", data=mv)` | same numbers (note 1) |
| Two outcomes per study (bivariate, unstructured) | `rma.mv(yi, vi, mods = ~ outcome - 1, random = ~ outcome \| study, struct = "UN", data = mv)` | `rma_mv(mv.yi, mv.vi; mods="~ outcome - 1", random="~ outcome \| study", struct_="UN", data=mv)` | same numbers (note 2) |
| Covariances from a shared control group | `vcalc(vi, cluster = study, obs = esid, rho = 0.6, data = mv)` | `vcalc(mv.vi, mv.study; obs=mv.esid, rho=0.6)` | same numbers (note 3) |
| Multilevel model with that covariance matrix | `rma.mv(yi, V, random = ~ 1 \| study/esid, data = mv)` | `rma_mv(mv.yi, V; random="~ 1 \| study/esid", data=mv)` | same numbers (note 4) |
| Cluster-robust standard errors | `robust(res_mv, cluster = study)` | `robust(res_mv, mv.study)` | same numbers (note 5) |

Notes:

1. `display()` of an `rma_mv` fit shows a one-line summary, not R's table. Read `.sigma2`, `.beta`, `.se`, `.pval`, `.ci_lb` and `.ci_ub`; these were compared.
2. `struct` is a reserved word in Julia, so the argument is `struct_`. Same printing note as the multilevel model.
3. The cluster is the second positional argument; the sum of all entries was compared.
4. Same printing note as the multilevel model.
5. The cluster variable is the second positional argument. Same printing note as the multilevel model.

## Not on this sheet

The sheet covers the calls most people use first. Many more metafor functions are available (for example
`selmodel`, `permutest`, `profile`, `gosh`, `matreg` and the `transf_*` helpers); see the reference pages of
this site, which also list known differences from R. The tutorials show these calls in a full analysis with a
plain-language reading of every result.

