# Several effects per study with rma.mv

In ecology one study often gives several effect sizes: several species, sites, years or response variables.
Effects from the same study are not independent: they share methods, observers and often a control group.
Treating them as independent studies makes the pooled estimate look more precise than it is. This tutorial
fits a multilevel model with `rma_mv` (R: `rma.mv`), splits the heterogeneity into levels, accounts for a
shared control group with `vcalc`, and adds cluster-robust inference with `robust`.

This Julia package follows the R package **metafor** by Wolfgang Viechtbauer: the functions, their arguments and their printed output are modelled on metafor, so most of what you know from metafor carries over. Please cite metafor (Viechtbauer, 2010, *Journal of Statistical Software*, 36(3), 1-48, https://doi.org/10.18637/jss.v036.i03) when you use these methods.

Every code block on this page was run, in order, in one Julia session started with `julia --project=.` in the project folder. The package is not registered yet, so run it from a copy of the project folder the same way. Copy the blocks into one file and `include` it, or paste them one by one into the Julia REPL.

## How the numbers were checked

All data on this page are made up. Each step was also run in R metafor 5.3-4 (R 4.6.0), and under every Julia result you will find the R code and R's own output. A short *Check against R* line says whether the printed numbers agree after rounding to the digits shown. Checked on 2026-11-28.

## The question

Eight made-up predator-removal experiments report the log response ratio of prey density
(removal against control) for two or three prey taxa each, 20 effect sizes in total. Each prey taxon is either a
herbivore (`herb`) or a detritivore (`detr`). How much does removing predators raise prey density, and does it
depend on the prey's feeding group?

## Step 1. Type in the data

`study` identifies the experiment and `esid` numbers the effect sizes (one per row). Studies 1, 3, 5 and 8
contribute three effect sizes; the others two. All values are invented.

```julia
using Metafor

dat = (
    study = [1, 1, 1, 2, 2, 3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 7, 7, 8, 8, 8],
    esid  = collect(1:20),
    yi = [0.42, 0.63, 0.72, 0.49, 0.50, 1.39, 0.93, 0.77, 0.58, 0.35,
          0.29, 0.28, 0.04, 0.66, 0.23, 0.71, 0.38, 1.32, 0.72, 1.02],
    vi = [0.040, 0.052, 0.047, 0.065, 0.058, 0.036, 0.041, 0.050, 0.072, 0.068,
          0.045, 0.039, 0.055, 0.048, 0.053, 0.061, 0.057, 0.043, 0.049, 0.038],
    prey = ["herb", "detr", "herb", "herb", "detr", "herb", "herb", "detr", "detr", "herb",
            "herb", "herb", "detr", "herb", "detr", "detr", "herb", "herb", "detr", "herb"],
)
```

The same step in R, with R's output:

```r
dat <- data.frame(
  study = c(1, 1, 1, 2, 2, 3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 7, 7, 8, 8, 8),
  esid  = 1:20,
  yi = c(0.42, 0.63, 0.72, 0.49, 0.50, 1.39, 0.93, 0.77, 0.58, 0.35,
         0.29, 0.28, 0.04, 0.66, 0.23, 0.71, 0.38, 1.32, 0.72, 1.02),
  vi = c(0.040, 0.052, 0.047, 0.065, 0.058, 0.036, 0.041, 0.050, 0.072, 0.068,
         0.045, 0.039, 0.055, 0.048, 0.053, 0.061, 0.057, 0.043, 0.049, 0.038),
  prey = c("herb", "detr", "herb", "herb", "detr", "herb", "herb", "detr", "detr", "herb",
           "herb", "herb", "detr", "herb", "detr", "detr", "herb", "herb", "detr", "herb"))
```

> What this means: Nothing is computed yet.

## Step 2. What goes wrong if you ignore the structure

First, the model most people fit by mistake: an ordinary random-effects model that treats all 20 effect sizes as
independent studies.

```julia
naive = rma(dat.yi, dat.vi)
display(naive)
```

Output:

```text
Random-Effects Model (k = 20; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.0832 (SE = 0.0432)
tau (square root of estimated tau^2 value):      0.2885
I^2 (total heterogeneity / total variability):   62.92%
H^2 (total variability / sampling variability):  2.70

Test for Heterogeneity:
Q(df = 19) = 52.9805, p-val < .0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub      
  0.6329  0.0817  7.7512  <.0001  0.4729  0.7929  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
naive <- rma(yi, vi, data = dat)
naive
```

```text
Random-Effects Model (k = 20; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.0832 (SE = 0.0432)
tau (square root of estimated tau^2 value):      0.2885
I^2 (total heterogeneity / total variability):   62.92%
H^2 (total variability / sampling variability):  2.70

Test for Heterogeneity:
Q(df = 19) = 52.9805, p-val < .0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub      
  0.6329  0.0817  7.7512  <.0001  0.4729  0.7929  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (26 numbers compared after rounding to the digits shown).

> What this means: The pooled estimate is 0.63 with SE = 0.08. This SE is too small: the model behaves as if it had 20 independent studies, while the information really comes from 8 experiments. Keep this number in mind for Step 3.

## Step 3. The multilevel model

`random="~ 1 | study/esid"` adds two random effects: one shared by all effect sizes of a study (between-study
variance, sigma^2.1) and one for each effect size within a study (within-study variance, sigma^2.2).

`display()` of an `rma_mv` fit currently gives a one-line summary rather than R's full table, so we write a small
helper, `show_fit()`, that prints the variance components and one line per coefficient. Under the R output you
will find the R code that prints the same numbers, which is what was compared.

```julia
function show_fit(fit)
    # variance components, then one line per coefficient
    println("variance components: ", round.(fit.sigma2; digits=4))
    for i in eachindex(fit.beta)
        row = [fit.beta[i], fit.se[i], fit.pval[i], fit.ci_lb[i], fit.ci_ub[i]]
        println(fit.coefnames[i], " estimate, se, pval, ci.lb, ci.ub: ", round.(row; digits=4))
    end
end

res = rma_mv(dat.yi, dat.vi; random="~ 1 | study/esid", data=dat)
show_fit(res)
```

Output:

```text
variance components: [0.0719, 0.0108]
intrcpt estimate, se, pval, ci.lb, ci.ub: [0.6153, 0.1106, 0.0, 0.3985, 0.8322]
```

The same step in R, with R's output:

```r
res <- rma.mv(yi, vi, random = ~ 1 | study/esid, data = dat)
res
```

```text
Multivariate Meta-Analysis Model (k = 20; method: REML)

Variance Components:

            estim    sqrt  nlvls  fixed      factor 
sigma^2.1  0.0719  0.2681      8     no       study 
sigma^2.2  0.0108  0.1037     20     no  study/esid 

Test for Heterogeneity:
Q(df = 19) = 52.9805, p-val < .0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub      
  0.6153  0.1106  5.5612  <.0001  0.3985  0.8322  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (7 numbers compared after rounding to the digits shown). The R numbers were printed from the same R objects with this code:

```r
round(res$sigma2, 4)
round(cbind(estimate = coef(res), se = res$se, pval = res$pval, ci.lb = res$ci.lb, ci.ub = res$ci.ub), 4)
```

> What this means: The between-study variance (0.0719) is much larger than the within-study variance (0.0108): effect sizes from the same experiment resemble each other, while experiments differ. The pooled estimate is 0.62 (95% CI 0.40 to 0.83), so predator removal raises prey density by about exp(0.62) = 1.85 times. The SE is 0.11 rather than the 0.08 of Step 2: once the dependence is modelled, the estimate is honestly less precise.

## Step 4. How is the heterogeneity split between levels?

For multilevel models I^2 can be split by level (Nakagawa and Santos 2012, *Evolutionary Ecology* 26, 1253-1274). The "typical" sampling variance is
computed from the weight matrix of the model; each sigma^2 is then expressed as a percentage of the total
variance. metafor does not print this, so we compute it directly; the R code below does the same calculation.

```julia
using LinearAlgebra
W = Diagonal(1 ./ dat.vi)
X = ones(20, 1)  # the model has only an intercept
P = W - W * X * inv(X' * W * X) * X' * W
typical_v = (res.k - res.p) / tr(P)
println(round.(100 .* res.sigma2 ./ (sum(res.sigma2) + typical_v); digits=1))
```

Output:

```text
[54.6, 8.2]
```

The same step in R, with R's output:

```r
W <- diag(1 / dat$vi)
X <- model.matrix(res)
P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
typical_v <- (res$k - res$p) / sum(diag(P))
round(100 * res$sigma2 / (sum(res$sigma2) + typical_v), 1)
```

```text
[1] 54.6  8.2
```

*Check against R:* every printed number agrees with R (2 numbers compared after rounding to the digits shown).

> What this means: An estimated 54.6% of the total variability is due to differences between experiments, and 8.2% to differences between effect sizes within experiments; the remaining 37.2% is sampling variance. Most heterogeneity sits at the study level.

## Step 5. Is the between-study level needed?

Fix the between-study variance at zero with `sigma2=[0, NaN]` (`NaN` means "estimate this one") and compare the
two fits with a likelihood ratio test, computed here from the two log-likelihoods. The R code does the same, and
R's `anova(res, res0)` gives the identical LRT and p-value.

```julia
using Distributions  # installed with Metafor; gives the chi-square distribution

res0 = rma_mv(dat.yi, dat.vi; random="~ 1 | study/esid", sigma2=[0, NaN], data=dat)
LRT = 2 * (logLik(res) - logLik(res0))
pval = ccdf(Chisq(1), LRT)
println((LRT = round(LRT; digits=4), pval = round(pval; digits=4)))
```

Output:

```text
(LRT = 5.7458, pval = 0.0165)
```

The same step in R, with R's output:

```r
res0 <- rma.mv(yi, vi, random = ~ 1 | study/esid, sigma2 = c(0, NA), data = dat)
LRT <- 2 * (logLik(res) - logLik(res0))
round(c(LRT = LRT, pval = pchisq(LRT, df = 1, lower.tail = FALSE)), 4)
```

```text
   LRT   pval 
5.7458 0.0165 
```

*Check against R:* every printed number agrees with R (2 numbers compared after rounding to the digits shown).

> What this means: LRT = 5.75 on 1 df, p = 0.0165: the between-study level clearly improves the model. Because a variance cannot be negative, this p-value is conservative; many authors halve it (here to about 0.008). Either way the study level stays.

## Step 6. Effect sizes that share a control group

In these experiments all prey taxa of a study were compared against the same control plots, so their sampling
errors are correlated too. `vcalc()` builds the sampling variance-covariance matrix `V`, assuming a correlation of
`rho=0.5` between effect sizes of the same study. In Julia the cluster variable is the second positional
argument. `V` then replaces `vi` in the model.

```julia
V = vcalc(dat.vi, dat.study; obs=dat.esid, rho=0.5)
println(round.(Matrix(V)[1:3, 1:3]; digits=4))
res_v = rma_mv(dat.yi, V; random="~ 1 | study/esid", data=dat)
show_fit(res_v)
```

Output:

```text
[0.04 0.0228 0.0217; 0.0228 0.052 0.0247; 0.0217 0.0247 0.047]
variance components: [0.0521, 0.0323]
intrcpt estimate, se, pval, ci.lb, ci.ub: [0.6195, 0.1127, 0.0, 0.3987, 0.8404]
```

The same step in R, with R's output:

```r
V <- vcalc(vi, cluster = study, obs = esid, rho = 0.5, data = dat)
round(V[1:3, 1:3], 4)
res_v <- rma.mv(yi, V, random = ~ 1 | study/esid, data = dat)
res_v
```

```text
       1      2      3 
1 0.0400 0.0228 0.0217 
2 0.0228 0.0520 0.0247 
3 0.0217 0.0247 0.0470 


Multivariate Meta-Analysis Model (k = 20; method: REML)

Variance Components:

            estim    sqrt  nlvls  fixed      factor 
sigma^2.1  0.0521  0.2282      8     no       study 
sigma^2.2  0.0323  0.1797     20     no  study/esid 

Test for Heterogeneity:
Q(df = 19) = 49.7423, p-val = 0.0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub      
  0.6195  0.1127  5.4981  <.0001  0.3987  0.8404  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (16 numbers compared after rounding to the digits shown). The R numbers were printed from the same R objects with this code:

```r
V <- vcalc(vi, cluster = study, obs = esid, rho = 0.5, data = dat)
round(c(V[1:3, 1:3]), 4)  # V is symmetric, so the column order is the row order
res_v <- rma.mv(yi, V, random = ~ 1 | study/esid, data = dat)
round(res_v$sigma2, 4)
round(cbind(estimate = coef(res_v), se = res_v$se, pval = res_v$pval, ci.lb = res_v$ci.lb, ci.ub = res_v$ci.ub), 4)
```

> What this means: The first block of `V` shows study 1: variances on the diagonal (0.040, 0.052, 0.047) and covariances off it (for example 0.0228 = 0.5 x sqrt(0.040 x 0.052)). With these covariances the within-study variance rises from 0.0108 to 0.0323 and the between-study variance falls from 0.0719 to 0.0521; the pooled estimate barely moves (0.6195, 95% CI 0.40 to 0.84). The value 0.5 is a guess; in a real analysis, repeat the fit with a few values (say 0.3 and 0.7) and report whether the conclusions change.

## Step 7. Cluster-robust inference

Because `rho` is a guess, finish with `robust()`, which computes standard errors from the spread of the study
clusters themselves (a sandwich estimator) and uses t-tests with degrees of freedom based on the number of
studies. In Julia the cluster variable is the second positional argument.

```julia
rb = robust(res_v, dat.study)
show_fit(rb)
```

Output:

```text
variance components: [0.0521, 0.0323]
intrcpt estimate, se, pval, ci.lb, ci.ub: [0.6195, 0.1126, 0.0009, 0.3533, 0.8857]
```

The same step in R, with R's output:

```r
robust(res_v, cluster = study)
```

```text
Multivariate Meta-Analysis Model (k = 20; method: REML)

Variance Components:

            estim    sqrt  nlvls  fixed      factor 
sigma^2.1  0.0521  0.2282      8     no       study 
sigma^2.2  0.0323  0.1797     20     no  study/esid 

Test for Heterogeneity:
Q(df = 19) = 49.7423, p-val = 0.0001

Number of estimates:   20
Number of clusters:    8
Estimates per cluster: 2-3 (mean: 2.50, median: 2.5)

Model Results:

estimate      se¹    tval¹  df¹    pval¹   ci.lb¹   ci.ub¹      
  0.6195  0.1126   5.5025    7   0.0009   0.3533   0.8857   *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

1) results based on cluster-robust inference (var-cov estimator: CR1,
   approx t-test and confidence interval, df: residual method)
```

*Check against R:* every printed number agrees with R (7 numbers compared after rounding to the digits shown). The R numbers were printed from the same R objects with this code:

```r
rb <- robust(res_v, cluster = study)
round(rb$sigma2, 4)
round(cbind(estimate = coef(rb), se = rb$se, pval = rb$pval, ci.lb = rb$ci.lb, ci.ub = rb$ci.ub), 4)
```

> What this means: The robust SE (0.1126) is almost the same as the model-based one (0.1127), a sign that the model's assumptions are reasonable. The test now uses 7 degrees of freedom (8 studies minus 1), so the 95% CI is wider: 0.35 to 0.89, p = 0.0009. The conclusion holds: removing predators raises prey density.

## Step 8. A moderator in a multilevel model

Moderators work as in `rma()`. Here we ask whether herbivores respond more than detritivores, and report
cluster-robust tests.

```julia
res_prey = rma_mv(dat.yi, V; mods="~ prey", random="~ 1 | study/esid", data=dat)
show_fit(robust(res_prey, dat.study))
```

Output:

```text
variance components: [0.0506, 0.0275]
intrcpt estimate, se, pval, ci.lb, ci.ub: [0.5233, 0.1012, 0.0021, 0.2755, 0.771]
preyherb estimate, se, pval, ci.lb, ci.ub: [0.155, 0.1147, 0.2254, -0.1257, 0.4356]
```

The same step in R, with R's output:

```r
res_prey <- rma.mv(yi, V, mods = ~ prey, random = ~ 1 | study/esid, data = dat)
robust(res_prey, cluster = study)
```

```text
Multivariate Meta-Analysis Model (k = 20; method: REML)

Variance Components:

            estim    sqrt  nlvls  fixed      factor 
sigma^2.1  0.0506  0.2250      8     no       study 
sigma^2.2  0.0275  0.1660     20     no  study/esid 

Test for Residual Heterogeneity:
QE(df = 18) = 44.1690, p-val = 0.0005

Number of estimates:   20
Number of clusters:    8
Estimates per cluster: 2-3 (mean: 2.50, median: 2.5)

Test of Moderators (coefficient 2):¹
F(df1 = 1, df2 = 6) = 1.8254, p-val = 0.2254

Model Results:

          estimate      se¹    tval¹  df¹    pval¹    ci.lb¹   ci.ub¹     
intrcpt     0.5233  0.1012   5.1682    6   0.0021    0.2755   0.7710   ** 
preyherb    0.1550  0.1147   1.3511    6   0.2254   -0.1257   0.4356      

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

1) results based on cluster-robust inference (var-cov estimator: CR1,
   approx t/F-tests and confidence intervals, df: residual method)
```

*Check against R:* every printed number agrees with R (12 numbers compared after rounding to the digits shown). The R numbers were printed from the same R objects with this code:

```r
rb2 <- robust(rma.mv(yi, V, mods = ~ prey, random = ~ 1 | study/esid, data = dat), cluster = study)
round(rb2$sigma2, 4)
round(cbind(estimate = coef(rb2), se = rb2$se, pval = rb2$pval, ci.lb = rb2$ci.lb, ci.ub = rb2$ci.ub), 4)
```

> What this means: Detritivores (the reference level, the intercept) show an effect of 0.52; herbivores are 0.16 higher, but the difference is uncertain (95% CI -0.13 to 0.44, p = 0.23 on 6 df). These eight experiments give no clear evidence that the response depends on feeding group. Note that the degrees of freedom (6) come from the number of studies, not the 20 effect sizes.

## Summary

- Use a multilevel model, `random = ~ 1 | study/esid`, when studies give several effect sizes. It estimates a
  between-study variance and a within-study variance.
- When effects share a control group (or the same animals), their sampling errors are also correlated. `vcalc`
  builds the sampling covariance matrix; the correlation (`rho`) is usually a guess, so try a few values.
- `robust(..., cluster = study)` gives standard errors that stay valid even if those guesses are off. With few
  studies the robust tests are conservative.
- Always report how many studies, not only how many effect sizes, the result rests on.
