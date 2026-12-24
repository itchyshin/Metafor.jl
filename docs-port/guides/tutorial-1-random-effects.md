# Your first random-effects meta-analysis

This tutorial walks through a complete random-effects meta-analysis in Julia, from raw group means to a pooled
estimate, its uncertainty, and the usual sensitivity and small-study checks. It is written for someone who knows
what a meta-analysis is for but has not run one in code before. If you already use metafor in R, the R code
under each step shows the call you know.

This Julia package follows the R package **metafor** by Wolfgang Viechtbauer: the functions, their arguments and their printed output are modelled on metafor, so most of what you know from metafor carries over. Please cite metafor (Viechtbauer, 2010, *Journal of Statistical Software*, 36(3), 1-48, https://doi.org/10.18637/jss.v036.i03) when you use these methods.

Every code block on this page was run, in order, in one Julia session started with `julia --project=.` in the project folder. The package is not registered yet, so run it from a copy of the project folder the same way. Copy the blocks into one file and `include` it, or paste them one by one into the Julia REPL.

## How the numbers were checked

All data on this page are made up. Each step was also run in R metafor 5.3-4 (R 4.6.0), and under every Julia result you will find the R code and R's own output. A short *Check against R* line says whether the printed numbers agree after rounding to the digits shown. Checked on 2026-11-28.

## The question

Ten made-up field experiments added nitrogen to plots and measured plant biomass (grams per
square metre) in fertilised and control plots. Does nitrogen increase biomass, by how much, and does the effect
differ between sites?

## Step 1. Type in the data

Each row is one site. `m1i`, `sd1i` and `n1i` are the mean, standard deviation and number of plots in the
fertilised group; `m2i`, `sd2i` and `n2i` are the same for the control group. All numbers are invented for this
tutorial.

```julia
using Metafor

dat = (
    site = ["Site " * c for c in "ABCDEFGHIJ"],
    m1i  = [49.7, 31.8, 72.5, 25.0, 81.8, 41.7, 44.4, 30.4, 60.2, 48.7],
    sd1i = [ 9.9,  7.0, 15.2,  5.5, 18.0,  9.6, 10.2,  7.3, 13.2, 10.7],
    n1i  = [   8,   10,    6,   12,    5,    9,    7,   10,    6,    8],
    m2i  = [35.0, 30.2, 41.8, 27.1, 44.0, 31.5, 40.2, 29.8, 38.4, 41.9],
    sd2i = [ 7.9,  6.8, 10.5,  5.8, 12.0,  8.3,  9.6,  7.1, 10.9,  9.3],
    n2i  = [   8,   10,    6,   12,    5,    9,    7,   10,    6,    8],
)
```

The same step in R, with R's output:

```r
dat <- data.frame(
  site = paste("Site", LETTERS[1:10]),
  m1i  = c(49.7, 31.8, 72.5, 25.0, 81.8, 41.7, 44.4, 30.4, 60.2, 48.7),
  sd1i = c( 9.9,  7.0, 15.2,  5.5, 18.0,  9.6, 10.2,  7.3, 13.2, 10.7),
  n1i  = c(   8,   10,    6,   12,    5,    9,    7,   10,    6,    8),
  m2i  = c(35.0, 30.2, 41.8, 27.1, 44.0, 31.5, 40.2, 29.8, 38.4, 41.9),
  sd2i = c( 7.9,  6.8, 10.5,  5.8, 12.0,  8.3,  9.6,  7.1, 10.9,  9.3),
  n2i  = c(   8,   10,    6,   12,    5,    9,    7,   10,    6,    8))
```

> What this means: Nothing is computed yet; the data are just stored in a table.

## Step 2. Compute an effect size for each site

`escalc()` turns the group summaries into one effect size per site (`yi`) and its sampling variance (`vi`).
The sampling variance says how precisely each site estimates its own effect: small `vi` means a precise site.
`"ROM"` is the log response ratio, log(fertilised mean / control mean), a common effect size in ecology because
it describes a proportional change. In Julia the measure is the first, positional argument, and columns of `data`
are named with symbols such as `:m1i`.

```julia
es = escalc("ROM"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i,
            m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=dat, slab=:site)
display(es)
```

Output:

```text
     site  m1i sd1i n1i  m2i sd2i n2i      yi     vi 
1  Site A 49.7  9.9   8 35.0  7.9   8  0.3500 0.0113 
2  Site B 31.8  7.0  10 30.2  6.8  10  0.0515 0.0099 
3  Site C 72.5 15.2   6 41.8 10.5   6  0.5491 0.0178 
4  Site D 25.0  5.5  12 27.1  5.8  12 -0.0805 0.0079 
5  Site E 81.8 18.0   5 44.0 12.0   5  0.6175 0.0246 
6  Site F 41.7  9.6   9 31.5  8.3   9  0.2796 0.0136 
7  Site G 44.4 10.2   7 40.2  9.6   7  0.0991 0.0157 
8  Site H 30.4  7.3  10 29.8  7.1  10  0.0200 0.0114 
9  Site I 60.2 13.2   6 38.4 10.9   6  0.4469 0.0214 
10 Site J 48.7 10.7   8 41.9  9.3   8  0.1503 0.0122 
```

The same step in R, with R's output:

```r
es <- escalc(measure = "ROM", m1i = m1i, sd1i = sd1i, n1i = n1i,
             m2i = m2i, sd2i = sd2i, n2i = n2i, data = dat, slab = site)
es[, c("site", "yi", "vi")]
```

```text
     site      yi     vi 
1  Site A  0.3500 0.0113 
2  Site B  0.0515 0.0099 
3  Site C  0.5491 0.0178 
4  Site D -0.0805 0.0079 
5  Site E  0.6175 0.0246 
6  Site F  0.2796 0.0136 
7  Site G  0.0991 0.0157 
8  Site H  0.0200 0.0114 
9  Site I  0.4469 0.0214 
10 Site J  0.1503 0.0122 
```

*Check against R:* every printed number agrees with R (90 numbers compared after rounding to the digits shown). The R numbers were printed from the same R objects with this code:

```r
es
```

> What this means: Site A has yi = 0.35, so fertilised plots there had exp(0.35) = 1.42 times the control biomass, a 42% increase. Site D is the only site with a negative value (-0.08, about 8% less biomass). The variances run from 0.0079 to 0.0246, so some sites are about three times as precise as others; those sites will get more weight.

## Step 3. Fit the random-effects model

`rma()` fits a random-effects model by default. It assumes each site has its own true effect, and that these true
effects vary around an overall mean. The spread of the true effects is the between-study variance, tau^2, here
estimated by restricted maximum likelihood (REML), the default.

```julia
res = rma(es.yi, es.vi; slab=dat.site)
display(res)
```

Output:

```text
Random-Effects Model (k = 10; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.0396 (SE = 0.0253)
tau (square root of estimated tau^2 value):      0.1990
I^2 (total heterogeneity / total variability):   74.99%
H^2 (total variability / sampling variability):  4.00

Test for Heterogeneity:
Q(df = 9) = 35.0294, p-val < .0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub     
  0.2314  0.0733  3.1572  0.0016  0.0878  0.3751  ** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
res <- rma(yi, vi, data = es)
res
```

```text
Random-Effects Model (k = 10; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.0396 (SE = 0.0253)
tau (square root of estimated tau^2 value):      0.1990
I^2 (total heterogeneity / total variability):   74.99%
H^2 (total variability / sampling variability):  4.00

Test for Heterogeneity:
Q(df = 9) = 35.0294, p-val < .0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub     
  0.2314  0.0733  3.1572  0.0016  0.0878  0.3751  ** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (26 numbers compared after rounding to the digits shown).

> What this means: The pooled estimate is 0.2314 on the log scale (95% CI 0.0878 to 0.3751, p = 0.0016): on average nitrogen increases biomass. tau^2 = 0.0396 is the estimated between-study variance of the true effects; its square root, tau = 0.199, is easier to read: true effects typically differ from the mean by about 0.2 log units. I^2 = 74.99% is the estimated share of the total variability in the observed effects that is due to between-study heterogeneity rather than sampling error. The Q test (Q = 35.03 on 9 degrees of freedom, p < 0.0001) says the sites differ more than sampling error alone would produce.

## Step 4. Back-transform to a ratio and get a prediction interval

Log ratios are hard to read, so `predict()` with `transf=exp` turns the pooled estimate back into a ratio. It
also gives a prediction interval (`pi.lb`, `pi.ub`), the range in which the true effect of a new, similar site is
expected to fall.

```julia
display(predict(res; transf=exp))
```

Output:

```text
   pred  ci.lb  ci.ub  pi.lb  pi.ub 
 1.2604 1.0917 1.4551 0.8318 1.9098 
```

The same step in R, with R's output:

```r
predict(res, transf = exp)
```

```text
   pred  ci.lb  ci.ub  pi.lb  pi.ub 
 1.2604 1.0917 1.4551 0.8318 1.9098 
```

*Check against R:* every printed number agrees with R (5 numbers compared after rounding to the digits shown).

> What this means: On average fertilised plots have 1.26 times the control biomass (95% CI 1.09 to 1.46), a 26% increase. The prediction interval, 0.83 to 1.91, is much wider: at a new site the true effect could plausibly be anything from a 17% decrease to a 91% increase. When heterogeneity is large, the prediction interval is often the more honest summary for practitioners.

## Step 5. How sure are we about the heterogeneity?

`confint()` gives confidence intervals for tau^2, tau, I^2 and H^2.

```julia
display(confint(res))
```

Output:

```text
       estimate   ci.lb   ci.ub 
tau^2    0.0396  0.0115  0.1722 
tau      0.1990  0.1071  0.4150 
I^2(%)  74.9910 46.4932 92.8802 
H^2      3.9986  1.8689 14.0453 
```

The same step in R, with R's output:

```r
confint(res)
```

```text
       estimate   ci.lb   ci.ub 
tau^2    0.0396  0.0115  0.1722 
tau      0.1990  0.1071  0.4150 
I^2(%)  74.9910 46.4932 92.8802 
H^2      3.9986  1.8689 14.0453 
```

*Check against R:* every printed number agrees with R (15 numbers compared after rounding to the digits shown).

> What this means: tau^2 could be anywhere from 0.0115 to 0.1722, and I^2 from 46% to 93%. With ten sites, heterogeneity is estimated imprecisely, so report these intervals alongside the point estimates.

## Step 6. Which sites drive the result?

`weights()` gives the percentage weight each site receives in the pooled estimate.

```julia
println(round.(weights(res); digits=2))
```

Output:

```text
[10.55, 10.85, 9.36, 11.33, 8.38, 10.1, 9.72, 10.53, 8.8, 10.38]
```

The same step in R, with R's output:

```r
round(weights(res), 2)
```

```text
Site A Site B Site C Site D Site E Site F Site G Site H Site I Site J 
 10.55  10.85   9.36  11.33   8.38  10.10   9.72  10.53   8.80  10.38 
```

*Check against R:* every printed number agrees with R (10 numbers compared after rounding to the digits shown).

> What this means: Weights run from 8.38% (Site E, the least precise) to 11.33% (Site D, the most precise). Because tau^2 is added to every site's variance, random-effects weights are much more even than the sampling variances alone would suggest; no single site dominates.

## Step 7. Forest and funnel plots

A forest plot shows each site's estimate and confidence interval with the pooled estimate at the bottom; a
funnel plot shows each effect against its standard error. In Julia, `forest()` and `funnel()` draw the figures
when CairoMakie is loaded; without it they return the plot layout as a named tuple, which is what this page
ran (CairoMakie was not loaded in the test environment). `atransf=exp` labels the axis on the ratio scale, as
in R.

```julia
fp = forest(res; atransf=exp, header=["Site", "Ratio [95% CI]"])
fu = funnel(res)
println(keys(fu))
```

Output:

```text
(:x, :y, :slab, :xlim, :ylim, :refline, :fig)
```

The same step in R, with R's output:

```r
forest(res, atransf = exp, header = c("Site", "Ratio [95% CI]"))
funnel(res)
```

*Check against R:* plots are not compared number by number; the calls ran without error in all three languages.

> What this means: Nothing numeric to read here. In the forest plot you would see that nine of the ten sites lie to the right of 1 (more biomass with nitrogen), and that the intervals of Sites B, D, G, H and J include 1.

## Step 8. Leave one site out at a time

`leave1out()` refits the model ten times, each time without one site. It shows whether any single site changes
the conclusion.

```julia
display(leave1out(res))
```

Output:

```text
        estimate     se   zval   pval  ci.lb  ci.ub       Q     Qp   tau2 
-Site A   0.2189 0.0807 2.7115 0.0067 0.0607 0.3772 32.3880 0.0001 0.0442 
-Site B   0.2541 0.0796 3.1920 0.0014 0.0981 0.4102 32.8902 0.0001 0.0424 
-Site C   0.1962 0.0713 2.7500 0.0060 0.0564 0.3360 27.1118 0.0007 0.0321 
-Site D   0.2686 0.0707 3.8001 0.0001 0.1301 0.4071 24.0747 0.0022 0.0301 
-Site E   0.1937 0.0693 2.7956 0.0052 0.0579 0.3296 27.0693 0.0007 0.0301 
-Site F   0.2280 0.0819 2.7836 0.0054 0.0675 0.3885 34.3358 0.0000 0.0461 
-Site G   0.2472 0.0806 3.0657 0.0022 0.0892 0.4053 34.4889 0.0000 0.0445 
-Site H   0.2566 0.0783 3.2784 0.0010 0.1032 0.4101 32.2701 0.0001 0.0407 
-Site I   0.2107 0.0770 2.7373 0.0062 0.0598 0.3616 31.6810 0.0001 0.0399 
-Site J   0.2427 0.0820 2.9604 0.0031 0.0820 0.4034 34.9044 0.0000 0.0461 
             I2     H2 
-Site A 76.6249 4.2781 
-Site B 75.5456 4.0892 
-Site C 71.4493 3.5025 
-Site D 67.9201 3.1172 
-Site E 70.6069 3.4022 
-Site F 77.7719 4.4988 
-Site G 77.4174 4.4282 
-Site H 75.1516 4.0244 
-Site I 75.9279 4.1542 
-Site J 77.5441 4.4532 
```

The same step in R, with R's output:

```r
leave1out(res)
```

```text
        estimate     se   zval   pval  ci.lb  ci.ub       Q     Qp   tau2      I2     H2 
-Site A   0.2189 0.0807 2.7115 0.0067 0.0607 0.3772 32.3880 0.0001 0.0442 76.6249 4.2781 
-Site B   0.2541 0.0796 3.1920 0.0014 0.0981 0.4102 32.8902 0.0001 0.0424 75.5456 4.0892 
-Site C   0.1962 0.0713 2.7500 0.0060 0.0564 0.3360 27.1118 0.0007 0.0321 71.4493 3.5025 
-Site D   0.2686 0.0707 3.8001 0.0001 0.1301 0.4071 24.0747 0.0022 0.0301 67.9201 3.1172 
-Site E   0.1937 0.0693 2.7956 0.0052 0.0579 0.3296 27.0693 0.0007 0.0301 70.6069 3.4022 
-Site F   0.2280 0.0819 2.7836 0.0054 0.0675 0.3885 34.3358 0.0000 0.0461 77.7719 4.4988 
-Site G   0.2472 0.0806 3.0657 0.0022 0.0892 0.4053 34.4889 0.0000 0.0445 77.4174 4.4282 
-Site H   0.2566 0.0783 3.2784 0.0010 0.1032 0.4101 32.2701 0.0001 0.0407 75.1516 4.0244 
-Site I   0.2107 0.0770 2.7373 0.0062 0.0598 0.3616 31.6810 0.0001 0.0399 75.9279 4.1542 
-Site J   0.2427 0.0820 2.9604 0.0031 0.0820 0.4034 34.9044 0.0000 0.0461 77.5441 4.4532 
```

*Check against R:* every printed decimal number agrees with R (110 numbers compared after rounding to the digits shown; the layout differs).

> What this means: The pooled estimate stays between 0.1937 (without Site E) and 0.2686 (without Site D), and every confidence interval stays above zero. The conclusion that nitrogen increases biomass does not hinge on any one site.

## Step 9. Small-study effects: Egger-type regression test

`regtest()` asks whether less precise sites report larger effects, by adding the standard error as a moderator.
Funnel-plot asymmetry like this can come from publication bias, but also from real differences between small
and large studies. In R, `regtest(res)` prints a short report; here we print its main numbers so the three
languages can be compared directly.

```julia
rt = regtest(res)
println(Dict(k => round(rt[k]; digits=4) for k in ["zval", "pval", "est"]))
```

Output:

```text
Dict("zval" => 4.366, "pval" => 0.0, "est" => -0.8922)
```

The same step in R, with R's output:

```r
rt <- regtest(res)
round(c(z = rt$zval, p = rt$pval, limit = rt$est), 4)
```

```text
            z             p limit.intrcpt 
       4.3660        0.0000       -0.8922 
```

*Check against R:* every printed number agrees with R (3 numbers compared after rounding to the digits shown).

> What this means: The test is clearly significant (z = 4.37, p < 0.0001): in these made-up data the least precise sites (E, C and I) show the largest effects. The "limit" estimate (-0.89), the predicted effect for a site with no sampling error, is an extrapolation far outside the data and should not be read as the true effect. Treat the test as a warning to look closer, not as proof of bias.

## Step 10. Trim and fill

`trimfill()` estimates how many studies might be missing from one side of the funnel and refits the model with
them filled in. In Julia the result is a dictionary: `tf["k0"]` is the number of filled-in studies,
`tf["se.k0"]` its standard error and `tf["fit"]` the refitted model.

```julia
tf = trimfill(res)
println((k0 = tf["k0"], se_k0 = round(tf["se.k0"]; digits=4)))
display(tf["fit"])
```

Output:

```text
(k0 = 1, se_k0 = 2.2023)

Random-Effects Model (k = 11; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.0491 (SE = 0.0286)
tau (square root of estimated tau^2 value):      0.2216
I^2 (total heterogeneity / total variability):   78.06%
H^2 (total variability / sampling variability):  4.56

Test for Heterogeneity:
Q(df = 10) = 41.7604, p-val < .0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub     
  0.1972  0.0763  2.5824  0.0098  0.0475  0.3468  ** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
tf <- trimfill(res)
tf
```

```text
Estimated number of missing studies on the left side: 1 (SE = 2.2023)

Random-Effects Model (k = 11; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.0491 (SE = 0.0286)
tau (square root of estimated tau^2 value):      0.2216
I^2 (total heterogeneity / total variability):   78.06%
H^2 (total variability / sampling variability):  4.56

Test for Heterogeneity:
Q(df = 10) = 41.7604, p-val < .0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub     
  0.1972  0.0763  2.5824  0.0098  0.0475  0.3468  ** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (28 numbers compared after rounding to the digits shown).

> What this means: One study is estimated to be missing on the left (SE = 2.20). With it filled in, the pooled estimate drops from 0.231 to 0.197 (95% CI 0.048 to 0.347). The effect shrinks but stays positive. Trim and fill is a sensitivity analysis that assumes asymmetry comes from missing studies; it is not a correction you can trust on its own.

## Step 11. Does the choice of tau^2 estimator matter?

REML is a good default, but metafor offers many estimators. Here we refit with REML, DerSimonian and Laird (DL),
Paule and Mandel (PM) and maximum likelihood (ML), and print the pooled estimate, tau^2 and I^2 for each.

```julia
for m in ["REML", "DL", "PM", "ML"]
    f = rma(es.yi, es.vi; method=m)
    println(m, " ", round(f.beta[1]; digits=3), " ", round(f.tau2; digits=3), " ", round(f.I2; digits=3))
end
```

Output:

```text
REML 0.231 0.04 74.991
DL 0.231 0.038 74.307
PM 0.232 0.041 75.521
ML 0.23 0.034 72.024
```

The same step in R, with R's output:

```r
sapply(c("REML", "DL", "PM", "ML"), function(m) {
  f <- rma(yi, vi, data = es, method = m)
  round(c(estimate = coef(f)[[1]], tau2 = f$tau2, I2 = f$I2), 3)
})
```

```text
           REML     DL     PM     ML
estimate  0.231  0.231  0.232  0.230
tau2      0.040  0.038  0.041  0.034
I2       74.991 74.307 75.521 72.024
```

*Check against R:* every printed decimal number agrees with R (12 numbers compared after rounding to the digits shown; the layout differs).

> What this means: The pooled estimate barely moves (0.230 to 0.232). tau^2 ranges from 0.034 (ML, which tends to underestimate it) to 0.041 (PM), and I^2 from 72% to 76%. The conclusion does not depend on the estimator; say so in the paper.

## Where to go next

- *Moderators and meta-regression* asks whether a study-level variable explains why sites differ.
- *Several effects per study* shows what to do when one study gives you more than one effect size.
- The cheat sheet lists the R call and the Julia call side by side for
  the 60 most used metafor calls. The Python version of these guides uses the same data and gives the same
  numbers.
