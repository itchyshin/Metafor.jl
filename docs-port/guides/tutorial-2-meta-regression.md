# Moderators and meta-regression

A random-effects model tells you that studies differ. A meta-regression asks *why*: it adds study-level
variables, called moderators, and tests whether they explain part of the between-study variance. This tutorial
fits a continuous moderator, a categorical moderator, both together, and compares models, in Julia.

This Julia package follows the R package **metafor** by Wolfgang Viechtbauer: the functions, their arguments and their printed output are modelled on metafor, so most of what you know from metafor carries over. Please cite metafor (Viechtbauer, 2010, *Journal of Statistical Software*, 36(3), 1-48, https://doi.org/10.18637/jss.v036.i03) when you use these methods.

Every code block on this page was run, in order, in one Julia session started with `julia --project=.` in the project folder. The package is not registered yet, so run it from a copy of the project folder the same way. Copy the blocks into one file and `include` it, or paste them one by one into the Julia REPL.

## How the numbers were checked

All data on this page are made up. Each step was also run in R metafor 5.3-4 (R 4.6.0), and under every Julia result you will find the R code and R's own output. A short *Check against R* line says whether the printed numbers agree after rounding to the digits shown. Checked on 2026-11-28.

## The question

Fourteen made-up warming experiments measured arthropod abundance in warmed and control plots.
The effect sizes are standardised mean differences (Hedges' g; positive means more arthropods in warmed plots).
Each experiment also reports how many degrees it warmed the plots (`warming`, in degrees C) and its habitat
(forest, grassland or tundra). Do stronger warming or certain habitats give larger effects?

## Step 1. Type in the data

`yi` is the effect size (Hedges' g) and `vi` its sampling variance, computed earlier with `escalc(measure="SMD")`
(see the first tutorial). All values are invented.

```julia
using Metafor

dat = (
    yi = [0.07, 0.77, 0.81, 0.25, -0.13, 1.14, 0.29, 0.63, -0.08, 0.43, -0.18, 0.65, 0.59, -0.07],
    vi = [0.045, 0.060, 0.052, 0.038, 0.071, 0.049, 0.040, 0.066, 0.058, 0.044, 0.050, 0.062, 0.041, 0.069],
    warming = [1.5, 1.0, 2.5, 1.2, 0.8, 3.0, 2.0, 3.5, 1.0, 2.2, 1.4, 3.2, 2.4, 0.9],
    habitat = ["forest", "grassland", "tundra", "forest", "grassland", "tundra", "forest",
               "tundra", "grassland", "forest", "grassland", "tundra", "forest", "grassland"],
)
```

The same step in R, with R's output:

```r
dat <- data.frame(
  yi = c(0.07, 0.77, 0.81, 0.25, -0.13, 1.14, 0.29, 0.63, -0.08, 0.43, -0.18, 0.65, 0.59, -0.07),
  vi = c(0.045, 0.060, 0.052, 0.038, 0.071, 0.049, 0.040, 0.066, 0.058, 0.044, 0.050, 0.062, 0.041, 0.069),
  warming = c(1.5, 1.0, 2.5, 1.2, 0.8, 3.0, 2.0, 3.5, 1.0, 2.2, 1.4, 3.2, 2.4, 0.9),
  habitat = c("forest", "grassland", "tundra", "forest", "grassland", "tundra", "forest",
              "tundra", "grassland", "forest", "grassland", "tundra", "forest", "grassland"))
```

> What this means: Nothing is computed yet.

## Step 2. Start without moderators

Fit the plain random-effects model first, so you know how much heterogeneity there is to explain.

```julia
res0 = rma(dat.yi, dat.vi)
display(res0)
```

Output:

```text
Random-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.1118 (SE = 0.0643)
tau (square root of estimated tau^2 value):      0.3343
I^2 (total heterogeneity / total variability):   68.56%
H^2 (total variability / sampling variability):  3.18

Test for Heterogeneity:
Q(df = 13) = 40.4331, p-val = 0.0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub      
  0.3728  0.1083  3.4417  0.0006  0.1605  0.5852  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
res0 <- rma(yi, vi, data = dat)
res0
```

```text
Random-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of total heterogeneity): 0.1118 (SE = 0.0643)
tau (square root of estimated tau^2 value):      0.3343
I^2 (total heterogeneity / total variability):   68.56%
H^2 (total variability / sampling variability):  3.18

Test for Heterogeneity:
Q(df = 13) = 40.4331, p-val = 0.0001

Model Results:

estimate      se    zval    pval   ci.lb   ci.ub      
  0.3728  0.1083  3.4417  0.0006  0.1605  0.5852  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (26 numbers compared after rounding to the digits shown).

> What this means: The average effect is 0.37 (95% CI 0.16 to 0.59). tau^2 = 0.1118 is the between-study variance, and I^2 = 68.56% is the estimated share of the total variability due to between-study heterogeneity. The Q test (p = 0.0001) confirms the experiments differ more than sampling error allows. There is something to explain.

## Step 3. A continuous moderator: amount of warming

`mods="~ warming"` adds the amount of warming as a moderator; the formula looks up `warming` in `data=dat`. The
model now has an intercept and a slope.

```julia
res1 = rma(dat.yi, dat.vi; mods="~ warming", data=dat)
display(res1)
```

Output:

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0292 (SE = 0.0327)
tau (square root of estimated tau^2 value):             0.1709
I^2 (residual heterogeneity / unaccounted variability): 36.49%
H^2 (unaccounted variability / sampling variability):   1.57
R^2 (amount of heterogeneity accounted for):            73.86%

Test for Residual Heterogeneity:
QE(df = 12) = 19.2228, p-val = 0.0833

Test of Moderators (coefficient 2):
QM(df = 1) = 13.6442, p-val = 0.0002

Model Results:

         estimate      se     zval    pval    ci.lb   ci.ub      
intrcpt   -0.2590  0.1879  -1.3788  0.1680  -0.6272  0.1092      
warming    0.3324  0.0900   3.6938  0.0002   0.1560  0.5088  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
res1 <- rma(yi, vi, mods = ~ warming, data = dat)
res1
```

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0292 (SE = 0.0327)
tau (square root of estimated tau^2 value):             0.1709
I^2 (residual heterogeneity / unaccounted variability): 36.49%
H^2 (unaccounted variability / sampling variability):   1.57
R^2 (amount of heterogeneity accounted for):            73.86%

Test for Residual Heterogeneity:
QE(df = 12) = 19.2228, p-val = 0.0833

Test of Moderators (coefficient 2):
QM(df = 1) = 13.6442, p-val = 0.0002

Model Results:

         estimate      se     zval    pval    ci.lb   ci.ub      
intrcpt   -0.2590  0.1879  -1.3788  0.1680  -0.6272  0.1092      
warming    0.3324  0.0900   3.6938  0.0002   0.1560  0.5088  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (38 numbers compared after rounding to the digits shown).

> What this means: Each extra degree of warming raises the effect by 0.33 (95% CI 0.16 to 0.51, p = 0.0002). The test of moderators gives the same answer (QM = 13.64 on 1 df). Residual tau^2 drops from 0.1118 to 0.0292, so R^2 = 73.86%: warming accounts for an estimated three quarters of the between-study variance. The test for residual heterogeneity (QE = 19.22, p = 0.08) no longer gives clear evidence of leftover differences, but with 14 studies it has little power. The intercept (-0.26) is the predicted effect at 0 degrees of warming, which lies outside the data and is not meaningful on its own.

## Step 4. Predicted effects at chosen moderator values

`predict()` with `newmods` gives the expected effect at 1, 2 and 3 degrees of warming.

```julia
display(predict(res1; newmods=[1, 2, 3]))
```

Output:

```text
    pred     se   ci.lb  ci.ub   pi.lb  pi.ub 
1 0.0734 0.1117 -0.1455 0.2923 -0.3268 0.4736 
2 0.4058 0.0765  0.2558 0.5558  0.0388 0.7729 
3 0.7383 0.1242  0.4948 0.9818  0.3241 1.1524 
```

The same step in R, with R's output:

```r
predict(res1, newmods = c(1, 2, 3))
```

```text
    pred     se   ci.lb  ci.ub   pi.lb  pi.ub 
1 0.0734 0.1117 -0.1455 0.2923 -0.3268 0.4736 
2 0.4058 0.0765  0.2558 0.5558  0.0388 0.7729 
3 0.7383 0.1242  0.4948 0.9818  0.3241 1.1524 
```

*Check against R:* every printed number agrees with R (21 numbers compared after rounding to the digits shown).

> What this means: At 1 degree the predicted effect is 0.07 (95% CI -0.15 to 0.29), so close to zero; at 3 degrees it is 0.74 (0.49 to 0.98). The prediction intervals (`pi.lb`, `pi.ub`) are wider because they include the remaining between-study variance: a new experiment at 3 degrees would be expected to show an effect between 0.32 and 1.15.

## Step 5. A categorical moderator: habitat

A text column is treated as a factor. The first level in alphabetical order (forest) becomes the reference: the
intercept is the forest mean, and the other coefficients are differences from forest.

```julia
res2 = rma(dat.yi, dat.vi; mods="~ habitat", data=dat)
display(res2)
```

Output:

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0283 (SE = 0.0339)
tau (square root of estimated tau^2 value):             0.1682
I^2 (residual heterogeneity / unaccounted variability): 35.60%
H^2 (unaccounted variability / sampling variability):   1.55
R^2 (amount of heterogeneity accounted for):            74.70%

Test for Residual Heterogeneity:
QE(df = 11) = 17.3286, p-val = 0.0985

Test of Moderators (coefficients 2:3):
QM(df = 2) = 15.0889, p-val = 0.0005

Model Results:

                  estimate      se     zval    pval    ci.lb   ci.ub     
intrcpt             0.3271  0.1181   2.7692  0.0056   0.0956  0.5587  ** 
habitatgrassland   -0.2653  0.1783  -1.4877  0.1368  -0.6148  0.0842     
habitattundra       0.4954  0.1876   2.6404  0.0083   0.1277  0.8631  ** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
res2 <- rma(yi, vi, mods = ~ habitat, data = dat)
res2
```

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0283 (SE = 0.0339)
tau (square root of estimated tau^2 value):             0.1682
I^2 (residual heterogeneity / unaccounted variability): 35.60%
H^2 (unaccounted variability / sampling variability):   1.55
R^2 (amount of heterogeneity accounted for):            74.70%

Test for Residual Heterogeneity:
QE(df = 11) = 17.3286, p-val = 0.0985

Test of Moderators (coefficients 2:3):
QM(df = 2) = 15.0889, p-val = 0.0005

Model Results:

                  estimate      se     zval    pval    ci.lb   ci.ub     
intrcpt             0.3271  0.1181   2.7692  0.0056   0.0956  0.5587  ** 
habitatgrassland   -0.2653  0.1783  -1.4877  0.1368  -0.6148  0.0842     
habitattundra       0.4954  0.1876   2.6404  0.0083   0.1277  0.8631  ** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (45 numbers compared after rounding to the digits shown).

> What this means: Forest experiments average 0.33. Tundra experiments are 0.50 higher (p = 0.0083); grassland experiments are 0.27 lower, but that difference is uncertain (95% CI -0.61 to 0.08). Together, habitat explains a clear part of the heterogeneity: QM = 15.09 on 2 df, p = 0.0005, and R^2 = 74.70%.

## Step 6. One mean per habitat

Removing the intercept with `- 1` gives each habitat its own mean, which is often easier to report. The fit is
the same model as in Step 5, written differently.

```julia
res3 = rma(dat.yi, dat.vi; mods="~ habitat - 1", data=dat)
display(res3)
```

Output:

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0283 (SE = 0.0339)
tau (square root of estimated tau^2 value):             0.1682
I^2 (residual heterogeneity / unaccounted variability): 35.60%
H^2 (unaccounted variability / sampling variability):   1.55
R^2 (amount of heterogeneity accounted for):            74.70%

Test for Residual Heterogeneity:
QE(df = 11) = 17.3286, p-val = 0.0985

Test of Moderators (coefficients 1:3):
QM(df = 3) = 39.7351, p-val < .0001

Model Results:

                  estimate      se    zval    pval    ci.lb   ci.ub      
habitatforest       0.3271  0.1181  2.7692  0.0056   0.0956  0.5587   ** 
habitatgrassland    0.0619  0.1336  0.4631  0.6433  -0.1999  0.3237      
habitattundra       0.8225  0.1457  5.6438  <.0001   0.5369  1.1081  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
res3 <- rma(yi, vi, mods = ~ habitat - 1, data = dat)
res3
```

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0283 (SE = 0.0339)
tau (square root of estimated tau^2 value):             0.1682
I^2 (residual heterogeneity / unaccounted variability): 35.60%
H^2 (unaccounted variability / sampling variability):   1.55
R^2 (amount of heterogeneity accounted for):            74.70%

Test for Residual Heterogeneity:
QE(df = 11) = 17.3286, p-val = 0.0985

Test of Moderators (coefficients 1:3):
QM(df = 3) = 39.7351, p-val < .0001

Model Results:

                  estimate      se    zval    pval    ci.lb   ci.ub      
habitatforest       0.3271  0.1181  2.7692  0.0056   0.0956  0.5587   ** 
habitatgrassland    0.0619  0.1336  0.4631  0.6433  -0.1999  0.3237      
habitattundra       0.8225  0.1457  5.6438  <.0001   0.5369  1.1081  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (45 numbers compared after rounding to the digits shown).

> What this means: Mean effects: forest 0.33 (95% CI 0.10 to 0.56), grassland 0.06 (-0.20 to 0.32), tundra 0.82 (0.54 to 1.11). Note that QM now tests whether *all three means are zero* (QM = 39.74 on 3 df), not whether habitats differ; for that, use Step 5 or a contrast (Step 7). tau^2, QE and R^2 are identical to Step 5.

## Step 7. Compare two habitats with a contrast

`anova()` with `X` tests a linear combination of the coefficients. `X=[0 -1 1]` (a one-row matrix) means tundra
minus grassland. The Julia result has no printed layout yet, so we print its fields: `Xb` (the estimate), `se`,
`zval` and `pval`.

```julia
a = anova(res3; X=[0 -1 1])
println((estimate = round(a.Xb[1]; digits=4), se = round(a.se[1]; digits=4),
         zval = round(a.zval[1]; digits=4), pval = round(a.pval[1]; digits=4)))
```

Output:

```text
(estimate = 0.7607, se = 0.1977, zval = 3.8477, pval = 0.0001)
```

The same step in R, with R's output:

```r
anova(res3, X = c(0, -1, 1))
```

```text
Hypothesis:                                         
1: -habitatgrassland + habitattundra = 0 

Results:
   estimate     se   zval   pval     
1:   0.7607 0.1977 3.8477 0.0001 *** 

Test of Hypothesis:
QM(df = 1) = 14.8048, p-val = 0.0001
```

*Check against R:* every printed number agrees with R (4 numbers compared after rounding to the digits shown). The R numbers were printed from the same R objects with this code:

```r
a <- anova(res3, X = c(0, -1, 1))
round(c(estimate = a$Xb, se = a$se, zval = a$zval, pval = a$pval), 4)
```

> What this means: Tundra effects are 0.76 higher than grassland effects (SE = 0.20, z = 3.85, p = 0.0001).

## Step 8. Both moderators together, with the Knapp and Hartung adjustment

`test="knha"` replaces the z-tests by t- and F-tests that account for the uncertainty in tau^2. It is widely
recommended for meta-regression, especially with few studies.

```julia
res4 = rma(dat.yi, dat.vi; mods="~ warming + habitat", data=dat, test="knha")
display(res4)
```

Output:

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0345 (SE = 0.0387)
tau (square root of estimated tau^2 value):             0.1856
I^2 (residual heterogeneity / unaccounted variability): 39.90%
H^2 (unaccounted variability / sampling variability):   1.66
R^2 (amount of heterogeneity accounted for):            69.17%

Test for Residual Heterogeneity:
QE(df = 10) = 16.8076, p-val = 0.0787

Test of Moderators (coefficients 2:4):
F(df1 = 3, df2 = 10) = 4.5833, p-val = 0.0288

Model Results:

                  estimate      se     tval  df    pval    ci.lb   ci.ub    
intrcpt             0.1330  0.4283   0.3104  10  0.7626  -0.8214  1.0874    
warming             0.1046  0.2207   0.4740  10  0.6457  -0.3871  0.5963    
habitatgrassland   -0.1793  0.2614  -0.6861  10  0.5082  -0.7617  0.4030    
habitattundra       0.3717  0.3262   1.1396  10  0.2810  -0.3551  1.0985    

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

The same step in R, with R's output:

```r
res4 <- rma(yi, vi, mods = ~ warming + habitat, data = dat, test = "knha")
res4
```

```text
Mixed-Effects Model (k = 14; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.0345 (SE = 0.0387)
tau (square root of estimated tau^2 value):             0.1856
I^2 (residual heterogeneity / unaccounted variability): 39.90%
H^2 (unaccounted variability / sampling variability):   1.66
R^2 (amount of heterogeneity accounted for):            69.17%

Test for Residual Heterogeneity:
QE(df = 10) = 16.8076, p-val = 0.0787

Test of Moderators (coefficients 2:4):
F(df1 = 3, df2 = 10) = 4.5833, p-val = 0.0288

Model Results:

                  estimate      se     tval  df    pval    ci.lb   ci.ub    
intrcpt             0.1330  0.4283   0.3104  10  0.7626  -0.8214  1.0874    
warming             0.1046  0.2207   0.4740  10  0.6457  -0.3871  0.5963    
habitatgrassland   -0.1793  0.2614  -0.6861  10  0.5082  -0.7617  0.4030    
habitattundra       0.3717  0.3262   1.1396  10  0.2810  -0.3551  1.0985    

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

*Check against R:* every printed number agrees with R (56 numbers compared after rounding to the digits shown).

> What this means: Jointly the moderators matter (F = 4.58 on 3 and 10 df, p = 0.029), yet no single coefficient is clearly different from zero, and the warming slope falls from 0.33 to 0.10 (95% CI -0.39 to 0.60). The reason is that the two moderators travel together in these data: the tundra experiments also warmed the most (about 3 degrees, against about 1 in grassland). With 14 studies the model cannot tell which of the two matters. This is a common situation in ecology and worth reporting as it is.

## Step 9. Does habitat add anything once warming is in the model?

`btt` picks which coefficients to test; here 3 and 4, the two habitat terms.

```julia
display(anova(res4; btt=3:4))
```

Output:

```text
Test of Moderators (coefficients 3:4):
F(df1 = 2, df2 = 10) = 0.6916, p-val = 0.5232
```

The same step in R, with R's output:

```r
anova(res4, btt = 3:4)
```

```text
Test of Moderators (coefficients 3:4):
F(df1 = 2, df2 = 10) = 0.6916, p-val = 0.5232
```

*Check against R:* every printed number agrees with R (6 numbers compared after rounding to the digits shown).

> What this means: Not detectably: F = 0.69 on 2 and 10 df, p = 0.52. Given warming, habitat adds little; given habitat, warming adds little (Step 8). Both describe the same contrast between cold, little-warmed grassland sites and strongly warmed tundra sites.

## Step 10. Compare nested models with a likelihood ratio test

To compare models with different moderators by likelihood, fit both by maximum likelihood (`method="ML"`); REML
likelihoods are not comparable when the moderators differ. `anova(full, reduced)` then gives the likelihood
ratio test. `print(rtext(a))` would show R's full table; here we print the two key numbers.

```julia
full = rma(dat.yi, dat.vi; mods="~ warming + habitat", data=dat, method="ML")
reduced = rma(dat.yi, dat.vi; mods="~ warming", data=dat, method="ML")
a = anova(full, reduced)
println((LRT = round(a.LRT; digits=4), pval = round(a.pval; digits=4)))
```

Output:

```text
(LRT = 1.959, pval = 0.3755)
```

The same step in R, with R's output:

```r
full <- rma(yi, vi, mods = ~ warming + habitat, data = dat, method = "ML")
reduced <- rma(yi, vi, mods = ~ warming, data = dat, method = "ML")
anova(full, reduced)
```

```text
        df     AIC     BIC    AICc  logLik    LRT   pval      QE  tau^2      R^2 
Full     5 11.0900 14.2853 18.5900 -0.5450               16.8076 0.0067          
Reduced  3  9.0490 10.9662 11.4490 -1.5245 1.9590 0.3755 19.2228 0.0169 60.3336% 
```

*Check against R:* every printed number agrees with R (2 numbers compared after rounding to the digits shown). The R numbers were printed from the same R objects with this code:

```r
a <- anova(full, reduced)
round(c(LRT = a$LRT, pval = a$pval), 4)
```

> What this means: The likelihood ratio test (LRT = 1.96 on 2 df, p = 0.38) does not support adding habitat to a model that already has warming, and the reduced model has the lower AIC (9.05 against 11.09). On these data the simpler model, warming only, is preferred, with the caveat from Step 8 that warming and habitat cannot be fully separated.

## Summary

- `mods="~ x"` adds a continuous moderator; the slope says how the effect changes per unit of `x`.
- A categorical moderator gives the reference level as the intercept and differences for the other levels;
  `"~ habitat - 1"` gives one mean per level instead.
- QM tests the moderators; QE tests whether heterogeneity is left over; R^2 is the estimated share of tau^2
  the moderators account for.
- Moderators that travel together (here, tundra experiments warmed the most) cannot be separated by a
  meta-regression. Say so in the paper rather than picking the one that "wins".
- Compare models that differ in their moderators with likelihood ratio tests on ML fits, or with AIC.

Next: *Several effects per study* shows how to handle studies that contribute more than one effect size.
