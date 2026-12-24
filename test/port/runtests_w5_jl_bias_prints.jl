# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-bias-infl-prints (w5 cluster jl-bias-prints). Expected texts were produced by R 4.6 / metafor 5.3-4 (Rlib-5.3-4)
# (escalc RR on dat.bcg; set.seed(1)/set.seed(2) data for the two simulated cases).
#   1. fsn(), hc(), hettest() accept digits= (R: the result keeps them and print() uses them); vif(digits=) is kept too.
#   2. regtest(ret_fit=TRUE) keeps the fitted model, print.regtest() prints it (rma fit, or summary.lm of the weighted lm).
#   3. subset_list_rma(x, i) with negative i drops rows (R: x[-1]); 0 is ignored; mixing signs is an error.
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 julia --project=. test/port/runtests_w5_jl_bias_prints.jl   (from the worktree root)
using Test, Logging, Random
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
q(f) = with_logger(f, NullLogger())
b = load_dataset("dat.bcg"); dat = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
yi = Float64.(dat.yi); vi = Float64.(dat.vi); ni = Float64.(b.tpos .+ b.tneg .+ b.cpos .+ b.cneg)
D = (yi=yi, vi=vi, ablat=Float64.(b.ablat), year=Float64.(b.year))
f = q(() -> rma_uni(yi, vi))
fm = q(() -> rma_uni(yi, vi; mods="~ ablat + year", data=D))
fm1 = q(() -> rma_uni(yi, vi; mods="~ ablat", data=D))
# R: set.seed(1); x <- rnorm(30); v <- runif(30,.01,.1); y <- 2*sqrt(v)+rnorm(30,0,.01)+.3   (values copied from R)
ys1 = [0.90007851563071739, 0.68534886413849305, 0.76074565795811977, 0.69845391800343593, 0.83256041439574702, 0.6685164357675909, 0.75461424679924138, 0.86543596632616859, 0.55390231390359645, 0.91024606900447202, 0.72237853571578081, 0.88130515750511695, 0.69552177533428949, 0.70589586579633323, 0.75852601155735422, 0.92500819161539094, 0.892197010464439, 0.73162817382580814, 0.86581998620620926, 0.91371336908098333, 0.74514565222114881, 0.82647340159803528, 0.74360539743619936, 0.69792473143367517, 0.8807890588576317, 0.64086402384070584, 0.83696270133840711, 0.59560526278506809, 0.64895480237128611, 0.59010136456252482]; vs1 = [0.092158833183348193, 0.036424303548410537, 0.051315915363375104, 0.039915520676877356, 0.068578342036344123, 0.033221510264556858, 0.053069072344806054, 0.078967960358131681, 0.017582222293131056, 0.08877891970332713, 0.040516564405988907, 0.085549631516914817, 0.041201514024287469, 0.040039743771776562, 0.052871612056624148, 0.09029785022605212, 0.087790552356746057, 0.045099058912601325, 0.079958862895146018, 0.096455619749613114, 0.049119353629648692, 0.074126321084331731, 0.045999493200797589, 0.039281693669036034, 0.078137843322474518, 0.028242302963044495, 0.074000910022296015, 0.020952272892463954, 0.032093966256361454, 0.022897394148167223]
ys2 = [1.1146718392738124, 1.6345850967176703, 1.4851986010338569, 1.043760408907817, 1.8967128800144264, 1.8566174530442379, 1.0068386547042538, 1.7061060569515796, 1.4148576272285693, 1.4705467266034005, 1.5632659116666177, 1.1680302729980825, 1.7443804813923443, 1.001547652994597, 1.4515931757797162, 1.817494771682973, 1.9786060417450493, 1.1983899370396982, 1.4789332110150111, 0.91495215030351451, 1.6109476406681247, 1.3544059927554404, 1.6851413676259186, 1.0424825954227788, 1.2706753520322585]; vs2 = [0.026639403393492106, 0.073213663236238069, 0.061599370134063074, 0.025124672832898799, 0.094945540495682518, 0.094912746278569118, 0.021624307904858142, 0.085010393406264498, 0.052121666395105425, 0.059498536754399547, 0.059740666027646515, 0.031500528350006794, 0.07844619818031788, 0.026273809063713998, 0.046475396309979267, 0.086819360766094186, 0.097875864049419767, 0.030324291498400272, 0.050032830620184543, 0.016748148223850876, 0.069570888264570391, 0.044879458833020185, 0.085320025917608303, 0.023545129667036237, 0.041254502404481176]
# (Julia drops the first newline after an opening triple quote, so each text starts with an extra blank line that is R's own)
const R = Dict{String,String}(
"fsn_d3" => raw"""

Fail-safe N Calculation Using the Rosenthal Approach

Observed Significance Level: <.001
Target Significance Level:   0.05

Fail-safe N: 598

""",
"fsn_m_d2" => raw"""

Fail-safe N Calculation Using the General Approach

Average Effect Size:         -0.71 (with file drawer: -0.21)
Amount of Heterogeneity:      0.3132 (with file drawer:  0.4214)
Observed Significance Level:  <.01 (with file drawer:  0.05)
Target Significance Level:    0.05

Fail-safe N: 26

""",
"hc_d3" => raw"""

    method  tau2 estimate    se  ci.lb  ci.ub 
rma   REML 0.313   -0.715 0.180 -1.067 -0.362 
hc      DL 0.309   -0.430 0.284 -1.156  0.295 

""",
"hc_digfit" => raw"""

    method tau2 estimate   se ci.lb ci.ub 
rma   REML 0.31    -0.71 0.18 -1.07 -0.36 
hc      DL 0.31    -0.43 0.28 -1.16  0.29 

""",
"het_d3" => raw"""

Test for Heteroscedastic Heterogeneity

Estimation method: Restricted maximum likelihood
Test type:         Score test
Bootstrapping:     No

X^2(df = 12) = 2.888, p = 0.996

""",
"het_vec_d2" => raw"""

Test for Heteroscedastic Heterogeneity

Estimation method: Restricted maximum likelihood
Test type:         Score test
Bootstrapping:     No

X^2(df = 12) = 2.89, p = 0.9963

""",
"vif_d3" => raw"""

ablat   year 
1.539  1.539 

""",
"vif_est2" => raw"""

ablat  year 
 1.54  1.54 

""",
"vif_fitdig" => raw"""

ablat  year 
 1.54  1.54 

""",
"reg_retfit" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     mixed-effects meta-regression model
Predictor: standard error

Mixed-Effects Model (k = 13; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.3082 (SE = 0.1697)
tau (square root of estimated tau^2 value):             0.5552
I^2 (residual heterogeneity / unaccounted variability): 92.05%
H^2 (unaccounted variability / sampling variability):   12.58
R^2 (amount of heterogeneity accounted for):            1.59%

Test for Residual Heterogeneity:
QE(df = 11) = 129.1743, p-val < .0001

Test of Moderators (coefficient 2):
QM(df = 1) = 0.6453, p-val = 0.4218

Model Results:

         estimate      se     zval    pval    ci.lb   ci.ub    
intrcpt   -0.5104  0.3101  -1.6460  0.0998  -1.1182  0.0974  . 
sei       -0.7632  0.9501  -0.8033  0.4218  -2.6254  1.0989    

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Test for Funnel Plot Asymmetry: z = -0.8033, p = 0.4218
Limit Estimate (as sei -> 0):   b = -0.5104 (CI: -1.1182, 0.0974)

""",
"reg_print_retfit" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     mixed-effects meta-regression model
Predictor: standard error

Mixed-Effects Model (k = 13; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.3082 (SE = 0.1697)
tau (square root of estimated tau^2 value):             0.5552
I^2 (residual heterogeneity / unaccounted variability): 92.05%
H^2 (unaccounted variability / sampling variability):   12.58
R^2 (amount of heterogeneity accounted for):            1.59%

Test for Residual Heterogeneity:
QE(df = 11) = 129.1743, p-val < .0001

Test of Moderators (coefficient 2):
QM(df = 1) = 0.6453, p-val = 0.4218

Model Results:

         estimate      se     zval    pval    ci.lb   ci.ub    
intrcpt   -0.5104  0.3101  -1.6460  0.0998  -1.1182  0.0974  . 
sei       -0.7632  0.9501  -0.8033  0.4218  -2.6254  1.0989    

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Test for Funnel Plot Asymmetry: z = -0.8033, p = 0.4218
Limit Estimate (as sei -> 0):   b = -0.5104 (CI: -1.1182, 0.0974)

""",
"reg_noretfit_print_retfit" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     mixed-effects meta-regression model
Predictor: standard error

Mixed-Effects Model (k = 13; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.3082 (SE = 0.1697)
tau (square root of estimated tau^2 value):             0.5552
I^2 (residual heterogeneity / unaccounted variability): 92.05%
H^2 (unaccounted variability / sampling variability):   12.58
R^2 (amount of heterogeneity accounted for):            1.59%

Test for Residual Heterogeneity:
QE(df = 11) = 129.1743, p-val < .0001

Test of Moderators (coefficient 2):
QM(df = 1) = 0.6453, p-val = 0.4218

Model Results:

         estimate      se     zval    pval    ci.lb   ci.ub    
intrcpt   -0.5104  0.3101  -1.6460  0.0998  -1.1182  0.0974  . 
sei       -0.7632  0.9501  -0.8033  0.4218  -2.6254  1.0989    

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Test for Funnel Plot Asymmetry: z = -0.8033, p = 0.4218
Limit Estimate (as sei -> 0):   b = -0.5104 (CI: -1.1182, 0.0974)

""",
"reg_vec_vi_retfit" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     mixed-effects meta-regression model
Predictor: sampling variance

Mixed-Effects Model (k = 13; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.3247 (SE = 0.1758)
tau (square root of estimated tau^2 value):             0.5698
I^2 (residual heterogeneity / unaccounted variability): 92.80%
H^2 (unaccounted variability / sampling variability):   13.89
R^2 (amount of heterogeneity accounted for):            0.00%

Test for Residual Heterogeneity:
QE(df = 11) = 142.7088, p-val < .0001

Test of Moderators (coefficient 2):
QM(df = 1) = 0.1821, p-val = 0.6695

Model Results:

         estimate      se     zval    pval    ci.lb    ci.ub     
intrcpt   -0.6554  0.2306  -2.8424  0.0045  -1.1073  -0.2035  ** 
vi        -0.5582  1.3079  -0.4268  0.6695  -3.1216   2.0052     

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Test for Funnel Plot Asymmetry: z = -0.4268, p = 0.6695
Limit Estimate (as vi -> 0):    b = -0.6554 (CI: -1.1073, -0.2035)

""",
"reg_fe_retfit" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     fixed-effects meta-regression model
Predictor: standard error

Fixed-Effects with Moderators Model (k = 13)

I^2 (residual heterogeneity / unaccounted variability): 91.48%
H^2 (unaccounted variability / sampling variability):   11.74
R^2 (amount of heterogeneity accounted for):            7.43%

Test for Residual Heterogeneity:
QE(df = 11) = 129.1743, p-val < .0001

Test of Moderators (coefficient 2):
QM(df = 1) = 23.0587, p-val < .0001

Model Results:

         estimate      se     zval    pval    ci.lb    ci.ub      
intrcpt   -0.1909  0.0642  -2.9728  0.0030  -0.3168  -0.0651   ** 
sei       -2.1120  0.4398  -4.8019  <.0001  -2.9741  -1.2500  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Test for Funnel Plot Asymmetry: z = -4.8019, p < .0001
Limit Estimate (as sei -> 0):   b = -0.1909 (CI: -0.3168, -0.0651)

""",
"reg_lm_retfit" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
    Min      1Q  Median      3Q     Max 
-6.7290 -1.0492  0.7798  1.9944  5.3354 

Coefficients:
         Estimate Std. Error t value Pr(>|t|)
Xintrcpt  -0.1909     0.2201  -0.868    0.404
Xsei      -2.1120     1.5072  -1.401    0.189

Residual standard error: 3.427 on 11 degrees of freedom
Multiple R-squared:  0.5128,	Adjusted R-squared:  0.4242 
F-statistic: 5.788 on 2 and 11 DF,  p-value: 0.01917

Test for Funnel Plot Asymmetry: t = -1.4013, df = 11, p = 0.1887
Limit Estimate (as sei -> 0):   b = -0.1909 (CI: -0.6753, 0.2935)

""",
"reg_lm_vec" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
    Min      1Q  Median      3Q     Max 
-6.7290 -1.0492  0.7798  1.9944  5.3354 

Coefficients:
     Estimate Std. Error t value Pr(>|t|)
X     -0.1909     0.2201  -0.868    0.404
Xsei  -2.1120     1.5072  -1.401    0.189

Residual standard error: 3.427 on 11 degrees of freedom
Multiple R-squared:  0.5128,	Adjusted R-squared:  0.4242 
F-statistic: 5.788 on 2 and 11 DF,  p-value: 0.01917

Test for Funnel Plot Asymmetry: t = -1.4013, df = 11, p = 0.1887
Limit Estimate (as sei -> 0):   b = -0.1909 (CI: -0.6753, 0.2935)

""",
"reg_lm_ni" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: inverse of the square root sample size

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
    Min      1Q  Median      3Q     Max 
-7.7187 -0.7410  0.0351  1.1376  3.5780 

Coefficients:
    Estimate Std. Error t value Pr(>|t|)  
X    -0.1271     0.1652  -0.770   0.4576  
Xni -36.2046    13.7871  -2.626   0.0236 *
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 2.917 on 11 degrees of freedom
Multiple R-squared:  0.647,	Adjusted R-squared:  0.5829 
F-statistic: 10.08 on 2 and 11 DF,  p-value: 0.003254

Test for Funnel Plot Asymmetry: t = -2.6260, df = 11, p = 0.0236
Limit Estimate (as ni -> inf):  b = -0.1271 (CI: -0.4907, 0.2364)

""",
"reg_lm_ninv" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: inverse of the sample size

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
    Min      1Q  Median      3Q     Max 
-7.5719 -2.3156  0.1523  1.2497  5.7867 

Coefficients:
       Estimate Std. Error t value Pr(>|t|)  
X       -0.3491     0.1490  -2.342    0.039 *
Xninv -565.9543   390.7257  -1.448    0.175  
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 3.409 on 11 degrees of freedom
Multiple R-squared:  0.5178,	Adjusted R-squared:  0.4301 
F-statistic: 5.905 on 2 and 11 DF,  p-value: 0.01811

Test for Funnel Plot Asymmetry: t = -1.4485, df = 11, p = 0.1754
Limit Estimate (as ni -> inf):  b = -0.3491 (CI: -0.6771, -0.0211)

""",
"reg_lm_6" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
      1       2       3       4       5       6 
 0.5299 -1.0812 -0.1690 -3.7163  3.3268  1.1098 

Coefficients:
     Estimate Std. Error t value Pr(>|t|)  
X     -0.8249     0.2868  -2.877   0.0452 *
Xsei  -0.6427     1.7559  -0.366   0.7329  
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 2.626 on 4 degrees of freedom
Multiple R-squared:  0.8711,	Adjusted R-squared:  0.8066 
F-statistic: 13.51 on 2 and 4 DF,  p-value: 0.01662

Test for Funnel Plot Asymmetry: t = -0.3660, df = 4, p = 0.7329
Limit Estimate (as sei -> 0):   b = -0.8249 (CI: -1.6212, -0.0287)

""",
"reg_lm_3" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
      1       2       3 
 0.5984 -0.1681 -0.4303 

Coefficients:
     Estimate Std. Error t value Pr(>|t|)
X      -2.467      1.449  -1.703    0.338
Xsei    2.166      2.726   0.795    0.573

Residual standard error: 0.756 on 1 degrees of freedom
Multiple R-squared:  0.971,	Adjusted R-squared:  0.9131 
F-statistic: 16.75 on 2 and 1 DF,  p-value: 0.1702

Test for Funnel Plot Asymmetry: t =  0.7946, df = 1, p = 0.5725
Limit Estimate (as sei -> 0):   b = -2.4667 (CI: -20.8765, 15.9431)

""",
"reg_mods_lm" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
    Min      1Q  Median      3Q     Max 
-2.3789 -0.7790 -0.1131  0.5105  2.9645 

Coefficients:
          Estimate Std. Error t value Pr(>|t|)   
Xintrcpt 16.839141  18.120506   0.929  0.37699   
Xablat   -0.032409   0.006826  -4.748  0.00105 **
Xyear    -0.008280   0.009127  -0.907  0.38794   
Xsei     -0.812381   0.766132  -1.060  0.31660   
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 1.673 on 9 degrees of freedom
Multiple R-squared:  0.905,	Adjusted R-squared:  0.8628 
F-statistic: 21.44 on 4 and 9 DF,  p-value: 0.0001272

Test for Funnel Plot Asymmetry: t = -1.0604, df = 9, p = 0.3166

""",
"reg_mods" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     mixed-effects meta-regression model
Predictor: standard error

Mixed-Effects Model (k = 13; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0.1214 (SE = 0.0953)
tau (square root of estimated tau^2 value):             0.3484
I^2 (residual heterogeneity / unaccounted variability): 72.97%
H^2 (unaccounted variability / sampling variability):   3.70
R^2 (amount of heterogeneity accounted for):            61.26%

Test for Residual Heterogeneity:
QE(df = 9) = 25.1795, p-val = 0.0028

Test of Moderators (coefficients 2:4):
QM(df = 3) = 11.5464, p-val = 0.0091

Model Results:

         estimate       se     zval    pval     ci.lb    ci.ub     
intrcpt   -0.0658  31.3460  -0.0021  0.9983  -61.5028  61.3713     
ablat     -0.0276   0.0106  -2.6019  0.0093   -0.0485  -0.0068  ** 
year       0.0002   0.0158   0.0111  0.9911   -0.0308   0.0311     
sei       -0.3650   0.7896  -0.4623  0.6439   -1.9126   1.1826     

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Test for Funnel Plot Asymmetry: z = -0.4623, p = 0.6439

""",
"reg_mod1_lm" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
     Min       1Q   Median       3Q      Max 
-2.33403 -1.31494 -0.07237  0.71295  2.70173 

Coefficients:
          Estimate Std. Error t value Pr(>|t|)    
Xintrcpt  0.400431   0.144175   2.777 0.019538 *  
Xablat   -0.027850   0.004578  -6.083 0.000118 ***
Xsei     -0.825714   0.759184  -1.088 0.302275    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 1.658 on 10 degrees of freedom
Multiple R-squared:  0.8963,	Adjusted R-squared:  0.8652 
F-statistic: 28.82 on 3 and 10 DF,  p-value: 3.097e-05

Test for Funnel Plot Asymmetry: t = -1.0876, df = 10, p = 0.3023

""",
"reg_lm_d2" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
    Min      1Q  Median      3Q     Max 
-6.7290 -1.0492  0.7798  1.9944  5.3354 

Coefficients:
         Estimate Std. Error t value Pr(>|t|)
Xintrcpt  -0.1909     0.2201  -0.868    0.404
Xsei      -2.1120     1.5072  -1.401    0.189

Residual standard error: 3.427 on 11 degrees of freedom
Multiple R-squared:  0.5128,	Adjusted R-squared:  0.4242 
F-statistic: 5.788 on 2 and 11 DF,  p-value: 0.01917

Test for Funnel Plot Asymmetry: t = -1.40, df = 11, p = 0.19
Limit Estimate (as sei -> 0):   b = -0.19 (CI: -0.68, 0.29)

""",
"reg_lm_small_p" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
     Min       1Q   Median       3Q      Max 
-0.08093 -0.03921 -0.00080  0.02757  0.09630 

Coefficients:
     Estimate Std. Error t value Pr(>|t|)    
X    0.290311   0.007423   39.11   <2e-16 ***
Xsei 2.050228   0.034936   58.69   <2e-16 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.04587 on 28 degrees of freedom
Multiple R-squared:  0.9998,	Adjusted R-squared:  0.9998 
F-statistic: 8.207e+04 on 2 and 28 DF,  p-value: < 2.2e-16

Test for Funnel Plot Asymmetry: t = 58.6853, df = 28, p < .0001
Limit Estimate (as sei -> 0):   b = 0.2903 (CI: 0.2751, 0.3055)

""",
"reg_lm_sig" => raw"""

Regression Test for Funnel Plot Asymmetry

Model:     weighted regression with multiplicative dispersion
Predictor: standard error

Call:
lm(formula = yi ~ 0 + X, weights = 1/vi)

Weighted Residuals:
     Min       1Q   Median       3Q      Max 
-0.50339 -0.12770  0.02618  0.11111  0.38405 

Coefficients:
     Estimate Std. Error t value Pr(>|t|)    
X     0.21751    0.03335   6.522 1.18e-06 ***
Xsei  5.34039    0.16237  32.890  < 2e-16 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.215 on 23 degrees of freedom
Multiple R-squared:  0.999,	Adjusted R-squared:  0.9989 
F-statistic: 1.097e+04 on 2 and 23 DF,  p-value: < 2.2e-16

Test for Funnel Plot Asymmetry: t = 32.8901, df = 23, p < .0001
Limit Estimate (as sei -> 0):   b = 0.2175 (CI: 0.1485, 0.2865)

""",
)
@testset "jl-bias-prints" begin
@testset "digits= and ret_fit= against R 5.3-4 text" begin
    @test q(() -> rtext_fsn(fsn(yi; vi=vi, digits=3))) == R["fsn_d3"]
    @test q(() -> rtext_fsn(fsn(f; digits=(est=2, pval=2)))) == R["fsn_m_d2"]
    @test q(() -> rtext_hc(hc(f; digits=3))) == R["hc_d3"]
    @test q(() -> rtext_hc(hc(rma_uni(yi, vi; digits=2)))) == R["hc_digfit"]
    @test q(() -> rtext_hettest(hettest(f; boot=false, digits=3))) == R["het_d3"]
    @test q(() -> rtext_hettest(hettest(yi; vi=vi, boot=false, digits=(est=2, test=2)))) == R["het_vec_d2"]
    @test q(() -> rtext_vif(vif(fm; digits=3))) == R["vif_d3"]
    @test q(() -> rtext_vif(vif(fm; digits=(est=2,)))) == R["vif_est2"]
    @test q(() -> rtext_vif(vif(rma_uni(yi, vi; mods="~ ablat + year", data=D, digits=2)))) == R["vif_fitdig"]
    @test q(() -> rtext_regtest(regtest(f; ret_fit=true))) == R["reg_retfit"]
    @test q(() -> rtext_regtest(regtest(f); ret_fit=true)) == R["reg_print_retfit"]
    @test q(() -> rtext_regtest(regtest(f; ret_fit=false); ret_fit=true)) == R["reg_noretfit_print_retfit"]
    @test q(() -> rtext_regtest(regtest(yi; vi=vi, predictor="vi", ret_fit=true))) == R["reg_vec_vi_retfit"]
    @test q(() -> rtext_regtest(regtest(rma_uni(yi, vi; method="FE"); ret_fit=true))) == R["reg_fe_retfit"]
    @test q(() -> rtext_regtest(regtest(f; model="lm", ret_fit=true))) == R["reg_lm_retfit"]
    @test q(() -> rtext_regtest(regtest(yi; vi=vi, model="lm", ret_fit=true))) == R["reg_lm_vec"]
    @test q(() -> rtext_regtest(regtest(yi; vi=vi, ni=ni, predictor="sqrtninv", model="lm", ret_fit=true))) == R["reg_lm_ni"]
    @test q(() -> rtext_regtest(regtest(yi; vi=vi, ni=ni, predictor="ninv", model="lm", ret_fit=true))) == R["reg_lm_ninv"]
    @test q(() -> rtext_regtest(regtest(yi[1:6]; vi=vi[1:6], model="lm", ret_fit=true))) == R["reg_lm_6"]
    @test q(() -> rtext_regtest(regtest(yi[1:3]; vi=vi[1:3], model="lm", ret_fit=true))) == R["reg_lm_3"]
    @test q(() -> rtext_regtest(regtest(fm; model="lm", ret_fit=true))) == R["reg_mods_lm"]
    @test q(() -> rtext_regtest(regtest(fm; ret_fit=true))) == R["reg_mods"]
    @test q(() -> rtext_regtest(regtest(fm1; model="lm", ret_fit=true))) == R["reg_mod1_lm"]
    @test q(() -> rtext_regtest(regtest(f; model="lm", ret_fit=true, digits=2))) == R["reg_lm_d2"]
    @test q(() -> rtext_regtest(regtest(ys1; vi=vs1, model="lm", ret_fit=true))) == R["reg_lm_small_p"]
    @test q(() -> rtext_regtest(regtest(ys2; vi=vs2, model="lm", ret_fit=true))) == R["reg_lm_sig"]
end

@testset "subset_list_rma: negative and zero indices (R: x[-1])" begin
    l1 = q(() -> leave1out(f))
    est(r) = getfield(r, :nt).estimate
    sl(r) = r isa MP.RmaList ? getfield(r, :nt).slab : r["slab"]
    r = MP.subset_list_rma(l1, -1)
    @test r isa MP.RmaList
    @test length(est(r)) == 12 && sl(r) == sl(l1)[2:13]
    @test est(r)[1] ≈ -0.6540312004 atol=1e-9          # R: leave1out(f)[-1]$estimate[1]
    r = MP.subset_list_rma(l1, -(1:3))
    @test length(est(r)) == 10 && sl(r) == sl(l1)[4:13]
    @test est(r)[1] ≈ -0.6284094079 atol=1e-9
    r = MP.subset_list_rma(l1, -13)
    @test length(est(r)) == 12
    @test est(r)[end] ≈ -0.7598120973 atol=1e-9
    @test MP.subset_list_rma(l1, -(1:13)) === nothing   # R: NULL
    @test length(est(MP.subset_list_rma(l1, -20))) == 13  # R: an out-of-range negative index is ignored
    @test length(est(MP.subset_list_rma(l1, [0, -1]))) == 12
    r = MP.subset_list_rma(l1, [0, 2, 3])               # R: 0 is dropped
    @test length(est(r)) == 2
    @test est(r)[1] ≈ -0.6540312004 atol=1e-9
    @test est(r)[2] ≈ -0.6855544180 atol=1e-9
    @test MP.subset_list_rma(l1, 0) === nothing
    e = try MP.subset_list_rma(l1, [-1, 2]); "" catch err; err isa ArgumentError ? err.msg : "WRONG " * string(typeof(err)) end
    @test e == "only 0's may be mixed with negative subscripts"
    @test MP.subset_list_rma(l1, 14) === nothing        # unchanged: reaches outside the object (R: NA label -> NULL)
    @test length(est(MP.subset_list_rma(l1, 2:4))) == 3  # unchanged
    inf = q(() -> influence(f))["inf"]
    ri = MP.subset_list_rma(inf, -1)                    # matrix element: rows dropped
    @test ri isa MP.RmaList && length(getfield(ri, :nt).dffits) == 12 && getfield(ri, :nt).slab == inf["slab"][2:13]
end
end
