# SPDX-License-Identifier: GPL-2.0-only
# J24 (10 December 2026): port faults of rma.uni methods found by the Julia sweep (lane jl-sweep-unimethods-10dec). Expected
# text is what R 4.6.0 / metafor 5.3-4 prints for the same calls (options(width = 80); live R, not the port):
#   (1) Inf in the coefficient table is padded to digits + 1 (fmtx), (2) a matrix `mods` without column names is named
#   ".1", ".2" (a lone column "": .make.unique()), (3) the fit-statistics block wraps at width 80, (4) blup() of a negative vi gives NA,
#   (5) confint(type = "genq") with a vi of 0 keeps the tau^2 interval and gives NA for I^2 / H^2, (6) anova() with no residual
#   df gives F(df1 = 1, df2 = 0) and p-val = NA, (7) anova(full, reduced) R2 is NaN without residual df, (8) predict(, na.exclude)
#   keeps pi.se for rows with a missing yi, (9) an unknown control name is silent and the tau2.min warning has 4 digits,
#   (11) the dfbs data frame names go through make.names().
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j24_unifaults.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
txt(x) = rstrip(sprint(show, MIME"text/plain"(), x), '\n')
rt(s) = rstrip(s, '\n')
nm(x) = String.(collect(keys(x)))
vv = [0.05, 0.08, 0.04, 0.1, 0.06, 0.09, 0.07, 0.05]
yi5 = [0.1, 0.3, 0.2, 0.5, 0.4]; M = [1.0 2; 2 1; 3 4; 4 3; 5 7]
yi8 = [0.1, 0.4, -0.2, 0.3, 0.6, 0, 0.2, 0.5]

@testset "J24-1 Inf is padded to digits + 1 in the coefficient table" begin
    f = quiet(() -> MP.rma(fill(0.25, 8), vv; method="DL", test="knha"))
    @test txt(f) == raw"""

Random-Effects Model (k = 8; tau^2 estimator: DL)

tau^2 (estimated amount of total heterogeneity): 0 (SE = 0.0334)
tau (square root of estimated tau^2 value):      0
I^2 (total heterogeneity / total variability):   0.00%
H^2 (total variability / sampling variability):  1.00

Test for Heterogeneity:
Q(df = 7) = 0.0000, p-val = 1.0000

Model Results:

estimate      se   tval  df    pval   ci.lb   ci.ub      
  0.2500  0.0000    Inf   7  <.0001  0.2500  0.2500  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1"""
    @test txt(MP.summary(f)) == raw"""

Random-Effects Model (k = 8; tau^2 estimator: DL)

  logLik  deviance       AIC       BIC      AICc   
  3.6081   -0.0000   -3.2163   -3.0574   -0.8163   

tau^2 (estimated amount of total heterogeneity): 0 (SE = 0.0334)
tau (square root of estimated tau^2 value):      0
I^2 (total heterogeneity / total variability):   0.00%
H^2 (total variability / sampling variability):  1.00

Test for Heterogeneity:
Q(df = 7) = 0.0000, p-val = 1.0000

Model Results:

estimate      se   tval  df    pval   ci.lb   ci.ub      
  0.2500  0.0000    Inf   7  <.0001  0.2500  0.2500  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1"""
end

@testset "J24-2 unnamed matrix mods are named .1, .2" begin
    f = quiet(() -> MP.rma(yi5, fill(0.04, 5); mods=M))
    @test f.coefnames == ["intrcpt", ".1", ".2"]
    @test txt(f) == raw"""

Mixed-Effects Model (k = 5; tau^2 estimator: REML)

tau^2 (estimated amount of residual heterogeneity):     0 (SE = 0.0400)
tau (square root of estimated tau^2 value):             0
I^2 (residual heterogeneity / unaccounted variability): 0.00%
H^2 (unaccounted variability / sampling variability):   1.00
R^2 (amount of heterogeneity accounted for):            0.00%

Test for Residual Heterogeneity:
QE(df = 2) = 0.1221, p-val = 0.9408

Test of Moderators (coefficients 2:3):
QM(df = 2) = 2.3779, p-val = 0.3045

Model Results:

         estimate      se     zval    pval    ci.lb   ci.ub    
intrcpt    0.0465  0.2103   0.2209  0.8251  -0.3658  0.4587    
.1         0.1612  0.1117   1.4433  0.1489  -0.0577  0.3800    
.2        -0.0676  0.0767  -0.8820  0.3778  -0.2180  0.0827    

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1"""
    @test txt(MP.summary(f)) == raw"""

Mixed-Effects Model (k = 5; tau^2 estimator: REML)

  logLik  deviance       AIC       BIC      AICc   
  1.3200   -2.6399    5.3601    0.1327   45.3601   

tau^2 (estimated amount of residual heterogeneity):     0 (SE = 0.0400)
tau (square root of estimated tau^2 value):             0
I^2 (residual heterogeneity / unaccounted variability): 0.00%
H^2 (unaccounted variability / sampling variability):   1.00
R^2 (amount of heterogeneity accounted for):            0.00%

Test for Residual Heterogeneity:
QE(df = 2) = 0.1221, p-val = 0.9408

Test of Moderators (coefficients 2:3):
QM(df = 2) = 2.3779, p-val = 0.3045

Model Results:

         estimate      se     zval    pval    ci.lb   ci.ub    
intrcpt    0.0465  0.2103   0.2209  0.8251  -0.3658  0.4587    
.1         0.1612  0.1117   1.4433  0.1489  -0.0577  0.3800    
.2        -0.0676  0.0767  -0.8820  0.3778  -0.2180  0.0827    

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1"""
    @test txt(MP.anova(f; X=[1, 1, 2])) == raw"""

Hypothesis:                           
1: intrcpt + .1 + 2*.2 = 0 

Results:
   estimate     se   zval   pval   
1:   0.0724 0.1729 0.4186 0.6755   

Test of Hypothesis:
QM(df = 1) = 0.1752, p-val = 0.6755"""
    @test txt(MP.anova(f; X=[1.0 1 2; 0 1 0])) == raw"""

Hypotheses:                           
1: intrcpt + .1 + 2*.2 = 0 
2:                  .1 = 0 

Results:
   estimate     se   zval   pval   
1:   0.0724 0.1729 0.4186 0.6755   
2:   0.1612 0.1117 1.4433 0.1489   

Omnibus Test of Hypotheses:
QM(df = 2) = 8.1763, p-val = 0.0168"""
    @test join(vcat(nm(MP.dfbetas(f)), "--", nm(MP.influence(f).dfbs)), "\n") == raw"""intrcpt
X.1
X.2
slab
digits
--
intrcpt
X.1
X.2
slab
digits"""
    f1 = quiet(() -> MP.rma(yi5, fill(0.04, 5); mods=reshape([1.0, 2, 3, 4, 5], :, 1)))
    @test f1.coefnames == ["intrcpt", ""]          # R: a lone unnamed column keeps the empty name
end

@testset "J24-3 the fit-statistics block wraps at width 80" begin
    f = quiet(() -> MP.rma(yi8, 1e-10 .* [1, 2, 3, 1.5, 2.5, 4, 1.2, 0.8]; method="FE"))
    @test txt(MP.summary(f)) == raw"""

Fixed-Effects Model (k = 8)

          logLik          deviance               AIC               BIC   
-1215299811.3205   2430599787.6858   2430599624.6410   2430599624.7204   
            AICc   
 2430599625.3076   

I^2 (total heterogeneity / total variability):   100.00%
H^2 (total variability / sampling variability):  347228541.10

Test for Heterogeneity:
Q(df = 7) = 2430599787.6858, p-val < .0001

Model Results:

estimate      se        zval    pval   ci.lb   ci.ub      
  0.2799  0.0000  64039.5728  <.0001  0.2799  0.2799  *** 

---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1"""
end

@testset "J24-4 blup() with a negative vi gives NA and warns" begin
    v2 = fill(0.05, 8); v2[3] = -0.01
    f = quiet(() -> MP.rma(yi8, v2; method="HE"))
    b = @test_logs (:warn, "NaNs produced") MP.blup(f)
    @test txt(b) == raw"""

     pred     se   pi.lb  pi.ub 
1  0.1364 0.1450 -0.1478 0.4207 
2  0.2429 0.1450 -0.0413 0.5271 
3 -0.4037     NA      NA     NA 
4  0.2074 0.1450 -0.0768 0.4916 
5  0.3139 0.1450  0.0296 0.5981 
6  0.1010 0.1450 -0.1833 0.3852 
7  0.1719 0.1450 -0.1123 0.4561 
8  0.2784 0.1450 -0.0058 0.5626 """
end

@testset "J24-5 confint(type = genq) with a vi of 0" begin
    v3 = fill(0.05, 8); v3[3] = 0.0
    w = [q > 0 ? 1 / sqrt(q) : 1.0 for q in v3]
    f = quiet(() -> MP.rma(yi8, v3; method="GENQ", weights=w))
    @test txt(MP.confint(f)) == raw"""

       estimate  ci.lb  ci.ub 
tau^2    0.0052 0.0000 0.1892 
tau      0.0723 0.0000 0.4349 
I^2(%)       NA     NA     NA 
H^2          NA     NA     NA """
end

@testset "J24-6 anova() with no residual degrees of freedom" begin
    for (t, key) in (("t", raw"""

Test of Moderators (coefficient 2):
F(df1 = 1, df2 = 0) = 1.2308, p-val = NA"""), ("knha", raw"""

Test of Moderators (coefficient 2):
F(df1 = 1, df2 = 0) = NA, p-val = NA"""), ("z", raw"""

Test of Moderators (coefficient 2):
QM(df = 1) = 1.2308, p-val = 0.2673"""))
        f = quiet(() -> MP.rma([0.1, 0.5], [0.04, 0.09]; mods=[0.0, 1.0], method="FE", test=t))
        @test txt(quiet(() -> MP.anova(f))) == key
    end
end

@testset "J24-7 anova(full, reduced): R2 is NaN without residual df" begin
    yi = [0.1, 0.5, 0.3]; vi = [0.04, 0.09, 0.05]; x1 = [0.0, 1, 2]; x2 = [1.0, 0, 3]
    for (m, key) in (("FE", raw"""

        df    AIC     BIC    AICc logLik    LRT   pval     QE R^2 
Full     3 2.8911  0.1869 26.8911 1.5545               0.0000     
Reduced  2 1.6911 -0.1117 13.6911 1.1545 0.8000 0.3711 0.8000 NA% """), ("EE", raw"""

        df    AIC     BIC    AICc logLik    LRT   pval     QE R^2 
Full     3 2.8911  0.1869 26.8911 1.5545               0.0000     
Reduced  2 1.6911 -0.1117 13.6911 1.1545 0.8000 0.3711 0.8000 NA% """), ("CE", raw"""

        df    AIC     BIC    AICc logLik    LRT   pval     QE R^2 
Full     3 2.8911  0.1869 26.8911 1.5545               0.0000     
Reduced  2 1.6911 -0.1117 13.6911 1.1545 0.8000 0.3711 0.8000 NA% """))
        full = quiet(() -> MP.rma(yi, vi; mods=[x1 x2], method=m)); red = quiet(() -> MP.rma(yi, vi; mods=reshape(x1, :, 1), method=m))
        a = quiet(() -> MP.anova(full, red))
        @test isnan(a.R2)
        @test txt(a) == key
    end
end

@testset "J24-8 predict(na.exclude) keeps pi.se for the rows with a missing yi" begin
    ai = [4.0, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27]; bi = [119.0, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886]
    ci = [11.0, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29]; di = [128.0, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825]
    ablat = [44.0, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33]
    es = MP.escalc("RR"; ai=ai, bi=bi, ci=ci, di=di)
    yi = Union{Missing,Float64}[es.yi...]; yi[[1, 4]] .= missing
    f = quiet(() -> MP.rma(yi, es.vi; mods=ablat, method="REML", na_action="na.exclude"))
    p = MP.predict(f; na_action="na.exclude")
    exp_ = parse.(Float64, split(raw"""0.3815680146
0.4339397382
0.3744586330
0.4176709613
0.3807089079
0.3815680146
0.3623185529
0.3807089079
0.3512162364
0.3744586330
0.3648183757
0.3537436216
0.3537436216""", "\n"))
    @test length(p.pred) == 13 && isnan(p.pred[1]) && isnan(p.pred[4])
    @test all(isfinite, p.pi_se)
    @test maximum(abs.(p.pi_se .- exp_)) < 1e-6        # R prints these to ten digits; the fit is closed form up to the REML optimiser
    po = MP.predict(quiet(() -> MP.rma(yi, es.vi; mods=ablat, method="REML")))
    @test length(po.pred) == 11 && length(po.pi_se) == 13
end

@testset "J24-9 warnings" begin
    yi = [0.1, 0.4, -0.2, 0.3, 0.6]; vi = [0.04, 0.05, 0.03, 0.06, 0.04]
    @test_logs MP.rma(yi, vi; control=(foo=1,))
    @test_logs MP.rma(yi, vi; control=Dict("foo" => 1, "bar" => 2))
    @test_logs (:warn, "Value of 'tau2.min' constrained to -min(vi) = -0.0300.") MP.rma(yi, vi; method="REML", control=(tau2_min=-0.5,))
end

@testset "J24-11 dfbs names go through make.names()" begin
    d = MP.load_dataset("dat.bcg"); ablat = d.ablat; alloc = d.alloc
    es = MP.escalc("RR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg)
    g = quiet(() -> MP.rma(es.yi, es.vi; mods="~ ablat + I(ablat^2)", data=(ablat=ablat,), method="REML"))
    @test join(nm(MP.dfbetas(g)), "\n") == raw"""intrcpt
ablat
I.ablat.2.
slab
digits"""
    @test join(nm(MP.influence(g).dfbs), "\n") == raw"""intrcpt
ablat
I.ablat.2.
slab
digits"""
    g2 = quiet(() -> MP.rma(es.yi, es.vi; mods="~ factor(alloc) + log(ablat)", data=(ablat=ablat, alloc=alloc)))
    @test join(nm(MP.dfbetas(g2)), "\n") == raw"""intrcpt
factor.alloc.random
factor.alloc.systematic
log.ablat.
slab
digits"""
end
