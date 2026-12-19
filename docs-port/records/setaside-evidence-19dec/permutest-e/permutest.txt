# permutest, PermutestRmaUni: R2 (no-intercept one-column X), R1 (argsweep rma.ls); five rma.ls cases not covered

Covering records with failing cases:
- permutest and PermutestRmaUni (both): `permutest_fresh` (33/40; lane jl-fits-j24), 7 failing: U_noint/permutest-it, U_noint/permutest-print, L_re/permutest-it, L_ml/permutest-it, L_m_re/permutest-it, L_m_re/permutest-att, L_m_ml/permutest-it.
- permutest only: `argsweep_permutest_fresh` (15/17; lane jl-predict-print-r2-12dec), 2 failing: permutest.rma.ls::btt, permutest.rma.ls::att.
- No failing case: `PermutestRmaUni_fresh` 21/21, `j25_robust_mv_nomethod` 108/108.

## R2 : U_noint/permutest-it and U_noint/permutest-print (both names)

Live R (logs/01-r2-faults.log, section 4): `permutest(rma.uni(yi, vi, mods = ~ ablat - 1), iter = 300)` stops with `incorrect number of dimensions`, raised at `X[sample(x$k), ]`.
Root cause in `permutest.rma.uni` (metafor 5.3-4): line 41 builds `X` as `as.data.frame(x$X)[do.call(order, as.data.frame(x$X)), ]` without `drop = FALSE`, so a one-column X becomes a vector, and line 252 then indexes it as a matrix.
Same fit with two columns, with an intercept plus one covariate, or intercept only: no error (log). The `exact = FALSE` default branch fails the same way. A model with one column and no intercept is valid input, so this is an R fault.
Port (logs/02-port-demo.log section 4): returns the result for the iter case and the print case.
Working behaviour: R's `permutest.rma.uni` with `drop = FALSE` added at both places in a copy of the function (R/02-r-repaired.R) gives, for the same seed, the same QM, QMp, pval, beta, se, zval, ci.lb and ci.ub as the port,
for the iter call and for the printed object, both at rtol 1e-9 (evidence/r2-port-vs-repaired-R.txt, second section; out/r-permutest-noint-repaired.tsv, out/jl-permutest-noint.tsv); pval 0.003333 (iter case) and 0.01 (print case) match exactly.

## R1 : argsweep, permutest.rma.ls::btt and permutest.rma.ls::att (name permutest)

Agreed jitter (relative 1e-12 * U(-1,1) on every non-integer input element of the lane's data, which are yi and vi; set.seed(s), s = 1..20; seed 0 = no jitter), R/07-jitter-argsweep-permutest.R, one R process per seed (out/rjit-argsweep-<seed>.tsv).
The permutation seed inside each case is fixed (set.seed(1234) before the call, as in the lane). Seed 0 reproduces the lane oracle to 4.0e-15 relative on all 156 and 155 compared elements.
Gap = |port - R seed 0| as in the lane's results-jl-argsweep.json; movement = largest |R seed s - R seed 0|, s = 1..20 (evidence/jitter-argsweep-permutest.tsv).

| case | element | gap | R max move | move/gap | seeds reaching gap | verdict |
|---|---|---|---|---|---|---|
| permutest.rma.ls::btt | pval_alpha[1] port=0.7 R=0.6 | 0.1 | 0.1 | 1 | 0/20 | NOT NOISE BY RULE (discrete output) |
| permutest.rma.ls::btt | se_alpha[1] port=3.419695644 R=3.41990573 | 0.00021 | 0.00032 | 1.52 | 3/20 | FOUND |
| permutest.rma.ls::btt | zval_alpha[1] port=-0.7434875001 R=-0.7434418276 | 4.57e-05 | 6.956e-05 | 1.52 | 3/20 | FOUND |
| permutest.rma.ls::btt | ci_lb_alpha[1] port=-9.244981266 R=-9.245393027 | 0.000412 | 0.0006272 | 1.52 | 3/20 | FOUND |
| permutest.rma.ls::btt | ci_ub_alpha[1] port=4.159979335 R=4.160391095 | 0.000412 | 0.0006272 | 1.52 | 3/20 | FOUND |
| permutest.rma.ls::btt | QS[1] port=8.419741166e-05 R=8.418608039e-05 | 1.13e-08 | 1.728e-08 | 1.53 | 5/20 | FOUND |
| permutest.rma.ls::btt | QS_perm[1] port=8.419741166e-05 R=8.418608039e-05 | 1.13e-08 | 1.728e-08 | 1.53 | 5/20 | FOUND |
| permutest.rma.ls::att | se_alpha[1] port=1.979979965 R=1.980125175 | 0.000145 | 0.0002932 | 2.02 | 11/20 | FOUND |
| permutest.rma.ls::att | zval_alpha[1] port=-0.9555753242 R=-0.9555052497 | 7.01e-05 | 0.0001415 | 2.02 | 11/20 | FOUND |
| permutest.rma.ls::att | ci_lb_alpha[1] port=-5.772709419 R=-5.772994029 | 0.000285 | 0.0005747 | 2.02 | 11/20 | FOUND |
| permutest.rma.ls::att | ci_ub_alpha[1] port=1.988669425 R=1.988954028 | 0.000285 | 0.0005747 | 2.02 | 11/20 | FOUND |
| permutest.rma.ls::att | QS[1] port=7.757226845e-05 R=7.75567768e-05 | 1.55e-08 | 3.136e-08 | 2.02 | 11/20 | FOUND |
| permutest.rma.ls::att | QS_perm[1] port=7.757226845e-05 R=7.75567768e-05 | 1.55e-08 | 3.136e-08 | 2.02 | 11/20 | FOUND |

Every failing element of both cases is reached by R's own movement. For btt, `pval_alpha[1]` is a permutation p-value out of 10 draws: R gives 0.6 at seed 0 and 0.7 in 11 of the 20 jittered seeds (the port gives 0.7), so the port's value is one of R's two values.
The other permutation lane (jl-small-types-13dec/permutest) lists discrete outputs as "not noise by rule"; here the rule as written (movement at least the gap) is met, so I set the case aside and flag the one discrete element for the owner.

## Not covered : the five rma.ls cases of permutest_fresh (names permutest and PermutestRmaUni)

L_re/permutest-it, L_ml/permutest-it, L_m_re/permutest-it, L_m_re/permutest-att, L_m_ml/permutest-it. A fit that is a location-scale model (rma.ls), refitted at each permutation.
The other agent's jitter evidence (planning/w5/jl-small-types-13dec/permutest/evidence-permutest.tsv, seeds 0..20, set.seed(10000 + s)) was read, not rerun. It has, per case, failing elements that R's movement does not reach (verdict NOT MET), and discrete p-values:

| case | elements reached (FOUND) | not reached (NOT MET) | discrete p-values (not noise by rule) | not tested |
|---|---|---|---|---|
| L_re/permutest-it | 22 | 4 | 0 | 2 |
| L_ml/permutest-it | 19 | 4 | 0 | 2 |
| L_m_re/permutest-it | 1432 | 68 | 5 | 0 |
| L_m_re/permutest-att | 1432 | 68 | 5 | 0 |
| L_m_ml/permutest-it | 201 | 16 | 3 | 2 |

So none of the five qualifies under R1 as written, and they fit no other rule. They stay failing, so permutest and PermutestRmaUni are not complete.
