# cooks_distance and influence: R2 (na.fail error path) and R1 (ill-conditioned fits)

Covering records with failing cases:
- cooks_distance: `infl_cooks_distance_fresh` (34/39; lane jl-influence-bias-j24, 5 failing), `cooks_distance_fresh` (42/43; jl-resid-influence-allclasses-r4-j24, 1 failing), `j25_robust_mv_cooks` (2/3; jl-j25fixes-r4-j26, 1 failing). `cooks_distance_progbar_fresh` 3/3 and `argsweep_cooks_distance_fresh` 8/8 have none.
- influence: `infl_influence_fresh` (30/34; 4 failing). `influence_fresh` 40/40, `argsweep_influence_fresh` 6/6, `j25_robust_mv_nomethod` 108/108 have none.

## R2 : `options(na.action = "na.fail")` (3 cases)

| name | record | case id | R | port |
|---|---|---|---|---|
| cooks_distance | infl_cooks_distance_fresh | influence-cooks.distance-u_bcgna-193 | error `object 'out' not found` | error `Missing values in results.` |
| influence | infl_influence_fresh | influence-influence-u_bcgna-195 | error `object 'out' not found` | error `Missing values in results.` |
| influence | infl_influence_fresh | influence-influence-u_bcg_reml-209 | error `object 'out' not found` (data has no NA) | returns the result |

Live R (logs/01-r2-faults.log, section 3): in `influence.rma.uni`, `out` is assigned only inside `if (na.act == "na.omit")` and `if (na.act == "na.exclude" || na.act == "na.pass")`; with `na.fail` no branch assigns it, so the next line fails.
This happens for data without any missing value too (case 209; also `cooks.distance(fit)` and `rstandard(fit)` on the complete fit, log lines 74-75), so R's `na.fail` setting makes `influence()` unusable even where na.fail should do nothing.
`'Missing values in results.'` is the text R itself uses for na.fail in `rstandard` (log line 80), which is what the port gives when data are missing (193, 195). Without missing data (209) the port returns the values.
Working-behaviour check (logs/02-port-demo.log section 3; evidence/r2-port-vs-repaired-R.txt, third section): the port's na.fail result for the complete fit is identical to its na.omit result, and equal to R's own na.omit result to 1.2e-13 (cooks) and 6e-14 (dffits) relative, 13 of 13 elements, all nine fields.

## R1 : ill-conditioned fits, R moves at least the gap under the agreed jitter

Agreed jitter: relative 1e-12 * U(-1,1) on every non-integer input element, set.seed(s), s = 1..20, seed 0 = no jitter (R/03-jitter-infl.R, one R process per seed, 21 files out/rjit-<seed>.tsv).
Seed 0 reproduces the lane oracle to 4.4e-15 relative on every compared element (evidence/jitter-infl-summary.txt). Port values: current worktree HEAD (julia/04-port-values.jl, 05-port-values2.jl).
Per failing element the gap is |port - R seed 0| and the movement is the largest |R seed s - R seed 0| over s = 1..20 (evidence/jitter-infl-elements.tsv has every element with both numbers).

| name | record | case id | failing elements | of which R moves at least the gap | rule |
|---|---|---|---|---|---|
| cooks_distance | infl_cooks_distance_fresh | influence-cooks.distance-u_bcg_mod2-058 | 2 | 2 | R1 |
| cooks_distance | infl_cooks_distance_fresh | influence-cooks.distance-mv_fix-331 | 1 | 1 | R1 |
| cooks_distance | infl_cooks_distance_fresh | influence-cooks.distance-mv_fix-344 | 3 | 3 | R1 |
| cooks_distance | cooks_distance_fresh | cooks_distance/V_fix | 7 | 7 | R1 |
| influence | infl_influence_fresh | influence-influence-u_bcg_mod2-060 | 5 | 5 | R1 |
| influence | infl_influence_fresh | influence-influence-u_bcg_mod2-132 | 3 | 3 | R1 |
| cooks_distance | infl_cooks_distance_fresh | influence-cooks.distance-mv_fix-330 | 2 | **0** | not covered |
| cooks_distance | j25_robust_mv_cooks | F1/robust-B/cooks.distance | 14 | **10** | not covered |

## Not covered (stay failing)

- `influence-cooks.distance-mv_fix-330`: element 11 gap 3.03e-12, R moves 3.02e-12 (ratio 0.99); element 25 gap 4.06e-12, R moves 2.69e-12 (ratio 0.66). Neither reaches the gap in seeds 1..20. The first is a near miss.
- `F1/robust-B/cooks.distance`: 14 elements fail at the lane tolerance (the lane's own text names only element 3); R moves at least the gap for 10, but not for elements 14 (ratio 0.80), 18 (0.91), 19 (0.62), 31 (0.88).
A case is set aside only when every failing element is covered, so both cases stay failing and cooks_distance is not complete.
