# print_deltamethod: rule R1 (R is unstable), 7 cases

Record `print_deltamethod_fresh` (38 of 45; lane jl-lastnames-r3-fix1-j24; only covering record). The 7 failing cases are all the `zerovar` print cases:
print_deltamethod/print/zerovar/d2/stars-TRUE, d2/stars-FALSE, d3/stars-TRUE, d3/stars-FALSE, d4/stars-TRUE, d4/stars-FALSE, default.

## What differs

Call (lane make-jl-lastnames.R): `deltamethod(x2, diag(c(0.031, 0)), fun = function(x) c(x[1] + x[2], x[2], x[2] + 0.17))`, `x2 = c(0.42, -0.17)`. The second output is exactly `x[2]` and its variance is exactly 0,
so the true standard error is 0 and the true z is -0.17 / 0. What R prints in the z column is the rounding residue of its own computation (se about 6.5e-13).
Only the z column of row 2 differs between the port and R. The estimate, se (0.00), p, CI columns and every other row are equal (the other 38 cases of the record pass).
The first differing line of the d2 case: port `2     -0.17  0.00  -353894537781.53  <.01  -0.17  -0.17` against R `2     -0.17  0.00  -259580345561.03  <.01  -0.17  -0.17` (d3, d4, default the same, more digits).

## R's value per seed (R/08-deltamethod-zerovar.R; out/r-deltamethod-zerovar-jitter.tsv; text per seed in out/r-deltamethod-zerovar-jitter.txt)

Agreed jitter: relative 1e-12 * U(-1,1) on every non-integer input (both elements of `x2` and the 0.031; the exact 0 stays 0), set.seed(s), s = 1..20; seed 0 = no jitter.
Seed 0 prints the oracle value (-259580345561.0268, same as the lane's R text). R 4.6.0 / metafor 5.3-4, Apple Accelerate BLAS.

Port z (row 2) = -353894537781.5332; gap to R seed 0 = 9.431e+10.

| seed | R se of row 2 | R z of row 2 | moves at least the gap from seed 0 |
|---|---|---|---|
| 0 | 6.549e-13 | -2.5958e+11 | - |
| 1 | 5.748e-13 | -2.95734e+11 | no |
| 2 | 8.551e-13 | -1.98817e+11 | no |
| 3 | 5.748e-13 | -2.95734e+11 | no |
| 4 | 1.745e-13 | -9.74022e+11 | yes |
| 5 | 6.549e-13 | -2.5958e+11 | no |
| 6 | 1.745e-13 | -9.74022e+11 | yes |
| 7 | 8.551e-13 | -1.98817e+11 | no |
| 8 | 1.745e-13 | -9.74022e+11 | yes |
| 9 | 3.747e-13 | -4.53711e+11 | yes |
| 10 | 1.745e-13 | -9.74022e+11 | yes |
| 11 | 8.551e-13 | -1.98817e+11 | no |
| 12 | 3.747e-13 | -4.53711e+11 | yes |
| 13 | 3.747e-13 | -4.53711e+11 | yes |
| 14 | 9.447e-14 | -1.79946e+12 | yes |
| 15 | 9.447e-14 | -1.79946e+12 | yes |
| 16 | 1.745e-13 | -9.74022e+11 | yes |
| 17 | 9.447e-14 | -1.79946e+12 | yes |
| 18 | 6.549e-13 | -2.5958e+11 | no |
| 19 | 9.447e-14 | -1.79946e+12 | yes |
| 20 | 9.447e-14 | -1.79946e+12 | yes |

R's z of row 2 ranges from -1.8e12 to -1.99e11; the largest movement from seed 0 is 1.54e+12, which is 16.3 times the gap. 13 of 20 seeds move at least the gap, and in 13 seeds R's own printed |z| is larger than the port's.
So R's value is not a stable quantity: a change of 1e-12 relative in the inputs moves it by an order of magnitude, and the port's value lies inside R's own spread.

## Why the port is not wrong

The residue comes from R's numerical derivative of an exactly constant output, which should be exactly 0 and is not; the jitter run above shows it depends on the last bits of the inputs (inference: and on the BLAS in use, here Apple Accelerate; I did not test another BLAS). A port cannot be expected to match it digit for digit.

## Other reason this name reads Partly (not a set-aside question)

`print_deltamethod_fresh` has no tolerance token in its R cases or Result text (labels-summary.json). A token has to be wired as well before the name reads Measured.

## Note on the lane's own noise run

The lane's R-noise test (jl-lastnames-r3-fix1-j24/rnoise.tsv) also classed these 7 as R-noise (text moves under 1e-12). Its numeric twin, `deltamethod/edge/zerovar/b-only/o1,o2` (name deltamethod, not covered here), was classed "port difference" because that run jittered only the 0.42 (`J`), not the second element and not the variance. Under the full agreed jitter used here the same quantity moves as much as above (the z of row 2 is the same number), so that verdict should be rechecked by whoever owns the name deltamethod.
