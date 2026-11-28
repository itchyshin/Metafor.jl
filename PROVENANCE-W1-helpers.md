# PROVENANCE: W1 helpers (transf.*, conv.*, fmt*, replmiss, dfround)

Port of metafor 5.3-4 (pinned commit 0031b3e), GPL-2.0-or-later, (c) Wolfgang Viechtbauer. Julia code follows
the R source function by function: `R/transf.r`, `R/conv.2x2.r`, `R/conv.delta.r`, `R/conv.wald.r`,
`R/conv.fivenum.r`, `R/misc.func.hidden.conv.2x2.r`, `R/formatters.r` (fmtp, fmtp2, fmtx, fmtt),
`R/replmiss.r`, `R/dfround.r`; helper semantics from `R/misc.func.hidden.r` (`.getx`, `.chksubset`, `.level`,
`.chkdots`, `.chkviarg`, `.expand1`, `.equal.length`) and the `escalc(measure="GEN")` finishing step.
numDeriv::grad (Richardson, d=1e-4, eps=1e-4, r=4, v=2) is ported for `conv_delta`.

## Files

| file | content |
|---|---|
| `src/port/transf.jl` | all 58 `transf_*` (pilot's six kept, same signatures), QUADPACK dqagse `_qags`/`_rintegrate`, `.int` and `.mode` machinery |
| `src/port/fmt.jl` | `HelperFrame`, `HFactor`, `HMatrix`, `FmtChar`, `RCall`; `fmtp`, `fmtp2`, `fmtx`, `fmtt`, `replmiss`, `dfround` |
| `src/port/conv.jl` | `conv_2x2`, `conv_delta`, `conv_wald`, `conv_fivenum`, numDeriv grad, escalc-GEN finishing |
| `test/port/runtests_w1_helpers.jl` | runs all 1120 oracle cases through a small R-expression interpreter |
| `W1-EXPORTS-helpers.txt` | public names for the lead (include order: transf.jl, fmt.jl, conv.jl) |

Result of the final run (`julia --project=test/port test/port/runtests_w1_helpers.jl`): 1120/1120 cases pass;
the 218 expected R errors all raise (error-message text agrees for all 218; R warnings: the port emits a warning
in every case where R did). Pilot tests S1 and S2 still pass with the rewritten `transf.jl`.
Not reproduced against the oracle (not in it): conv.fivenum methods qe, bc, mln, blue.

## Representation

* NA is `missing` in transf/fmt/data-frame columns; NaN is NaN (distinction kept). Inside `conv.jl` numeric
  vectors are `Float64` where NA is the NaN with payload 1954 (R's own bit pattern, `NA_REAL`), so that
  NA versus NaN survives arithmetic as in R; this is what lets `escalc`'s "NaN -> NA for yi and vi" step behave
  as in R. Compared strictly (NA is not NaN) in the test.
* A name that refers to a column of `data` is passed as a `Symbol` (R's non-standard evaluation); unspecified
  arguments are `nothing`. Anonymous R functions given to `conv_delta` are `RFun(f, formals)`; for Julia
  functions the extra formals are read from `Base.kwarg_decl`.
* R integer scalar is `Int32` (matters for `fmtx(drop0ifint=TRUE)`); `quote` is spelled `quote_`.
* `HelperFrame` (names, columns, per-column attributes, row names, frame attributes, class) is the helper
  group's own data-frame type (the pilot has none; the reshape lane has its own).

## R quirks reproduced on purpose

1. `transf.*.mode` with `tau2 == 0` and `length(xi) > 1`: `tanh(xi)` (etc.) is computed for the whole vector inside
   `sapply`, so the result has `n^2` values (`repeat(zerofun.(x), n)`).
2. `.int` default `lower`/`upper` are `max(0, xi - 10*tau)` and `min(1, xi + 10*tau)` over the whole vector (`iarcsin`,
   `iahw`, `iabt`, ...): one NA in `xi` makes every bound NA.
3. `iarcsin.int` and `iprobit.int` recompute `tau <- sqrt(targs$tau2)` without the `tau2 < eps -> 0` clamp.
4. `transf.ipft.hm` with a non-list `targs`: error "object 'ni' not found".
5. `.int` functions recycle `lower`/`upper` against `xi` (`mapply`); NA in `xi`, non-finite integrand or `ier > 0` give NA via `try`.
6. `conv.2x2(replace="complete")` assigns `ci[!is.na(ci)]` for column 3, which errors whenever any `ci` is NA.
7. `fmtx(drop0ifint=TRUE)` drops zeros only when `digits` is an R integer; NaN prints as "NA"; a vector `digits` with
   a vector `x` errors "the condition has length > 1"; matrix with too few `digits` errors "subscript out of bounds".
8. `fmtp`'s argument is `equal` (not `eq`); `fmtp2` accepts a `cutoff` of length 3 (sorted, first two used);
   `fmtt` renames a length-2 `digits` to `test`/`pval` in order; unknown `...` arguments warn
   "Extra argument(s) ... disregarded."; `fmtt(call=TRUE)` returns the deparsed `paste(...)` call as `RCall` text.
9. `lnortord`/`lnortorr`: NA in `pc` gives base R's "missing value where TRUE/FALSE needed".
10. `conv.wald` with `ci.lb` only: `vi` is NA (R's `ifelse(is.na(ci.lb), ...)` uses `out` which is NA).
11. `conv.2x2()` without data: `k = 0`, the `include` check fails with "Argument 'include' is of length 0.".
12. `dfround(drop0=FALSE)`: `formatC` on a vector pads NA/NaN/Inf to a common width (`format.default`), so the
    specials print as " Inf", "-Inf", " NaN", "  NA"; a scalar `fmtx` call pads to `digits + 1` only.
13. `replmiss`: NaN is replaced like NA; assigning a non-level into a factor gives NA with the warning "invalid
    factor level, NA generated"; `y` of length 0 returns `x`; `x` of length 0 becomes an NA vector.
14. `conv.fivenum`: rows with `n < 5` are excluded; `sig` is NA for rows outside the three cases; `dist = "ln"` or `"n"`
    are partial-matched; `method` partial-matches by prefix (`grep("^m")`); lnorm forces luo/wan/shi with a warning.
15. `escalc` finishing for conv.*: Inf -> NA with warning, NaN (not NA) in yi or vi sets both to NA, negative vi -> NA,
    attributes `digits`, `yi.names`, `vi.names` (union with existing, kept only if the column exists), column
    attributes `measure` and `ni`.

## Numerical fidelity work (needed to reach rtol 1e-10 on optimiser paths)

* `transf.jl` calls the C library (`ccall(:exp|log|tanh|atanh|sin|cos|asin)`) instead of Julia's own
  functions: they differ in the last bit for a few percent of arguments, which changes `optimize()`/`uniroot()` paths.
* `uniroot` truncates the end-point values to +-`.Machine$double.xmax` before `zeroin2` (`transf.ilogit.mode` has
  f(0) = +Inf, f(1) = -Inf); the pilot `_uniroot` does not, so `_runiroot` was added.
* R's `optimize` (Brent_fmin) as compiled on arm64 uses fused multiply-adds for `a + c*(b-a)`, `eps*|x| + tol3` and
  `(x-v)*q - (x-w)*r` (clang -ffp-contract=on). `_optimize_fma` reproduces this. It is the only way
  `transf.ztor.mode` at xi = 0 (a flat objective, answer ~1e-16) matches R. On a platform where R was built
  without contraction, 1-ulp differences in such flat cases are to be expected.
* `qlogis` is `log(p/(1-p))` as in R's nmath (not `log(p) - log1p(-p)`).

## Deviations and limits (none unmatched in the oracle)

* conv.fivenum methods `qe`, `bc`, `mln`, `blue` need R packages (estmeansd, metaBLUE): `NotImplementedInPort`
  (raised after the R-level argument checks, so the "same method for means and SDs" error is still R's).
* `.chkviarg` runs once per R session; the port warns on every call. The port can only inspect the `vi` name when
  it is given as a `Symbol` or via the `vi_expr` keyword (the test passes it); a plain vector gives no warning.
* Warning counts differ from R (R emits one per vectorised call, the port one per element in some scalar paths);
  only presence is compared. `conv_delta` suppresses warnings from `transf` as R does.
* `set.seed(seed)` and `verbose` of `conv_fivenum` are accepted and ignored (no random numbers are used by the
  methods that are ported).
* Strings are formatted with Julia's `Printf` (exact decimal expansion, as C `sprintf`), matching `formatC`.

## What the oracle's argument encoding cannot say (repaired in the test, by case id)

* `replmiss-list-x`, `replmiss-list-xy`: R lists serialise like atomic vectors; the test builds a `Vector{Any}`.
* `replmiss-factor-x`, `dfround-factor-col`: factors serialise as string arrays; the test builds `HFactor`.
* `dfround-rownames`: the row names ("first", "second") are not in the serialised arguments.
* `conv.delta-escalc-*`: the `yi` column of the R input carried `ni = ai+bi+ci+di` and `measure = "OR"` (it came
  from `escalc()`), which the serialised plain array does not show.
* `fmtt(..., sep = sp)`: the value is stored under the argument name `sep`.
* Row names stored as character "1".."n" (and zero-row frames) are treated as equal to automatic row names.
