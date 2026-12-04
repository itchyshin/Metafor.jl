# PROVENANCE: helpers (transf.*, conv.*, fmt*, replmiss, dfround)

Translation of metafor 5.3-4 (pinned commit 0031b3e), GPL-2.0-or-later, (c) Wolfgang Viechtbauer. Julia code follows
the R source function by function: `R/transf.r`, `R/conv.2x2.r`, `R/conv.delta.r`, `R/conv.wald.r`,
`R/conv.fivenum.r`, `R/misc.func.hidden.conv.2x2.r`, `R/formatters.r` (fmtp, fmtp2, fmtx, fmtt),
`R/replmiss.r`, `R/dfround.r`; helper semantics from `R/misc.func.hidden.r` (`.getx`, `.chksubset`, `.level`,
`.chkdots`, `.chkviarg`, `.expand1`, `.equal.length`) and the `escalc(measure="GEN")` finishing step.
numDeriv::grad (Richardson, d=1e-4, eps=1e-4, r=4, v=2) is translated for `conv_delta`.

## Files

| file | content |
|---|---|
| `src/port/transf.jl` | all 58 `transf_*` (pilot's six kept, same signatures), QUADPACK dqagse `_qags`/`_rintegrate`, `.int` and `.mode` machinery |
| `src/port/fmt.jl` | `HelperFrame`, `HFactor`, `HMatrix`, `FmtChar`, `RCall`; `fmtp`, `fmtp2`, `fmtx`, `fmtt`, `replmiss`, `dfround` |
| `src/port/conv.jl` | `conv_2x2`, `conv_delta`, `conv_wald`, `conv_fivenum`, numDeriv grad, escalc-GEN finishing |
| `test/port/runtests_helpers.jl` | runs all 1120 oracle cases through a small R-expression interpreter |
| `EXPORTS-helpers.txt` | public names (include order: transf.jl, fmt.jl, conv.jl) |

Result of the final run (`julia --project=test/port test/port/runtests_helpers.jl`): 1120/1120 cases pass;
the 218 expected R errors all raise (error-message text agrees for all 218; R warnings: this package emits a warning
in every case where R did). Pilot tests S1 and S2 still pass with the rewritten `transf.jl`.
conv.fivenum methods qe, bc, mln, blue are not in this oracle; since JLFIX15 they are translated (estmeansd, metaBLUE) and checked against R in `test/port/runtests_jlfix15.jl` (blue/bc/mln to 4e-15, qe to 6.8e-8).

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
  group's own data-frame type (the pilot has none; the reshape group has its own).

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

* `transf.jl` calls the C library (`ccall((:exp|log|tanh|atanh|sin|cos|asin, <C math library>)`, the library given by name)
  instead of Julia's own functions: they differ in the last bit for a few percent of arguments, which changes
  `optimize()`/`uniroot()` paths. Giving the library by name is bit-identical to the older bare-symbol call on arm64 macOS;
  on x86-64 Linux with Julia 1.13 it differs from the older call in the last bit for some arguments (not with Julia 1.12),
  and equality with R on Linux was not checked. The rounded `tanh` label of `forest()` comes from `_plot_libm` in
  `forest_trace.jl`, not from this change.
* `uniroot` truncates the end-point values to +-`.Machine$double.xmax` before `zeroin2` (`transf.ilogit.mode` has
  f(0) = +Inf, f(1) = -Inf); the pilot `_uniroot` does not, so `_runiroot` was added.
* R's `optimize` (Brent_fmin) as compiled on arm64 uses fused multiply-adds for `a + c*(b-a)`, `eps*|x| + tol3` and
  `(x-v)*q - (x-w)*r` (clang -ffp-contract=on). `_optimize_fma` reproduces this. It is the only way
  `transf.ztor.mode` at xi = 0 (a flat objective, answer ~1e-16) matches R. On a platform where R was built
  without contraction, 1-ulp differences in such flat cases are to be expected.
* `qlogis` is `log(p/(1-p))` as in R's nmath (not `log(p) - log1p(-p)`).

## Deviations and limits (none unmatched in the oracle)

* conv.fivenum methods `qe`, `bc`, `mln`, `blue` are translations of estmeansd and metaBLUE (JLFIX15). `blue` (metaBLUE) is in `src/port/conv_blue.jl`; `qe`, `bc` and `mln` (estmeansd) are in the optional add-on `addons/MetaforEstmeansd`; see COMPATIBILITY.md for the two stand-ins in `qe`.
* `.chkviarg` runs once per R session; this package warns on every call. This package can only inspect the `vi` name when
  it is given as a `Symbol` or via the `vi_expr` keyword (the test passes it); a plain vector gives no warning.
* Warning counts differ from R (R emits one per vectorised call, this package one per element in some scalar paths);
  only presence is compared. `conv_delta` suppresses warnings from `transf` as R does.
* Licence: the metaBLUE translation (GPL-2 only) is in `src/port/conv_blue.jl`, tagged GPL-2.0-only. The estmeansd translation (GPL-3-or-later) was moved to the separate add-on `addons/MetaforEstmeansd` (decision of 2026-12-02, see NOTICE).
* `seed` of `conv_fivenum` seeds this package's copy of R's generator for `bc` and `mln`; `verbose` is accepted, but the messages and warnings of estmeansd are not shown.
* Strings are formatted with Julia's `Printf` (exact decimal expansion, as C `sprintf`), matching `formatC`.

## What the oracle's argument encoding cannot say (repaired in the test, by case id)

* `replmiss-list-x`, `replmiss-list-xy`: R lists serialise like atomic vectors; the test builds a `Vector{Any}`.
* `replmiss-factor-x`, `dfround-factor-col`: factors serialise as string arrays; the test builds `HFactor`.
* `dfround-rownames`: the row names ("first", "second") are not in the serialised arguments.
* `conv.delta-escalc-*`: the `yi` column of the R input carried `ni = ai+bi+ci+di` and `measure = "OR"` (it came
  from `escalc()`), which the serialised plain array does not show.
* `fmtt(..., sep = sp)`: the value is stored under the argument name `sep`.
* Row names stored as character "1".."n" (and zero-row frames) are treated as equal to automatic row names.

## Other R packages translated (facts added 2026-12-02, see NOTICE; no licence label changed)

| R package (licence) | Julia file and functions | status |
|---|---|---|
| numDeriv (GPL-2, as reported, not read) | `optim_s2.jl` `_numderiv_hessian`; `glmm_cmel.jl` `_glmm_numderiv_hessian`; `conv.jl` `_numgrad` | translation of hessian/genD and grad (Richardson) |
| pracma (GPL >= 3, as reported, not read) | `selmodel.jl` `_sel_pracma_hessian`; `glmm_cmel.jl` `_glmm_pracma_hessian` | translation or close following, UNRESOLVED which; files labelled GPL-2.0-only |
| calculus 1.1.0 (GPL-3, read) | `tr_deltamethod_and_se_generics.jl` `_dm_gradient`, `_dm_hessian`, `_dm_dnum` | translation; file labelled GPL-2.0-only |
| clubSandwich 0.6.x (GPL-3, per our file header) | `robust_methods.jl` | translation; file labelled GPL-2.0-only |
| BiasedUrn 2.0.12 (GPL-3, read) | `glmm_cmel.jl` (own routine) | not a translation per the source; UNRESOLVED (not compared line by line) |
| alabama (GPL >= 2, as reported, not read) | none | not translated in Julia |

Open owner and adviser question: GPL-3 translations sit inside a package labelled GPL-2.0-only.

## More translated sources (facts added 2026-12-02, see NOTICE; no licence label changed)

| source (licence) | Julia file | status |
|---|---|---|
| mvtnorm pmvnorm / mvt.f (GPL-2 only, as reported, not read) | `tetrachoric.jl` | translation, bivariate case; GPL-2 only; Genz's Fortran terms UNRESOLVED |
| CompQuadForm 1.4.4 farebrother/ruben (GPL >= 2, read) | `rma_uni.jl` `_farebrother` | translation |
| lme4 2.0-1 (GPL >= 2 per header, not read) and NLopt nldrmd/stop (MIT per header, not read) | `glmm_lme4.jl` | translation / follows; MIT notice not reproduced, UNRESOLVED |
| QUADPACK as in R integrate.c (GPL-2+ per header, not read) | `quadpack_qagi.jl` | translation; QUADPACK original UNRESOLVED |
| Matrix::nearPD (GPL-2 or later per header, not read) | `rma_mv_extras.jl`; `matreg.jl` (nearpd, UNRESOLVED what it follows) | translation |
| R RNG.c, R base optimisers (R Core; GPL >= 2) | `r_rng.jl`, `optim_s2.jl` | translation; no BSD-style claim in the Julia source |
