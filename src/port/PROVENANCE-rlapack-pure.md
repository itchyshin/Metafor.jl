# Provenance: the R-order paths without an installed R, added 2026-12-22

On an Apple-silicon Mac the R-order paths of `rma_mv`, `rma.ls`, `selmodel` and `rma_glmm` compute with the libraries R
itself uses there: Apple's vecLib BLAS, the system libm, and R's own bundled reference LAPACK (`libRlapack.dylib`).
vecLib and libm are part of macOS. `libRlapack.dylib` is not: it exists only where R is installed. Until this change a Mac
without R therefore ran every one of these paths in the default arithmetic, and its results differed from R's (see
"Measured" below).

Two things remove that dependence:

- `src/port/rlapack_pure.jl` (new, inside module `MvROrder`): DPOTRF, DPOTRI, DGETRF and DGESV in Julia.
- `selmodel` also took `qnorm()` and `qchisq()` from R's `libR.dylib`. Without R it now takes them from the port's own
  translation of nmath (module `RNmath`, `src/port/rmath_nmath.jl`, written earlier for `rma.ls`; see its header for
  source and credit). No new code was needed for these two.

## Source and credit

- **LAPACK 3.12.1**, the version R 4.6.0 bundles (`src/modules/lapack/dlapack.f`), by the University of Tennessee, the
  University of California Berkeley, the University of Colorado Denver and NAG Ltd. Translated statement by statement for
  the arguments the port passes (`UPLO = 'U'`, `DIAG = 'N'`, `TRANS = 'N'`, `INCX = 1`): DPOTRF, DPOTRF2, DTRTRI, DTRTI2,
  DLAUUM, DLAUU2 (DPOTRI is DTRTRI then DLAUUM), DGETRF, DGETRF2, DLASWP, and DGETRS inside DGESV. Both branches of each
  blocked routine are translated: the unblocked or recursive one up to the block size 64 (ILAENV), the blocked loop
  above it. Licence: modified BSD; the notice is reproduced in the header of `rlapack_pure.jl`.
- The Python port carries the same LAPACK translation (`metafor-py`, `src/metafor/_mvlinalg.py`). The Julia file was
  written from the LAPACK text and compared with that one.

## Why the translations give R's bits

- In these LAPACK routines every floating-point operation except a square root, a reciprocal, a negation and one division
  is inside a BLAS routine. The translation makes the same BLAS calls, with the same arguments, on the same column-major
  memory, to the same vecLib symbols that `libRlapack.dylib` reaches through `libRblas.vecLib.dylib` (`dgemm_`, `dgemv_`,
  `dsyrk_`, `dtrsm_`, `dtrmm_`, `dtrmv_`, `ddot_`, `dscal_`, `idamax_`). The LAPACK text of these routines has no
  expression of the form `a * b + c`, so the fused multiply-add that R's compiler forms elsewhere has no place in them.
- `RNmath` follows the compiler's rule for fused multiply-adds on this platform (its header). It was compared here
  with `Rf_qnorm5` and `Rf_qchisq` of `libR.dylib` for the first time on this scale; see the table.

## Measured (macOS arm64, R 4.6.0, Julia 1.13.4, 22 December 2026)

Reference: the routines of the installed R, called in the same process. Every output double is compared by its 64 bits.

| routine | calls compared | not bit-equal |
|---|---:|---:|
| DPOTRF (22,486 of them fail with "leading minor not positive", the same minor in both) | 73,536 | 0 |
| DPOTRI | 51,050 | 0 |
| DGETRF (1,554 exactly singular), pivots included | 49,024 | 0 |
| DGESV, with 1, 3 and n right-hand sides | 49,024 | 0 |
| `RNmath` qnorm (grid, random, both tails down to 1e-307, subnormal p) | 20,000,006 | 0 |
| `RNmath` qchisq(p, 1) (grid, random, levels up to 1 - 1e-15, p down to 1e-300) | 600,010 | 0 |

- Matrices: 36,768 symmetric (well conditioned, nearly dependent columns, variances over 12 orders of magnitude,
  Hilbert-like, rank deficient plus rounding, indefinite) and 24,512 general (random, nearly singular, exactly singular,
  entries from 1e-300 to 1e300), of every order from 1 to 40 and of orders 48, 63 to 66, 96, 100, 127 to 130, 192, 193,
  200, 257 and 300 (the blocked loops).
  Cholesky at order 257 returns different bits depending on where the buffer sits in memory (its alignment), so for
  that order agreement is not a property of the routine alone.
- Each matrix was run at two memory alignments (16-byte aligned, and 8 mod 16 as in R's small-vector pool). R's library
  itself returns different bits at the two alignments for 80 of the symmetric matrices; the translation follows it in
  all of them.
- The comparison can fail: with the block size of the translated DPOTRF changed to 32 it reports 23,576 differences.
- `test/port/runtests_rlapack_pure.jl` and `test/port/runtests_sel_nmath_without_r.jl` repeat a smaller version of these
  comparisons on every run where R is installed, and check the error messages of `chol()`, `chol2inv()` and `solve()`.

With R's libraries hidden through the test hook (`METAFOR_RLAPACK_HIDE=1`), against R's own results (inputs as integers,
outputs as hexadecimal doubles):

| fits | a Mac without R before | a Mac without R now | with R installed |
|---|---|---|---|
| `rma.glmm` UM.RS, 47 zero-cell tables, QE.Wld | 46 differ, 9 by more than 1e-5, largest 1.5 percent | 47 of 47 bit-equal | 47 of 47 bit-equal |
| the same 47: beta, se, tau2, QE.LRT | 4 of 188 values bit-equal | 188 of 188 | 188 of 188 |
| `rma.glmm` UM.RS, 48 further tables: QE.Wld, QE.LRT, beta, se, tau2, zval | 3 of 288 values bit-equal | 288 of 288 | 288 of 288 |
| `rma.glmm` UM.FS, the same 48: beta, se, tau2, zval | 2 of 192 values bit-equal, se off by up to 4.7 percent | 192 of 192 | 192 of 192 |
| `selmodel` stepcon, 11 fits | 0 bit-equal, largest gap 2.2e-4 | 11 of 11 bit-equal | 11 of 11 bit-equal |
| `selmodel` stepfun, 14 fits | 0 bit-equal, largest gap 3.4e-5 | the same values as with R | 0 bit-equal, largest gap 3.4e-5 |
| `confint()` of a beta selection model (`test/port/oracle_j28`), three numbers | not measured on the Mac | the same bits as with R | within the test's 1e-4 of R (upper bound 3.7695) |

- "Before" is commit 140990b9 with every R-order path off, which is what that commit does when R is absent.
- The two nmath functions matter in the last bit. With the LAPACK routines translated but `qnorm()` still from
  Distributions, the 11 stepcon fits were up to 2.3e-4 from R. With `qchisq()` from Distributions (four units in the
  last place away at level 0.95) the upper confidence bound above was not found at all (NaN and a warning). An existing
  test (`runtests_j28_selconfint_digits.jl`) caught that.
- The output files with R hidden and with R installed are identical byte for byte in all four sets (47 tables, 48
  tables, 25 selection models, 12 `rma.glmm` fits with a moderator). No fit of these sets is farther from R without R
  than it was. One `rma_mv` fit outside them is; see "What is left".
- Existing test files with R hidden (macOS arm64, 54 files that touch these paths): 6767 tests pass, 35 are skipped and 1
  fails, the `nearpd` case below.
- Not R's to the bit on either side, and unchanged: QE.Wld of UM.FS (largest gap 2.9e-5; its p-value 4.8e-4) and the
  other p-values (largest gap 5.5e-15). Their cause is outside these routines.
- Before, on the 48 tables without R, QE.Wld of UM.RS was off by up to a factor of two and tau2 by up to 19 percent.

## When R is installed

R's own library is still the one that is called (`MvROrder.lapack_source()` names it). The translations returned the same
bits in every comparison above, so replacing the library would change no result on a machine whose R uses vecLib. It was
kept because it is R's code by construction, and because `eigen()` still needs it (next section).
`MvROrder.use_pure!(true)` switches to the translations in a running session.

## What is left on R's libraries

| routine | used by | without R |
|---|---|---|
| DSYEVR (`eigen()` of a symmetric matrix) | `Matrix::nearPD()` inside `rma_mv` (`_nearpd_r`) | the DSYEVR of the LAPACK that Julia ships, with the same arguments: the same algorithm, not R's bits |

DSYEVR was not translated: it reaches DSYTRD, DORMTR, DSTERF and DSTEMR with its DLARR* family, several thousand lines.
It is the only routine left. `nearPD()` runs only when `rma_mv` is called with `control = (nearpd = true,)`.
Apple's own `dsyevr_` is no substitute: on 9,900 symmetric matrices of order 2 to 12 it returned R's eigenvalues and
vectors to the bit for 2,051, and the LAPACK that Julia ships for 912.

**Known cost.** The one recorded fit with `nearpd` (`sim_nearpd` of `test/port/oracle_mv_rorder`) is R's to the bit with R
installed. Without R its worst value (an element of `vb`) is 5.8e9 units in the last place from R, about 6e-7 relative.
Before this change, without R, the worst value of that fit (`tau2`) was 1.4e9 units away, about 1.5e-7. So this one
fit is farther from R without R than it was, and `test/port/runtests_mv_rorder.jl` fails on that case on a Mac without R
(34 pass, 1 fail; before, the file skipped its bitwise part there). The other 21 recorded `rma_mv` fits of that file are
R's to the bit without R.

## Not checked

- An R whose BLAS is not vecLib (CRAN's default `libRblas.0.dylib`). There `libRlapack.dylib` runs on the reference BLAS
  and the translation, which always calls vecLib, would not return that library's bits. The reference machine's R uses
  vecLib, as the oracle does.
- Other R versions. The comparison is against R 4.6.0 (LAPACK 3.12.1).
- Linux and Intel Macs: the R-order paths do not exist there, and nothing in these files is called.
