# Platform note: matreg/cor-nearpd noise claim is about Mac-generated records only (13 Dec 2026)

Source: the Totoro run jloutD (Linux x86_64, Julia 1.12.6) of test/port/runtests_j31_matreg_deep.jl, batch 2.

## What was measured

matreg(nearpd = TRUE) on the correlation matrix Rbad (testset "matreg/cor-nearpd fit and summary print"), coefficient vector beta against R's:

| Platform | Relative gap, port vs R, in beta |
|---|---|
| Mac (arm64), where the records were generated | 6.56e-10 |
| Linux x86_64 (Totoro, Julia 1.12.6) | 1.04e-8 |

Cause (same on both): Matrix::nearPD(corr = TRUE) fixes the smallest eigenvalue at 1e-8 times the largest, so Rxx has condition number 1e8 and
last-bit differences of the eigen routine (R's reference dsyevr against the dsyevr Julia links) are amplified. The size of the amplified gap depends on
the BLAS/LAPACK build, so it differs by platform (about 16 times larger on Linux x86_64 here).

## What this does to the noise claim

noise-wire-entries.json says that R's own largest movement under the jitter is 11.2 times the port-vs-R gap, so the case is classed as R numerical noise.
That ratio was computed against the Mac gap. Against the Linux x86_64 gap:

- R's movement is 11.2 x 6.56e-10 = about 7.3e-9 relative.
- 7.3e-9 / 1.04e-8 = about 0.7. R's movement is smaller than the Linux gap, so the "R moves more than the gap" test is NOT met on Linux x86_64.

Consequence: the noise claim (and the "R numerical noise" class for matreg/cor-nearpd and the entries derived from it: matreg, Matreg, matreg_confint, and the like)
holds for the Mac-generated records only. It must not be read as a statement about Linux x86_64 or any other platform.

## Test handling (batch 2)

In test/port/runtests_j31_matreg_deep.jl, the two platform-sensitive checks were changed (see TEST-REPAIRS.md in the export):
the exact-symmetry check of vcalc(nearpd = TRUE) now uses the closed-form tolerance (kind A), and the beta sanity bound uses the iterative tolerance
(kind B), because nearPD(corr = TRUE) is an iterative projection. The strict check at rtol 1e-10 stays an @test_broken on every platform.
