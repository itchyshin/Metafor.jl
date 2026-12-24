# Provenance of eight matched-input references (J9)

Eight reference sets under `test/port/` had a generator but no record of the R session that made them. On 21 December 2026 each generator was run again into a scratch directory and its output was compared with the committed reference. No committed reference was changed.

**Result: all eight regenerate byte for byte** (`cmp`; nine files, as one set has two). Every number therefore agrees at the full precision the files store.

## R session of the regeneration

- R 4.6.0 (2026-04-24), platform aarch64-apple-darwin23, macOS 27.3.
- BLAS: Accelerate (`vecLib.framework/.../libBLAS.dylib`). LAPACK: R's own `libRlapack.dylib`, LAPACK 3.12.1.
- Library: `R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4`, `R_LIBS_SITE` empty.
- metafor 5.3-4, Matrix 1.7-5, metadat 1.6-0, numDeriv 2016.8-1.1, Rsolnp 2.0.1, jsonlite 2.0.0, nloptr 2.2.1. Also loaded: nlme 3.1-169, lattice 0.22-9, mathjaxr 2.0-0, digest 0.6.39.
- Locale en_AU, time zone America/Edmonton. One R process, `OPENBLAS_NUM_THREADS=1`.

This is the session of the regeneration. The session that first wrote each reference was not recorded; the byte-for-byte match shows that this session reproduces it.

## Per reference

Hashes are sha256. "Planning" is the folder `planning/` of the metafor-py checkout, which the tests reach through `METAFOR_PLANNING`; these three input files are local files that the checked-out branch of metafor-py does not track, so their hash is the only pin.

| Reference | Generator (sha256) | Input (sha256) | How it was run | Regeneration |
|---|---|---|---|---|
| `oracle_jlfix14_g4/reference.json` (`10e4968f…9eb3e2`) | `oracle_jlfix14_g4/generate.R` (`880493a9…f5859e`) | `oracle_jlfix14/oracle-jlfix14.json` (`be27bc5d0b33826bfa3b163ae0a2a7c58837972af0dc9cf9d465e3200576e42f`) | from the repository root, `Rscript --vanilla`, output path as argument | match |
| `oracle_jlfix14_hessian/reference.csv` (`9215ac76…0238bc`) | `oracle_jlfix14_hessian/generate.R` (`95e4903c…006c03`) | `oracle_jlfix14/oracle-jlfix14.json` (as above) | from the repository root, `Rscript --vanilla`, output path as argument | match |
| `oracle_mv_matched/reference.json` (`1fe8f2f6…49194c`) | `oracle_mv_matched/generate.R` (`63acdf91…ca13fe`) | planning `w5/oracle-w5-mv.json` (`498ac3d8b31ff65d58190947f89005a3d5388417f27708f45d64281c9a2bf277`) | in a scratch directory, input path as argument | match |
| `oracle_s7_logistic/reference.json` (`ea0f22be…9b13b1`) | `oracle_s7_logistic/generate.R` (`26b38d34…5bb7bb`) | planning `p5/oracle-s4s7.json` (`08ca70e4e9da43d83c76832da292396bafa3aa32610d94a7abce71225644500f`) | `Rscript --vanilla`, input path as argument, standard output to a scratch file | match |
| `oracle_selmodel_identical/selmodel-identical.json` (`a69e8c91…c55a17a`) | `oracle_selmodel_identical/generate.R` (`0d08007e…247a3f`) | planning `w4/oracle-w4-selmodel.json` (`02995eb340efe7cca843c8fc380928519894fdd0ac98ba81965c640d871ab0aa`) | in a scratch directory, input path as argument; R gives the warning that a `delta` estimate is at its bound, twice | match |
| `oracle_sp_spexp_identical/expected-fixed.csv` (`92a24981…2258c2`) and `expected-free.csv` (`3ea56471…651317`) | `oracle_sp_spexp_identical/generate.R` (`2188b2f5…33bcaf`) | `oracle_sp_spexp_identical/input.csv` (`53189a64e6c554a4a4a5f3b3cd4b7407e4a8f5767bbe9ef0a9c73e2f83835302`), `fixed.csv` (`94b20474913a4c3e47cf326c2219ae1145b871d92acd0578061531e4dd47c8b4`) | in a scratch directory holding copies of the two inputs | match (both files) |
| `oracle_j28/oracle-j28-selconfint-identical.json` (`d38a95c9…79459f9`) | `oracle_j28/make_j28_selconfint_identical.R` (`b479a409…9784b2`) | `oracle_j28/oracle-j28-selconfint.json` (`7dd2eb10b196d7a983ff078a7ebbcad86d8f0dfed10ac46ae579aeaba0f81341`), fields `yi` and `vi` | input path and output path as arguments | match |
| `oracle_jlgap4_ls/selmodel_stepcon_reml_identical.json` (`af382e48…214e4f6`) | `oracle_jlgap4_ls/make_selmodel_stepcon_reml_identical.R` (`32beb7ff…183d08`) | `oracle_jlgap4_ls/selmodel_stepcon_reml.json` (`c8ca6a638fc79bb01143abc32d31a22ccac10e0fbbcb3575b4f05a1049bc1925`), case `miss-perturbed1` | in a scratch directory holding a copy of the input | match |

Generator and reference hashes are shortened to their first and last characters; `shasum -a 256` on the file gives the full value.

## What this does not show

- One machine and one BLAS. Several of these references are stated to hold for macOS arm64 with Accelerate only; other platforms were not run.
- The first argument of `make_j28_selconfint_identical.R` is not named in the script. The file used here is the one the Julia test reads its `yi` and `vi` from; the match confirms the choice.
