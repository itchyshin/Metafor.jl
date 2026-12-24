# Matched selection-model reference

The W4 archive was generated before its inputs were serialized. For these four cases, the Julia runner can use pinned R results computed on the exact stored `hack` inputs when the R-order backend is active. The original archive still supplies the case specifications, warnings and other nonnumeric expectations. The original tolerances apply.

Run `Rscript generate.R /path/to/oracle-w4-selmodel.json` from this directory with R metafor 5.3-4 and Rsolnp 2.0.1 on macOS arm64. The procedure for these four cases also produces the matching Python reference in `tests/port/oracle_methods/selmodel-identical.json`.
