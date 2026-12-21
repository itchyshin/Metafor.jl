# Matched-input location-scale references

The W2 archive stores rounded inputs alongside R results from full-precision data. The three separate references cover `ls-beta-fixed`, `ls-norm`, and `ls-optimizer-optim`. Each replay gives R the same recorded values that Julia reads.

The runner uses these references when Julia's R-order location-scale arithmetic is active. It checks the fit specification and input columns before using the original comparator and bounds.

To regenerate, run `generate.R` from this directory with paths to `w2-common.R` and `oracle-w2-rma.json`. Set `ORACLE_LIB` and `R_LIBS` to the pinned metafor 5.3-4 library. The recorded results use R 4.6.0 on arm64 macOS.
