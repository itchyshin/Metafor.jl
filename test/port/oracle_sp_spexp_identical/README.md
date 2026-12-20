# Matched-input spatial exponential fixture

The 36 rows are the recorded syn_sp data from the W5 multilevel oracle. Both programs fit those exact recorded rows. The legacy oracle used the original, higher-precision effect sizes and remains intact. The fixed run uses the recorded sp-SPEXP-2groups variance and range. The free run estimates both parameters.

The reference was generated from this directory with pinned R metafor 5.3-4 on arm64 macOS. The generator writes 17 significant digits. The Julia suite requires its R-order multilevel arithmetic and uses the existing fixed, free and range-specific bounds.
