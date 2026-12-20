# Matched-input two-UN-HCS fixture

The 120 input rows are the `syn_two` data recorded in the existing W5 multilevel oracle. The fixed variance and correlation parameters are the recorded `two-UN-HCS` values. The original oracle fit used data before serialization and differs from a refit of the recorded rows. This fixture runs both languages on the recorded rows. It leaves the original test and oracle intact.

The two reference files were generated with R 4.6.0 and metafor 5.3-4 (upstream commit 0031b3ea9d76a38fde69961af957a3fe16f40c1a) on arm64 macOS with the default BLAS. The reference stores 17 significant digits and flattens matrices in column order. The test uses the existing fixed-comparison tolerances and requires Julia's R-order multilevel calculation, as the covariance is ill-conditioned. Run the generator from this directory if the references need to be verified against the same R environment.
