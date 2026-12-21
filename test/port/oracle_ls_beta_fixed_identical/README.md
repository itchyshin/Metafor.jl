# Matched-input reference for ls-beta-fixed

The archived W2 oracle stores BCG data and R results. Its original fit used higher-precision effect sizes and sampling variances than the serialized data. Pinned R, Python and Julia agreed on the Hessian and scale standard errors when they received identical recorded inputs. The old R fit is still reproducible from the unsaved precision produced by escalc.

The new reference runs the same case and summary helper with the archived input columns. The runner uses this reference only for ls-beta-fixed when Julia's R-order location-scale arithmetic is active. It checks that the case ID and fit specification agree and keeps the original per-field comparator. Other cases retain their existing references and tolerances.

To reproduce, run generate.R from this directory with the paths to w2-common.R and oracle-w2-rma.json as its two arguments. Set ORACLE_LIB to the pinned metafor 5.3-4 library. The committed reference was generated on arm64 macOS with R 4.6.0.
