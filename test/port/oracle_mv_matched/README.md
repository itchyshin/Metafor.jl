# Matched multilevel reference

The W5 archive records the input rows after fitting both models in R. The original Julia runner reads those recorded rows. This reference uses the same rows and model specifications in pinned R metafor 5.3-4 on macOS arm64 with Accelerate. The fixed fit uses the archived variance and correlation parameters. The free fit re-estimates them. The original runner checks the same quantities at its existing bounds.

Regenerate from this directory with `Rscript generate.R /path/to/oracle-w5-mv.json` and the pinned R package on the same backend. The runner uses this reference on macOS arm64 when its matching BLAS path is active and the archived inputs, model spec and fixed parameters match. All other runs use the W5 archive.
