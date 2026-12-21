# One-group SPEXP reference for the stored inputs

Run `Rscript --vanilla test/port/oracle_jlfix14_g4/generate.R test/port/oracle_jlfix14_g4/reference.json` from the repository root with pinned R metafor 5.3-4. On arm64 macOS, R returns a fit when it receives the exact decimal arrays read by the Julia test. The archived oracle recorded nonconvergence from the earlier direct fit. These results concern a numerical boundary and are specific to the inputs and arithmetic used. The original oracle and the existing assertion for other Julia configurations remain intact.
