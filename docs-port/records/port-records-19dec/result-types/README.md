# Result types that a methods record lists only as a member (19 December 2026)

Six names were labelled "Group member, not itemised" although each has an itemised record of its own: AnovaWald, Confint, FitStats, PredictRma,
SummaryGlmm, rtext. The generator now lets each keep its own record (the rule of 12 December 2026 for AnovaLRT and RmaList); the record that lists
the name as a member still counts, so the weaker of the two labels is shown.

Does a label rest on a macOS arm64 default? The comparison of the result types (the frozen runner and R results of the 16 December rerun, unchanged
except for the path of the Julia source) was run again with the three R-order paths switched off (rma_mv, rma_glmm, location-scale):
`paths-off-result-classes.tsv`. Confint: 89 of 89 either way. FitStats: 84 of 84 with the paths on, 82 of 84 off. PredictRma: 118 of 118 on,
115 of 118 off. The cases that fail with the paths off are rma.glmm UM.FS fits (GL_umfs), so FitStats and PredictRma carry the Mac-only rma_glmm notice.
AnovaWald: 48 of 49 either way (the same case fails).
