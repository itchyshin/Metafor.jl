# PROVENANCE: group B (Julia version)

Source: R metafor 5.3-4 (pinned commit 0031b3ea), GPL-2.0-or-later. Authority: oracle-w3-b.json.
Result of the last full run: 41 of 41 entries pass (40 oracle cases minus profile.obj, which is only an input, plus 2 refit cross-checks for gosh). Largest gaps measured: addpoly 3e-14, plot.rma 5e-14, plot.infl 4.3e-13, plot.gosh 5e-13, gosh refit about 5e-13. No tolerance was loosened.

## Unmatched cases
None among the oracle cases. No case where R raises an error is in group B.

## Not covered (outside the oracle cases, so not verified)
- plot.profile.rma: plot half only. The profile computation is not translated or checked here; profile.obj is used as input. One component only (comps > 1 is not translated).
- plot.rma.uni with qqplot=TRUE raises NotImplementedInPort (needs the qqnorm envelope).
- forest(): showweights, preddist, predstyle "dist" and "shade" (shade derives pi_se from the PI bounds), and string `order` values beyond the basic ones.
- funnel: yaxis variants based on ni, legend=TRUE and trimfill raise NotImplementedInPort.
- plot.infl: the abbreviate path works only for labels of at most 4 characters.
- strheight("O") is approximated. This has no effect when cex.adj=1, which holds in all oracle cases.
- gosh: random subsets, mh and peto objects, and the pairs layout for moderators in plot.gosh are not translated.
- cumul: non-default `digits` is not modelled.

## Known R quirk reproduced
R's gosh shortcut for FE and DL reports H2 = Q/(k-1). A refit with rma.uni gives H2 = tau2/vt + 1. The refit cross-check therefore excludes H2; all other columns and incl match at about 5e-13.

## Edits to round-1 files
plot_trace.jl: plot! handles log axes. radial.jl: new keywords rec and par_cex.
