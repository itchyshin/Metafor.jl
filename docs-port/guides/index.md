# User guides

Short, practical guides for people who know metafor in R, or who are new to meta-analysis, and want to work in
Julia. Everything here follows the R package **metafor** by Wolfgang Viechtbauer; please cite metafor
(Viechtbauer, 2010, *Journal of Statistical Software*, 36(3), 1-48, https://doi.org/10.18637/jss.v036.i03)
when you use these methods.

All data in these guides are made up. Every code block was run, and every result is shown next to the result
of the same analysis in R metafor 5.3-4.

- [Cheat sheet](cheat-sheet.md): the 60 most used metafor calls, R and Julia side by side.
- [Your first random-effects meta-analysis](tutorial-1-random-effects.md): effect sizes, the pooled estimate,
  heterogeneity, forest and funnel plots, leave-one-out, and small-study checks.
- [Moderators and meta-regression](tutorial-2-meta-regression.md): continuous and categorical moderators,
  contrasts, the Knapp and Hartung adjustment, and model comparison.
- [Several effects per study with rma.mv](tutorial-3-multilevel.md): multilevel models, heterogeneity by
  level, shared control groups with vcalc, and cluster-robust inference.
