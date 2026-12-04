# Metafor.jl

**Meta-analysis in Julia. Based on the R package metafor by Wolfgang Viechtbauer (original R package author), version 5.3-4.**

## Who this is for

You run meta-analyses in R with `metafor` and want the same models, with the same numbers, in
Julia. Function names follow R where they can. R's dots become underscores, so `rma.mv()` is
`rma_mv()`, `rma.uni()` is `rma_uni()` and `transf.exp.int()` is `transf_exp_int()`. Arguments keep
their R names and are passed as keywords (`mods = ...`, `random = "~ 1 | study"`, `method = "REML"`).

## Status: early preview

- This is an early preview. It is **not in the Julia General registry**, so `] add Metafor` will
  not find it. Use it from a local copy of this folder, as shown below.
- Much of R metafor is here, but not all of it, and not every option of every function.
  If something is missing, you get a clear "not implemented" error rather than a wrong answer.
- Each function in the online reference carries a status label that says how closely it has
  been checked against R (see "What NOT VERIFIED means" below).

## Install from the local folder

The package is developed and tested on Julia 1.13 (the committed `Manifest.toml` was resolved on
1.13.4). From inside this folder:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); using Metafor'
```

The first run downloads the dependencies (DataFrames, Distributions, Optim, StatsModels, Tables
and a few standard libraries) if you do not already have them, then compiles the package, which
takes a minute or two. DataFrames is a hard dependency, because `load_dataset()` returns a
DataFrame. After that it works offline. Start Julia the same way to use the package:

```sh
julia --project=.
```

On Julia 1.12 the same command works (checked). On Julia 1.10 (checked; 1.11 was not tried) the
committed `Manifest.toml` does not match the standard libraries, and `Pkg.instantiate()` stops with an error about the
StyledStrings package. Delete `Manifest.toml` first, and Julia resolves the dependencies itself:

```sh
rm Manifest.toml
julia --project=. -e 'using Pkg; Pkg.instantiate(); using Metafor'
```

Julia 1.10 is not fully supported yet: one error type used by the package (`FieldError`) does
not exist before Julia 1.12, so a few error paths fail differently there.

To use it from another project instead, run `using Pkg; Pkg.develop(path = "/path/to/this/folder")`
in that project.

## Three examples

All numbers below are made up. Each example prints the same results R metafor gives for the
same input (checked with R metafor 5.3-4). Paste them into the Julia prompt.

### 1. Odds ratios from 2x2 tables, random-effects model

```julia
using Metafor

# events and non-events in the treatment (ai, bi) and control (ci, di) groups
dat = escalc("OR"; ai = [12, 8, 20, 5, 15], bi = [38, 42, 60, 25, 35],
                   ci = [20, 15, 30, 10, 18], di = [30, 35, 50, 20, 32])
display(dat)                   # log odds ratios (yi) and their sampling variances (vi)

res = rma(dat.yi, dat.vi)
display(res)                   # pooled log odds ratio -0.6208, SE 0.1974, p = 0.0017
p = predict(res; transf = transf_exp_int)
p.pred, p.ci_lb, p.ci_ub       # back on the odds-ratio scale: 0.54 (0.37 to 0.79)
```

### 2. Standardised mean differences with a moderator

```julia
using Metafor

dat = escalc("SMD"; m1i = [5.2, 6.1, 4.8, 7.0, 5.5, 6.3], sd1i = [1.1, 1.3, 0.9, 1.5, 1.2, 1.0],
                    n1i = [20, 25, 18, 30, 22, 26],
                    m2i = [4.6, 5.0, 4.5, 5.6, 5.1, 5.2], sd2i = [1.0, 1.2, 1.0, 1.4, 1.1, 1.1],
                    n2i = [20, 24, 19, 28, 21, 25])
temperature = [12, 18, 10, 24, 14, 20]

res = rma(dat.yi, dat.vi; mods = temperature)
display(res)                                     # slope 0.0516 per degree, p = 0.043
p = predict(res; newmods = [15, 25])
p.pred, p.ci_lb, p.ci_ub                         # predicted effect at 15 and 25 degrees
```

### 3. Several effect sizes per study (multilevel model)

```julia
using Metafor

d = (study = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5],
     es    = collect(1:10),
     yi    = [0.30, 0.45, 0.10, 0.22, 0.55, 0.60, 0.05, 0.18, 0.40, 0.25],
     vi    = [0.04, 0.05, 0.03, 0.04, 0.06, 0.05, 0.02, 0.03, 0.05, 0.04])

res = rma_mv(d.yi, d.vi; random = "~ 1 | study/es", data = d)
res.beta, res.se, res.ci_lb, res.ci_ub           # 0.278, SE 0.083, CI 0.116 to 0.440
res.sigma2                                       # between-study and within-study variances
```

## Running the tests

```sh
julia --project=. test/port/run_all.jl
```

This runs every test file and prints one table with the passed, failed and skipped counts
and the time each one took. It runs one file at a time with few threads, so it stays light on a shared computer;
`--jobs 2` runs two at once. Each file starts its own Julia session, so a full run takes a
while. Some tests compare against saved R results that are not in this folder, and those
fail when the files are missing.

## What NOT VERIFIED means

The online reference gives every function one of these labels:

- **Measured**: the results were compared with R metafor on a stated number of cases, at a
  stated tolerance, and no gaps are listed.
- **Measured with gaps**: compared with R, but some cases did not match or some options are
  not implemented. The gaps are listed.
- **Recorded as matching R**: a record says it matched R, but the record lacks a tolerance or
  usable case counts. Read the details; this is weaker than the two labels above.
- **NOT VERIFIED against R**: no comparison with R is recorded yet. Treat its results as
  unchecked. This does not mean they are wrong. Check important results against R yourself.

## More documentation

- [Documentation site](https://itchyshin.github.io/Metafor.jl/): a getting-started guide, tutorials
  and the function reference with status labels.
- [COMPATIBILITY.md](COMPATIBILITY.md): what is supported, partly supported, missing, or
  deliberately different from R.

## Credit and licence

Based on the R package metafor by Wolfgang Viechtbauer (original R package author). All of the
statistical methods, defaults and printed output come from
[metafor](https://www.metafor-project.org/). Please cite the R package when you use this one:

> Viechtbauer, W. (2010). Conducting meta-analyses in R with the metafor package.
> *Journal of Statistical Software*, 36(3), 1–48. https://doi.org/10.18637/jss.v036.i03

The Julia version is written by Shinichi Nakagawa, Yefeng Yang and Wolfgang Viechtbauer. From the [NOTICE](NOTICE) file:

```text
Copyright (C) Wolfgang Viechtbauer (original R package metafor)
Copyright (C) 2026 Shinichi Nakagawa, Yefeng Yang and Wolfgang Viechtbauer (Python and Julia versions)
Licensed under the GNU General Public License, version 2 only (GPL-2.0-only).
```

The R package metafor is licensed GPL (>= 2), which allows this package to be distributed under version 2 only. The
reason for "only": some of the translated code (numDeriv, Rsolnp, metaBLUE and mvtnorm, see [NOTICE](NOTICE)) is licensed
GPL version 2 only. The full text is in [LICENSE](LICENSE).

The methods `"qe"`, `"bc"` and `"mln"` of `conv_fivenum()` translate the R package estmeansd, which is GPL-3.0-or-later
and cannot be combined with GPL-2.0-only code in one work. They are therefore in a separate, optional add-on package,
[MetaforEstmeansd](addons/MetaforEstmeansd), under GPL-3.0-or-later. It is not part of Metafor. Without it these three
methods stop with a message that says how to add it; the method `"blue"` and everything else work without it.

**Open question (owners and adviser).** estmeansd is the only GPL-3 translation that has been split off. These remaining
translations of GPL-3 code are still inside this GPL-2.0-only package, and GPL-3 code cannot be combined with
GPL-2.0-only code in one distributed work: calculus (`deltamethod()`, `hesspack = "calculus"`), clubSandwich
(`robust(clubSandwich = TRUE)`), the Hessians derived from pracma (it is not settled whether they are translations), and
the BiasedUrn / stocc density in `llplot()` (it is not settled whether it is a derived work). This is open and
undecided; see [NOTICE](NOTICE).
