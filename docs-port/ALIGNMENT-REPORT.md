# ALIGNMENT-REPORT: Python and Julia documentation sites made structurally identical (2026-11-27)

This file is byte-identical in `/Users/z3437171/metafor-work/metafor-py-m2/docs-port/` and `/Users/z3437171/metafor-work/Metafor.jl-m2/docs-port/`.
Local previews only. Nothing was committed, pushed, installed or published. `src/`, `tests/`, `test/`, `docs/`, every `__init__.py` and `MetaforPort.jl` are untouched.
Where this report and an older `BUILD-REPORT.md` disagree, this report is newer; the two BUILD-REPORT files carry a pointer to it.

## 1. Section mapping: one verified source

* Disagreement found. The Python builder said upstream `_pkgdown.yml` is not on this machine and guessed an 11-section assignment. The Julia builder used 12 sections typed by hand in `gen.jl`.
* Where the real file is. The lead's session scratchpad holds the pinned source archive and its extraction:
  `/private/tmp/claude-503/-Users-z3437171--claude-spares-spare-wRsNKE/890d0f3e-7962-4f8a-92c7-e3a9b7d4511d/scratchpad/pinned/src.tgz` and `.../pinned/x/metafor-0031b3ea9d76a38fde69961af957a3fe16f40c1a/`.
  `_pkgdown.yml` there: 257 lines, sha256 `5cf9b29dbc1357133902c94a9342ea8b5f2ba7bbb544c91537712cb8a949b3f9`. Its `DESCRIPTION` says Version 5.3-4 (Date 2026-11-09). So the Python statement "not on this machine" was wrong (the file exists in the scratchpad, not in the repo).
* What was verified. The yml has 12 active `reference:` sections (the "Datasets" section is commented out upstream). Every topic in it resolves to an Rd file through the `\alias{}` entries of the 114 `man/*.Rd` files (0 unresolved). Julia's hand-typed lists agreed with this resolution for all 114 Rd files (0 differences), so Julia's 12-section mapping is the verified one.
  One Rd file, `hettest`, appears in two sections (Inference Methods and Print Methods); the first is used on both sites.
* What is NOT verified. That this extracted directory really is GitHub commit 0031b3e: evidence is only the directory name (it embeds the full SHA), `DESCRIPTION` 5.3-4, and the archive being the pinned source the lead fetched. I did not contact GitHub, so no independent checksum was compared.
* Result. Both sites now read the SAME two files: `docs-port/shared/pkgdown-0031b3e.json` (sections, descriptions, Rd to section map, with the yml sha256) and `docs-port/shared/name-map.json` (253 names: R names, Rd topic, section, R class). They are built by `shared/build_shared.py` from the pinned source, `planning/m2/api-contract.csv` and the two export lists. The Reference page of each site states the source and the yml sha256.
* Julia result unchanged: all 220 Julia exports kept the section they had before (0 changes). Python result changed: 119 of 187 Python exports moved section, mostly the 64 `transf_*` names (guessed "Effect Sizes", real pkgdown "Convenience Functions") and the Python result and container types, which now sit in the final section, not in Model Fitting / Other Methods.
* Where the Python-column and the Julia-column of the API contract both name a shared export, their primary R name and Rd topic agree for all 154 shared names (0 disagreements).
* Typed by hand (not derived from the contract): the `MANUAL` table in `build_shared.py` (the Julia builder's own entries moved unchanged, plus 9 Python-only entries for escalc methods and `profile`), and the `TYPE_R` class table. These are judgement calls, not verified facts.

## 2. Page set and navbar

Both navbars, checked on every page by `check.py` / `check.jl`: Home, Getting started, Reference, Verification, Plots, Limitations, News.
Python site gained: Verification (one row per evidence record, 42 rows, source tags per row, plus the full Python-vs-Julia table and the NOT VERIFIED list) and Plots (14 plot exports, W3 trace status, smoke calls).
Python navbar lost the search box (Julia has none; the Sphinx search page is still built, not linked). Python layout gained the Julia banner and footer text, and loads the same `site.css` and `extra.css` (both byte-identical across worktrees).
Plots page, interpreter facts: the smoke calls ran under `/Users/z3437171/Dropbox/Github Local/metafor-py/.venv/bin/python` (Python 3.14.8), where `matplotlib` is not importable. Calls used `draw=False`, which returns plot data. `draw=True` was never called by the build. No figure was drawn, viewed or compared on either site. A `matplotlib` exists in `/Users/z3437171/miniconda3` (Python 3.13.2); I did not test whether the port imports there, and nothing on the site claims it.
Python smoke results: forest, funnel, radial, baujat, plot_rma returned `PlotData`; qqnorm raised `NotImplementedInPort` (the port's own message, as on Julia). Julia smoke: same six R functions plus the two trace functions, all returned named tuples except the same qqnorm error; CairoMakie is not available on the Julia side either.

## 3. Final section for language-specific names

Title pattern `<Language>-side types and helpers`: "Python-side types and helpers" (21 names: `NA`, `IMPLEMENTED`, array/frame containers, `EmmGrid`, escalc registry helpers, `get_digits`, `space_on`, `reporter_rmd`, `load_metadat`, `list_metadat`, ...) and "Julia-side types and helpers" (60 names). Python result types (`RmaUni`, `Escalc`, `Matreg`, ...) are NOT in a pkgdown section on either site: they have no R function of the same name, so they sit in the final section on both, each showing its R class where known.

## 4. Same R function: same counterpart, same source line, differences flagged

* Every function page on both sites now has the same sections: Signature, Port documentation, R metafor (R names, Rd topic, pkgdown section), Measured against R, and "Compared with the other port".
* The last block is built from `shared/cross.json` (identical file, built by `shared/build_cross.py` from the two generators' `_build/evidence-by-name.json`). It shows Python and Julia side by side (status, group, R oracle cases, matched, gap), a flag, and the R-comparison source lines, so both sites print the same lines for the same function.
  Counterparts: same export name, same primary R name, or an R name that is the other's plus a dot-suffix (`addpoly` with `addpoly_default`), or shared short R-name lists for names that exist in one port only. 160 of 187 Python exports and 166 of 220 Julia exports have a counterpart.
* Source lines: the Python evidence quotes verbatim lines from MORNING.md and the lane reports; the Julia evidence records only file tags. Where Python has a measured record the verbatim lines are shown on both sites. Where only Julia has one, the page shows the Julia source tag and says no verbatim line is recorded. Julia pages still have no verbatim quote of their own; that is a remaining difference.
* Flag rule: the LEADING integer of each reported string is compared (an earlier first-integer rule mistook "W4" and "section 4" for counts; fixed). If either string has no leading count the flag is NOT COMPARABLE and both texts are shown. Nothing is averaged.
* 45 pair rows are on both Verification pages: 21 DIFFER, 2 NOT COMPARABLE, 22 SAME. Seven of the 45 have a NOT VERIFIED side (mostly Julia result types and Julia group members that Python lists as NOT VERIFIED).
* Both-measured pairs that DIFFER (Python vs Julia, as the reports state them):
  escalc matched 2254 vs 2253 (R cases 2491 on both); escalc methods 240 vs 296; helpers (R cases 1120 on both; Python 1121 passes, one MORE than R cases; Julia only "all", not a count); reshape 979 vs 978 (R cases 978: Python has one more pass than cases); result methods 1293 vs 1291 (R cases 1295); rma.uni and rma.ls 401 vs 403 (R cases 409); publication-bias group 603 vs 597 (R cases 603); llplot 5 vs 6 (R cases 7); profile.rma.ls 14 vs 10 (R cases 16); rma_glmm fits 136 vs 241 (R cases 336 vs "336 of 339"); rma_mv: Python's likelihood-at-R's-estimates group is 96 of 96, Julia's rma_mv group reports full fits 97 of 101, so the R case counts differ (96 vs 101) and the matched counts are not comparable (the two reports group the rma_mv checks differently); influence family: Python reports "all" (and, in MORNING.md, 689 pass / 3 fail; W4 re-run 692 / 0), Julia reports 446 of 446 through the unexported W4Influence module, not the exported W2 versions; utilities group: Python splits getmfopt/setmfopt, emmprep and reporter, Julia has one group of 257 cases, so those rows differ by grouping, not by a measured disagreement.
  The reports contain these inconsistencies themselves; they are shown, not reconciled. Same number on both: radial, labbe, baujat, qqnorm, regplot, addpoly, plot.rma, plot.infl, gosh, cumul plots, plot.profile, forest (35 cases), funnel, matreg, permutest.rma.uni and .rma.ls, profile.rma.uni.selmodel (22 rows SAME).
* Getting started: both pages use the same six invented 2x2 tables. The printed output of escalc, rma_uni (REML), confint and predict, and the meta-regression is IDENTICAL text on both sites (compared programmatically on the built pages). regtest gives the same zval (-2.6253338304098) and pval (0.0086564050098) to 14 significant digits; the last printed digit differs between the two languages' default float formatting (-2.625333830409844 vs -2.6253338304098444). The module-load block and the forest-layout block differ because each language shows different objects.

## 5. Builds re-run

| | Python site | Julia site |
|---|---|---|
| Command | `PYTHONPATH=src <venv python> docs-port/gen.py`, then `(cd docs-port && <venv python> -m sphinx -b html -E -a -W --keep-going source _build/html)`, then `docs-port/check.py` | `julia --project=docs-port docs-port/gen.jl`, then `docs-port/check.jl` |
| Warnings | 0 (Sphinx `-W`, build succeeded) | 0 (generator exits 0) |
| HTML pages | 196 (187 reference + index, home, getting started, verification, plots, limitations, news, R news, search) | 228 (220 reference + index, home, getting started, verification, plots, limitations, news, R news) |
| Exports | 187 (165 non-type, 22 classes; 2 of the non-type names are constants) | 220 (178 functions, 42 types) |
| Against R | 143 measured, 44 NOT VERIFIED | 161 measured, 30 group members not itemised, 29 NOT VERIFIED |
| Internal links | 6244 (2667 with fragment), 0 broken | 4511 (1705 with fragment), 0 broken |
| Navbar / GPL notice and credit | 0 wrong / 0 missing on all pages | 0 wrong / 0 missing on all pages |
| Reference sections | all 12 pkgdown sections plus final section present | same |

Names in both ports: 154. Only in Python: 33 (for example `addpoly`, `gosh`, `profile`, `model_matrix`, the `*_escalc` methods, `load_metadat`). Only in Julia: 66 (for example the `*_trace` functions, `addpoly_default/rma/predict`, `profile_rma_uni/mv`, `rsubset`, `cmicalc`, frame helpers).
Build order to reproduce: gen both once, `python3 docs-port/shared/build_cross.py`, copy `shared/cross.json` and `shared/build_cross.py` to the other worktree, gen both again.
Environment dependency: `build_shared.py` and both R NEWS pages read the pinned source in the session scratchpad path above. That path is volatile; if it is deleted the builds fail (Julia warns, Python errors). The shared JSON files are snapshots and do not need it.

## 6. What still differs, and why

* Generators differ (Sphinx + MyST for Python, a custom Julia generator): same CSS and markup classes, but Sphinx adds its own wrapper classes and `_static`, `search.html`, `objects.inv`.
* Page `<title>` for the Verification and Plots pages differs ("Verification against R" and "Plot pages: current status" on Python, "Verification" and "Plots" on Julia) because Sphinx takes the title from the first heading. Brand text differs by language.
* Docstrings: Python shows plain preformatted docstring text; Julia renders docstring Markdown to HTML.
* R NEWS page: Julia shows the pinned 5.3-4 NEWS.md converted to HTML; Python shows the same file as preformatted text (Markdown rendering would warn under `-W`). Python previously used a 5.0-1 placeholder; that is gone.
* Plots: Python table has 14 rows (R-function level), Julia 21 (adds trace functions). Julia pages have a "Group member, not itemised" status (30 names); Python has none. Python function pages can show more than one evidence block (for example rma_uni: model plus print texts); Julia shows one.
* Julia type pages are `<Name>-class.html`; Python uses that suffix only for case-insensitive collisions.
* Getting started: Python runs all 7 blocks including the import; Julia does not execute block 1.
* Limitations: the topic lists differ because the ports differ; headings and the final "R functions with no exported <Language> name" list follow the same pattern.
* Count of "functions" on the Python site includes 2 constants (`NA`, `IMPLEMENTED`).

## 7. NOT VERIFIED

* The pinned-commit identity of the extracted source (see section 1): no GitHub contact.
* Every Python and Julia count on both sites is copied from MORNING.md and lane reports; none was re-measured here. The cross-port flags compare reported strings only.
* The `MANUAL` mappings and `TYPE_R` classes (section 1) and the counterpart rules for the cross block are my judgement; a few Python-only counterparts (for example `profile` with `profile_rma_uni`/`profile_rma_mv`) rest on shared R names, not on a report.
* Whether `matplotlib` in miniconda would let the port draw figures: not tested. No figure was rendered for either site.
* Visual check scope. Served from temporary `http.server` on 127.0.0.1:8771 (Python) and :8772 (Julia), both stopped afterwards (confirmed refused). Viewed in the browser pane:
  * Desktop width (first at the pane's own 754 px, then emulated 1280x800), Python: Home, Reference index, `reference/escalc.html` (top, R metafor, Measured, Compared with the other port), Verification (top and "Python and Julia compared"), Plots (middle of the table).
  * Desktop 1280x800, Julia: Home, Reference index, `reference/escalc.html` (Compared with the other port), Verification (top).
  * Dark mode (emulated, body background rgb(20, 23, 26) on both): `reference/rma_uni.html` on both sites, Measured and Compared sections.
  * Phone 375x812: Verification (top) on both sites, no horizontal page scroll (scrollWidth 375); Python Plots checked for scroll width only, not looked at.
  * NOT viewed: Getting started, Limitations, News, R NEWS on either site; Julia Plots; the Julia "Python and Julia compared" table; a Julia function page at phone width; tablet width; any of the other function pages.
