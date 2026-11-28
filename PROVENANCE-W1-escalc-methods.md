# PROVENANCE: W1 escalc methods (Julia)

Port of the methods of the R `escalc` class from metafor 5.3-4 (GPL-2.0-or-later):
`[.escalc`, `$<-.escalc`, `cbind.escalc`, `rbind.escalc`, `summary.escalc`, `aggregate.escalc`,
`print.escalc` (and `head` on such objects). R sources read: `methods.escalc.r`, `summary.escalc.r`,
`aggregate.escalc.r`, `print.escalc.r`, `misc.func.hidden.r`.

## Files
- `src/port/escalc_methods.jl` : submodule `MetaforPort.EscalcMethods`. Inclusion: add
  `include("escalc_methods.jl")` inside `module MetaforPort` after `include("print_s5.jl")`, then
  `using .EscalcMethods` if the names should be exported. The file imports `Escalc`, `head`, `_rfmtx`, `_rfmtp`,
  `_rformat_num`, `_rline`, `_RDIGITS`, `_rnum`, `_make_unique` from the parent. `src/port/escalc.jl` is not edited.
- `test/port/runtests_w1_escalc_methods.jl` : runs the 244 oracle cases (G-methods 141, H-aggregate 103).
- `W1-EXPORTS-escalc-methods.txt` : public names. `head` and `summary` are existing generics that this file extends.

## Design
The pilot `Escalc` struct cannot hold R's attributes (`ni`, `slab`, `measure` on yi; `yi.names`, `digits`, ...). The
methods therefore work on a new carrier type `EscalcFrame` (columns, per-column attributes, object attributes,
row-name kind auto/integer/character, class). `EscalcFrame(::Escalc; var_names, slab, ni, digits)` converts a pilot
result. R's non-standard evaluation (`subset`, `cluster`, `V`, `select`) is modelled by functions of the frame, column
names (symbols or strings) or plain vectors. Julia reserved word: aggregate's `struct` is `struct_`; dots become
underscores (`var_names`, `out_names`, `na_rm`).

## Test results (final run)
244 oracle cases: 191 compared and passed, 45 recorded R error cases raised an error with the same message, 1 known
mismatch (below), 7 not run. 296 passed, 0 failed, 1 broken (the known mismatch). All R warnings recorded in the
oracle (5 cases) are also emitted by the port. Numerics at rtol 1e-10, atol 0.

## Unmatched cases
1. `G-summary-GEN-no-attrs` : all values, names, attributes match; only `row_names_auto` differs. R reports FALSE
   (non-compact integer row names created by the `[[<-` calls on a 2-row hand-built data frame); the port reports
   TRUE. The R internal that causes this was not derived, no numeric gap. Marked `@test_broken`.

## Not run (7 cases that exercise `escalc()` itself, which another lane owns)
`G-attr-escalc-from-escalc-yi.names-union`, `G-attr-escalc-from-escalc-new-names-union`,
`G-attr-escalc-from-summary-keeps-out.names`, `G-attr-ni-values-after-drop00`, `G-attr-ni-values-after-add`,
`G-attr-ni-after-subset`, `G-attr-ni-after-include`. They need the extended `escalc()` (attribute union, ni handling).

## Deviations
- Julia string sort is not R's locale collation (affects factor level order and mode ties for non-ASCII/mixed case
  only; the oracle cases agree).
- `print_escalc` takes a `width` argument (default 80); the oracle used `options(width=200)`, and the test passes 200.
- Oracle `args` carry no attributes; the test rebuilds input frames (ni, slab, measure, digits) as `escalc()` sets them.
  `molloy2014` is reconstructed from the recorded output columns.
- `[[` is covered by `x.col`; assignment methods act on `EscalcFrame` (the pilot `Escalc` is immutable).
