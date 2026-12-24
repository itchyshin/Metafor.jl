# Repairs of the comparison script (19 December 2026)

The case list, the compared elements and the tolerance (SPEC.md) were written before the Julia side was run and were not changed.
The R oracle was made once and not regenerated.

Runs of the Julia side:
0. Before the source change: 1 of 30 (29 cases stop with "no method matching anova(...)"; the one that passes gives the third model by name).
1. After the source change: 28 of 30. The two printed cases failed on a fault of the comparison script, not of the Julia code:
   the R side prints with options(width = 200) and the Julia side printed at width 80, so a wrapped table was compared with an unwrapped one.
   Repair 1: the Julia side prints at width 200.
2. 28 of 30. The same two cases: the script dropped the empty last line on the Julia side only. Repair 2: dropped on both sides.
3. 30 of 30.
4. 30 of 30 on the committed source (one more source change between runs 3 and 4: a fit given as `digits` stops only where R stops; found by the
   wider test file, not by a case of this comparison).

Negative control (run 3 code): the oracle with LRT of case A/ML/m0-m1-m2 multiplied by 1 + 2e-4 and the error text of D/ML/five reworded: exactly those two cases fail.
