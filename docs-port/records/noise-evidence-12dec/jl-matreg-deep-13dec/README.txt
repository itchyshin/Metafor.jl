Copies (13 Dec 2026) of the noise evidence for matreg/cor-nearpd, so that the site cites files inside the repository. Nothing was edited.
Sources (under metafor-py/planning/w5):
  PLATFORM-NOTE.md, oracle-jl-matreg.json  <- jl-matreg-deep-13dec/
  PLATFORM-NOTE-postfix.txt                <- jl-matreg-deep-postfix-13dec/
  results-jl-matreg.json                   <- jl-matreg-deep-postfix-13dec/run/matreg/ (post-fix rerun on commit b0a18f4, clean export, Mac arm64, Julia 1.13.4; the values of the record matreg_fresh_13dec)
  jitter/*                                 <- jl-matreg-deep-13dec/jitter/ (R jitter runs: seeds 1..20 at relative 1e-12, seed 0 at 0; analyse.py writes the evidence table)
Re-measured on the post-fix record values (13 Dec 2026): analyse.py run with ../results-jl-matreg.json = the post-fix results above gives 'seed 0 reproduces oracle: True', 37 rows, all noise, and an evidence table byte-identical to jitter/evidence-matreg-cor-nearpd.tsv. The case matreg/cor-nearpd has the same 30 issue lines, case by case, in the post-fix results as in the lane run the table was first made from. The table's record column names the earlier id matreg_fresh; the post-fix record matreg_fresh_13dec has the same failing elements at the same values.
Platform: the measurement holds on the Mac (arm64) build used for the records; on Linux x86_64 the gap is 1.04e-8 and R's movement is about 0.7 times it (PLATFORM-NOTE.md).
