# Q10: robust CR3 on a numerically singular case (lane jl-p100-ruled, 20 Dec 2026)

Owner ruling Q10 (20 Dec 2026, answered "Yes" in chat; `planning/w5/STATE-17dec.md`, section OWNER RULINGS): set aside
`M_assmod/CS/vcov=CR3` of the record `robust_fresh` as R unstable (rule R1).

Case: `rma.mv(yi, V, mods = ~ deltype, random = ~ 1 | study/esid, data = dat.assink2016)`, `V = vcalc(vi, cluster = study, obs = esid, rho = 0.6)`,
then `robust(f, cluster = study, clubSandwich = TRUE, vcov = "CR3")`.

## What was run

- `r-cr3-jitter.R` (copy of `planning/w5/julia-jb-16dec/evidence/robust/B1-R-cr3-jitter.R`, first line reworded): live R 4.6.0, metafor 5.3-4,
  clubSandwich 0.6.1. Seed 0 = the stored inputs; seeds 1 to 20 = every non-integer input (yi, vi, rho, the two sigma2 values) times
  1 + 1e-12 u, u uniform on (-1, 1). Records stop or return, the error text, the smallest reciprocal condition number of the I - H_jj blocks, and the se.
  Output `out/R-cr3-jitter.tsv` is **byte-identical** to the 16 Dec run (`jb-16dec/R-cr3-jitter-16dec.tsv`).
- `port-cr3-seed0.jl` (copy of `jb-16dec/B2-julia-cr3-16dec.jl` with the source path as an argument): the port at local commit 468436e0
  (Julia source identical to `jl-merge-g2-20dec` 5fedd0e0) on the record's oracle inputs
  (`planning/w5/jl-robust-profile-j24/oracle-jl-robust.json`, sha256 9b9235735d121d72ee37e475c2d76e9531fc992a5667d395532b45033409a844).
  Output `out/J-cr3-seed0.txt`: returns, se 0.1735242699, 0.1524149787, 0.1833947463 (same as on 16 Dec).
- `make_r1_table.py` -> `r1-ratio-table.tsv`: one row in the 14-column layout of `records/setaside-evidence-20dec/r1-n/r1-ratio-table.tsv`.

## Result

R stops at seed 0 (rcond 1.25e-16 < eps 2.2e-16) and at 11 of seeds 1 to 20; it returns at 9 (seeds 2, 4, 11, 13, 14, 16, 18, 19, 20)
with se from 0.061 to 1.70, values computed from a singular matrix. R's outcome flips under a 1e-12 change of its inputs, which meets R1
("R's own result turns NA, jumps ... under the 20-seed relative 1e-12 change"). The port returns; it is not shown to be right either, only that R gives no stable reference.

Rerun (about 1 min): `R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript r-cr3-jitter.R` (from this folder);
`JULIA_LOAD_PATH="@:<clone>:<clone>/docs-port:@stdlib" julia --project=<clone> port-cr3-seed0.jl <clone> <oracle-jl-robust.json> > out/J-cr3-seed0.txt`;
`python3 make_r1_table.py`.

Not checked: Linux; other CR3 cases (they match R).
