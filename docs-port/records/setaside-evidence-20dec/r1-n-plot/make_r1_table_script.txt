#!/usr/bin/env python3
"""lane jl-n-perm (20 Dec 2026): the ratio table of rule R1 for the rows plot.permutest.rma.uni::alpha and ::QS of the argument sweep (record argsweep_plot_permutest_fresh).
Reads r1-plot-permutest-ls-R.json (R, seeds 0 to 20 and the 15-digit inputs: r1-plot-permutest-ls.R), port-plot-permutest-ls-bc7f90fe.txt (the port at bc7f90fe on the sweep's 15-digit inputs:
port-plot-permutest-ls.jl) and the results file of the sweep. The failing numbers of both rows are x of density() and of hist(), that is zval.alpha.perm[, 2] (360 values); a number fails when
|port - R| > 1e-8 + 1e-6 |R| (kind B of the sweep). One row per failing number, per case and per call. R1 holds for a case only if every row has a ratio of at least 1.
usage: make_r1_table.py <results-jl-argsweep.json> <out.tsv>"""
import json, re, sys
res = {c["id"]: c for c in json.load(open(sys.argv[1]))["cases"]}
J = json.load(open("r1-plot-permutest-ls-R.json")); R = J["runs"]; assert [r["seed"] for r in R] == list(range(21))
P = {l.split("\t")[0]: [float(x) for x in l.split("\t")[1].split()] for l in open("port-plot-permutest-ls-bc7f90fe.txt")}
g = lambda x: "%.9g" % x
k = "zval2"; r0 = [float(x) for x in R[0][k]]; d15 = [float(x) for x in J["d15"][k]]; p = P[k]; assert len(r0) == len(p) == 360
assert all(a == b for a, b in zip(p, d15))   # R, given the port's 15-digit inputs, returns the port's 360 numbers bit for bit
fail = [i for i in range(360) if abs(p[i] - r0[i]) > 1e-8 + 1e-6 * abs(r0[i])]
rows = []; ok = {}
for cid in ("plot.permutest.rma.uni::alpha", "plot.permutest.rma.uni::QS"):
    c = res[cid]; assert c["verdict"] == "differs", (cid, c["verdict"])
    iss = c["channels"]["trace"]["issues"]; assert c["channels"]["trace"]["n_issues"] == len(iss) == 2 and not c["channels"]["numbers"]["issues"]
    ok[cid] = True
    for t in iss:   # the sweep names the first failing number of each call; it must be the first failing number found here, with the same two values
        m = re.match(r"call (\d+) \((\w+)\) x: value at (\d+): R=(\S+) port=(\S+) \(abs gap", t); assert m, t
        call, fn, i1 = m.group(1), m.group(2), int(m.group(3)); assert i1 == fail[0] + 1 and float(m.group(5)) == p[i1 - 1] and abs(float(m.group(4)) - r0[i1 - 1]) <= 1e-15, t
        for i in fail:
            vals = [float(r[k][i]) for r in R[1:]]
            gap = abs(p[i] - r0[i]); move = max(abs(v - r0[i]) for v in vals); ratio = move / gap
            eq = [str(s + 1) for s, v in enumerate(vals) if abs(p[i] - v) <= 1e-8 + 1e-6 * abs(v)]
            verdict = "FOUND (R moves at least the gap)" if ratio >= 1 else "NOT FOUND"
            ok[cid] &= verdict.startswith("FOUND")
            rows.append(["plot_permutest", "argsweep_plot_permutest_fresh", cid, f"call {call} ({fn}) x[{i + 1}]", g(p[i]), g(r0[i]), g(gap), g(move), "%.5g" % ratio, ",".join(eq) or "-", "-", "; ".join(g(v) for v in vals), verdict,
                         "R with yi and vi rounded to 15 significant digits (the port's inputs in the sweep) returns the port's number bit for bit: %.17g" % d15[i]])
with open(sys.argv[2], "w") as f:
    f.write("# 20 Dec 2026 (lane jl-n-perm): rule R1 for two rows of the argument sweep of plot.permutest (plot(pmL6, alpha=2) and plot(pmL6, QS=TRUE); pmL6 = permutest(uLS6, exact=TRUE), uLS6 = rma.uni(yi[1:6], vi[1:6], scale=~ ablat) on dat.bcg, measure RR). Live R 4.6.0, metafor 5.3-4, macOS arm64.\n")
    f.write("# Seed 0 = unchanged inputs; seeds 1 to 20: yi and vi multiplied by 1 + 1e-12 u, u uniform on (-1, 1), set.seed(seed) (r1-plot-permutest-ls.R; raw values r1-plot-permutest-ls-R.json). The failing numbers are x of density() and hist(), the 360 values zval.alpha.perm[, 2]; 6 of the 360 fail.\n")
    f.write("# port value = the port at bc7f90fe on the sweep's 15-digit inputs (port-plot-permutest-ls-bc7f90fe.txt); the first failing number of each call equals the one the comparison of the sweep wrote (rerun of 19 Dec 2026). 'seeds where R equals the port' = within 1e-8 + 1e-6 |R|.\n")
    f.write("name\trecord\tcase id\telement\tport value\tR seed 0 (oracle)\tport-R abs gap\tR max move over seeds 1-20\tmove/gap\tseeds where R equals the port\tseeds where R's NA status or text changes\tR values seeds 1..20\tverdict\textra note\n")
    for r in rows: f.write("\t".join(r) + "\n")
for r in rows[:6]: print(r[2], r[3], "gap", r[6], "move", r[7], "ratio", r[8], "equal seeds", r[9], r[12])
print(len(rows), "rows; R1 holds for:", [k for k, v in ok.items() if v])
