#!/usr/bin/env python3
"""merge E (19 Dec 2026): the ratio table of rule R1 for the rows anova.rma::att and anova.rma::Z of the argument sweep (record argsweep_anova_fresh).
Reads r1-anova-ls-R.json (R, seeds 0 to 20: r1-anova-ls.R) and the results file of the sweep (port value and R value of every failing element, as the comparison wrote them).
One row per failing element; R1 holds for a case only if every row has a ratio (R's largest move over seeds 1 to 20 / gap between Julia and R) of at least 1.
usage: make_r1_table.py <results-jl-argsweep.json> <out.tsv>"""
import json, re, sys
res = {c["id"]: c for c in json.load(open(sys.argv[1]))["cases"]}
R = json.load(open("r1-anova-ls-R.json"))["runs"]; assert [r["seed"] for r in R] == list(range(21))
L = lambda v: v if isinstance(v, list) else [v]
num = lambda x: float("nan") if isinstance(x, str) or x is None else float(x)
g = lambda x: "%.9g" % x
rows = []; ok = {}
for cid, call in (("anova.rma::att", "att"), ("anova.rma::Z", "Z")):
    c = res[cid]; assert c["verdict"] == "differs", (cid, c["verdict"])
    iss = c["channels"]["numbers"]["issues"]; assert c["channels"]["numbers"]["n_issues"] == len(iss)
    ok[cid] = True
    for t in iss:
        m = re.match(r"(\w[\w.]*)\[(\d+)\]: port (\S+), R (\S+) \(abs gap", t); assert m, t
        el, i, port, r0 = m.group(1), int(m.group(2)) - 1, float(m.group(3)), float(m.group(4))
        base = num(L(R[0][call][el])[i]); assert abs(base - r0) <= 1e-15 * max(1.0, abs(r0)), (cid, el, base, r0)   # seed 0 reproduces the stored R result
        vals = [num(L(r[call][el])[i]) for r in R[1:]]
        gap = abs(port - r0); move = max(abs(v - r0) for v in vals); ratio = move / gap
        tol = lambda v: abs(port - v) <= 1e-8 + 1e-6 * abs(v)
        eq = [str(s + 1) for s, v in enumerate(vals) if tol(v)]
        na = [str(s + 1) for s, v in enumerate(vals) if v != v]
        verdict = "FOUND (R moves at least the gap)" if ratio >= 1 and not na else "NOT FOUND"
        ok[cid] &= verdict.startswith("FOUND")
        rows.append(["anova", "argsweep_anova_fresh", cid.replace("::", "/"), f"{el}[{i + 1}]", g(port), g(r0), g(gap), g(move), "%.5g" % ratio, ",".join(eq) or "-", ",".join(na) or "-", "; ".join(g(v) for v in vals), verdict, ""])
with open(sys.argv[2], "w") as f:
    f.write("# 19 Dec 2026 (merge E): rule R1 for two rows of the argument sweep of anova (anova(uLS, att=2) and anova(uLS, Z=c(0, 1)); uLS = rma.uni(yi, vi, scale=~ ablat) on dat.bcg, measure RR). Live R 4.6.0, metafor 5.3-4, macOS arm64.\n")
    f.write("# Seed 0 = unchanged inputs (equals the stored R result of the sweep); seeds 1 to 20: yi and vi multiplied by 1 + 1e-12 u, u uniform on (-1, 1), set.seed(seed) (r1-anova-ls.R; raw values r1-anova-ls-R.json).\n")
    f.write("# port value and R seed 0 are the numbers the comparison of the sweep wrote for the failing element (rerun of 19 Dec 2026). 'seeds where R equals the port' = within the tolerance of the sweep for this kind of number (1e-8 + 1e-6 |R|).\n")
    f.write("name\trecord\tcase id\telement\tport value\tR seed 0 (oracle)\tport-R abs gap\tR max move over seeds 1-20\tmove/gap\tseeds where R equals the port\tseeds where R's NA status or text changes\tR values seeds 1..20\tverdict\textra note\n")
    for r in rows: f.write("\t".join(r) + "\n")
for r in rows: print(r[2], r[3], "gap", r[6], "move", r[7], "ratio", r[8], "equal seeds", r[9], r[12])
print("R1 holds for:", [k for k, v in ok.items() if v])
