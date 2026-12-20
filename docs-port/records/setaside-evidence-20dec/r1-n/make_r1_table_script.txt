#!/usr/bin/env python3
"""lane jl-n-perm (20 Dec 2026): the ratio table of rule R1 for the row permutest.rma.ls::att of the argument sweep (record argsweep_permutest_fresh).
Reads r1-permutest-ls-att-R.json (R, seeds 0 to 20: r1-permutest-ls-att.R) and the results file of the sweep (port value and R value of every failing element, as the comparison wrote them).
One row per failing element; R1 holds for the case only if every row has a ratio (R's largest move over seeds 1 to 20 / gap between Julia and R) of at least 1.
usage: make_r1_table.py <results-jl-argsweep.json> <out.tsv>"""
import json, re, sys
res = {c["id"]: c for c in json.load(open(sys.argv[1]))["cases"]}
J = json.load(open("r1-permutest-ls-att-R.json")); R = J["runs"]; D15 = J["d15"]["att"]; assert [r["seed"] for r in R] == list(range(21))
L = lambda v: v if isinstance(v, list) else [v]
num = lambda x: float("nan") if isinstance(x, str) or x is None else float(x)
g = lambda x: "%.9g" % x
rows = []; ok = {}
for cid, call in (("permutest.rma.ls::att", "att"),):
    c = res[cid]; assert c["verdict"] == "differs", (cid, c["verdict"])
    iss = c["channels"]["numbers"]["issues"]; assert c["channels"]["numbers"]["n_issues"] == len(iss)
    ok[cid] = True
    for t in iss:
        m = re.match(r"(\w[\w.]*)\[(\d+)\]: port (\S+), R (\S+) \(abs gap", t); assert m, t
        el, i, port, r0 = m.group(1).replace("_", "."), int(m.group(2)) - 1, float(m.group(3)), float(m.group(4))   # the sweep writes se_alpha for R's se.alpha
        base = num(L(R[0][call][el])[i]); assert abs(base - r0) <= 1e-15 * max(1.0, abs(r0)), (cid, el, base, r0)   # seed 0 reproduces the stored R result
        vals = [num(L(r[call][el])[i]) for r in R[1:]]
        gap = abs(port - r0); move = max(abs(v - r0) for v in vals); ratio = move / gap
        tol = lambda v: abs(port - v) <= 1e-8 + 1e-6 * abs(v)
        eq = [str(s + 1) for s, v in enumerate(vals) if tol(v)]
        na = [str(s + 1) for s, v in enumerate(vals) if v != v]
        verdict = "FOUND (R moves at least the gap)" if ratio >= 1 and not na else "NOT FOUND"
        ok[cid] &= verdict.startswith("FOUND")
        d15 = num(L(D15[el])[i]); rel15 = abs(d15 - port) / abs(port)
        assert rel15 <= 5e-15, (el, d15, port)   # R, given the port's 15-digit inputs, returns the port's number (the R file stores 15 significant digits)
        rows.append(["permutest", "argsweep_permutest_fresh", cid, f"{m.group(1)}[{i + 1}]", g(port), g(r0), g(gap), g(move), "%.5g" % ratio, ",".join(eq) or "-", ",".join(na) or "-", "; ".join(g(v) for v in vals), verdict,
                     "R with yi and vi rounded to 15 significant digits (the port's inputs in the sweep): %.15g; port %.15g (both with 15 significant digits, as the R file stores them)" % (d15, port)])
with open(sys.argv[2], "w") as f:
    f.write("# 20 Dec 2026 (lane jl-n-perm): rule R1 for one row of the argument sweep of permutest (permutest(uLS3, iter=10, att=2) after set.seed(1234); uLS3 = rma.uni(yi, vi, scale=~ ablat + yrc) on dat.bcg, measure RR, yrc = year - 1966). Live R 4.6.0, metafor 5.3-4, macOS arm64.\n")
    f.write("# Seed 0 = unchanged inputs (equals the stored R result of the sweep); seeds 1 to 20: yi and vi multiplied by 1 + 1e-12 u, u uniform on (-1, 1), set.seed(seed) (r1-permutest-ls-att.R; raw values r1-permutest-ls-att-R.json).\n")
    f.write("# port value and R seed 0 are the numbers the comparison of the sweep wrote for the failing element (rerun of 19 Dec 2026; the port at bc7f90fe returns the same port values, port-att-bc7f90fe.txt). 'seeds where R equals the port' = within the tolerance of the sweep for this kind of number (1e-8 + 1e-6 |R|).\n")
    f.write("name\trecord\tcase id\telement\tport value\tR seed 0 (oracle)\tport-R abs gap\tR max move over seeds 1-20\tmove/gap\tseeds where R equals the port\tseeds where R's NA status or text changes\tR values seeds 1..20\tverdict\textra note\n")
    for r in rows: f.write("\t".join(r) + "\n")
for r in rows: print(r[2], r[3], "gap", r[6], "move", r[7], "ratio", r[8], "equal seeds", r[9], r[12], "|", r[13])
print("R1 holds for:", [k for k, v in ok.items() if v])
