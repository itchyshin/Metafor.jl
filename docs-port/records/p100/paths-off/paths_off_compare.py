#!/usr/bin/env python3
"""merge p100 (20 Dec 2026): pass sets of the six p100 lanes with the default paths (lane jl-p100-a's results, records/p100/rerun) against the same lanes rerun with
METAFOR_SEL_VECLIB=0 (off-sel) or METAFOR_LS_VECLIB=0 (off-ls). Writes one TSV row per case that passes by default and fails with a path off (record, case, path).
usage: paths_off_compare.py <docs-port> <lanes root> <out.tsv>"""
import json, os, sys
D, L, OUT = sys.argv[1:4]
LANES = {"result-classes": ("rc4", "results-jl-w2-result-classes.json"), "matrix-helpers": ("mathelp", "results-jl-matrix-helpers.json"),
         "text-formula-utils": ("reporter", "results-jl-w2-text-formula-utils-r2.json"), "l2-objects": ("objects", "results-jl-w2-summary-sel-matreg-objects.json"),
         "list-coercion": ("listcoerc", "results-jl-w2-listrma-coercion-thin.json"), "fits": ("fits", "results-jl-fits.json")}
def cases(p):
    j = json.load(open(p)); c = j.get("cases", j)
    if isinstance(c, list): c = {x.get("id") or x.get("case"): x for x in c}
    return {k: (v.get("pass", v.get("passed")) is True, str(v.get("record") or v.get("records") or v.get("type") or v.get("group") or "")) for k, v in c.items() if isinstance(v, dict)}
rows = []; summ = []
for lane, (k, f) in LANES.items():
    base = cases(f"{D}/records/p100/rerun/{lane}/{f}")
    for cfg in ("off-sel", "off-ls"):
        p = f"{L}/{cfg}/{k}/{f}"
        if not os.path.exists(p): summ.append(f"{lane}\t{cfg}\tMISSING"); continue
        off = cases(p)
        lost = [c for c, (ok, _) in base.items() if ok and not off.get(c, (False, ""))[0]]
        gained = [c for c, (ok, _) in off.items() if ok and not base.get(c, (False, ""))[0]]
        summ.append(f"{lane}\t{cfg}\tdefault {sum(v[0] for v in base.values())}/{len(base)}\toff {sum(v[0] for v in off.values())}/{len(off)}\tlost {len(lost)}\tgained {len(gained)}")
        for c in lost: rows.append(f"{lane}\t{cfg}\t{base[c][1]}\t{c}")
with open(OUT, "w") as o:
    o.write("# 20 Dec 2026 (merge p100): cases that match R with the default paths (records/p100/rerun) and fail with one path off. Mac, R 4.6.0, metafor 5.3-4, Julia source of 5fedd0e.\n")
    for s in summ: o.write("# " + s + "\n")
    o.write("lane\tpath_off\trecord\tcase\n")
    for r in rows: o.write(r + "\n")
print("\n".join(summ)); print(len(rows), "cases lost with a path off")
