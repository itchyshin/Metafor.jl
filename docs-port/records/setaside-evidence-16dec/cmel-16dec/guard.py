#!/usr/bin/env python3
"""Stage 3b guard (owner ruling of 16 Dec 2026, option B): for every failing element of the dat.bcg CM.EL cases of the rerun records,
the port's value against R's own non-default results (hesspack = "pracma"; hessianCtrl r = 4) and, for QE.Wld, the exact value.
Pass when the port is within the record tolerance (kind B: rtol 1e-6 plus atol 1e-8) of R's pracma result (QE.Wld: of the exact value)."""
import json, re, math
N = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/julia-l2-build-16dec"
E = json.load(open(N + "/stage3b/cmel-r-settings.json"))
P, R4, D = E["ML_pracma"], E["ML_r4"], E["ML_default"]
EXACT_QE = 163.0894   # closed form at R's own point (cmel-sheet-16dec, Julia lane cmel2); 4 significant decimals as published
z = 1.959963984540054
def derived(S):
    b, se, t2 = (S["beta"][0] if isinstance(S["beta"], list) else S["beta"]), S["se"], S["tau2"]
    d = dict(se=se, zval=S["zval"], pval=S["pval"], **{"ci.lb": S["ci.lb"], "ci.ub": S["ci.ub"]}, vb=(S["vb"][0] if isinstance(S["vb"], list) else S["vb"]), QM=S["QM"], QMp=S["QMp"],
             **{"se.tau2": S["se.tau2"], "ci.lb.tau2": S["ci.lb.tau2"], "ci.ub.tau2": S["ci.ub.tau2"]})
    d["pi.lb"] = b - z * math.sqrt(se * se + t2); d["pi.ub"] = b + z * math.sqrt(se * se + t2)
    d["cr.lb"], d["cr.ub"] = d["pi.lb"], d["pi.ub"]
    return d
dp, d4, dd = derived(P), derived(R4), derived(D)
cases = {}
for f, key in (("lanes/mh/results-jl-mh-methods.json", None), ("lanes/fits/results-jl-fits.json", None), ("lanes/objects/results-jl-w2-summary-sel-matreg-objects.json", None)):
    d = json.load(open(N + "/" + f)); cs = d["cases"]
    for k, c in cs.items():
        if not (k.startswith("G_CM.EL/") or k in ("rma/GL_cmel", "summary/GL_cmel")): continue
        ok = c.get("pass", c.get("ok"))
        if ok: continue
        cases[(f.split("/")[1], k)] = c["issues"]
rows = []; allok = True
for (lane, k), iss in sorted(cases.items()):
    for s in iss:
        m = re.search(r"(?:kind B\) )?([A-Za-z0-9.]+)\[1\]: got ([-0-9.e]+), R ([-0-9.e]+)", s) or re.search(r"^\[1\]: got ([-0-9.e]+), R ([-0-9.e]+)", s)
        if m and m.lastindex == 3: el, got, rr = m.group(1), float(m.group(2)), float(m.group(3))
        elif m: el, got, rr = "vb", float(m.group(1)), float(m.group(2))
        elif "Wld(df = 12)" in s:
            got = float(re.search(r"Julia 'Wld\(df = 12\) = ([0-9.]+)", s).group(1)); el = "QE.Wld (printed)"; rr = 268.4537
        else:
            rows.append((lane, k, s[:60], "", "", "", "", "UNPARSED")); allok = False; continue
        if el.startswith("QE.Wld"):
            ref = EXACT_QE; ok = abs(got - ref) <= 1e-8 + 1e-6 * abs(ref) if "printed" not in el else abs(got - ref) <= 1.5e-4
            rows.append((lane, k, el, got, rr, R4["QE.Wld"], ref, "ok" if ok else "NO")); allok &= ok; continue
        ref = dp[el]; ok = abs(got - ref) <= 1e-8 + 1e-6 * abs(ref)
        rows.append((lane, k, el, got, rr, d4[el], ref, "ok" if ok else "NO")); allok &= ok
with open(N + "/stage3b/guard.tsv", "w") as f:
    f.write("lane\tcase\telement\tport\tR default (r = 16)\tR hessianCtrl r = 4\treference (R pracma; QE.Wld: exact)\twithin kind B of reference\n")
    for r in rows: f.write("\t".join(str(x) for x in r) + "\n")
print(len(rows), "elements,", sum(r[-1] == "ok" for r in rows), "within kind B of the reference; all ok:", allok)
for r in rows:
    if r[-1] != "ok": print(r)
