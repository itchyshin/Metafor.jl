# 20 Dec 2026 (lane jl-n-glmm): every failing element of rma/GL_niel_cmel and rma/GL_tzero_cmel (port values from the record's own
# results file, lane jl-l2-objects-16dec-s3) against R under six settings (cmel-niel-tzero-r-settings.json).
# kind B: |port - R| <= 1e-8 + 1e-6 |R|. Nothing is decided here; the table is evidence only.
import json, re, sys
res = json.load(open(sys.argv[1])); R = json.load(open("cmel-niel-tzero-r-settings.json"))
S = ["default", "r4", "r6", "r8", "pracma", "calculus"]
out = ["case\telement\tport\t" + "\t".join("R " + s for s in S) + "\t" + "\t".join("kind B vs " + s for s in S)]
for c in (res["cases"].values() if isinstance(res["cases"], dict) else res["cases"]):
    if c.get("rcase") not in ("rma/GL_niel_cmel", "rma/GL_tzero_cmel"): continue
    ds = c["fit"].split("_")[1]
    for i in c["issues"]:
        m = re.match(r"rma numbers \(kind B\) ([\w.]+)\[1\]: got (\S+), R (\S+) ", i)
        el, pv = m.group(1), float(m.group(2))
        vals = [R[ds + "_" + s][el] for s in S]
        assert abs(vals[0] - float(m.group(3))) <= 1e-12 * abs(vals[0]) + 1e-300, (el, vals[0], m.group(3))   # today's R default = the record's R
        ok = ["ok" if abs(pv - v) <= 1e-8 + 1e-6 * abs(v) else "%.2e" % (abs(pv - v) / abs(v)) for v in vals]
        out.append("\t".join([c["rcase"], el, repr(pv)] + [repr(v) for v in vals] + ok))
open("guard-niel-tzero.tsv", "w").write("\n".join(out) + "\n")
for l in out: print("\t".join(l.split("\t")[:2] + l.split("\t")[9:]))
