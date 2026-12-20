# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-p100-a (J2): writes the r1-ratio-table.tsv file from the R jitter output beside this script. usage: python3 make_r1_tables.py <Julia delta value>
import json, os, sys, math
H = os.path.dirname(os.path.abspath(__file__))
g = lambda v: "NA" if v != v else "%.10g" % v
num = lambda v: math.nan if isinstance(v, str) or v is None else float(v)
COLS = "name\trecord\tcase id\telement\tJulia value\tR seed 0 (stored)\tJulia-R abs gap\tR max move over seeds 1-20\tmove/gap\tseeds where R equals Julia\tseeds where R's NA status changes\tR values seeds 1..20\tverdict\tnote\n"
def table(folder, src, name, rec, cid, element, get, julia, note):
    runs = json.load(open(os.path.join(H, folder, src)))["runs"]
    assert [r["seed"] for r in runs] == list(range(21))
    r0 = num(get(runs[0])); v = [num(get(r)) for r in runs[1:]]
    na = [str(i + 1) for i, x in enumerate(v) if (x != x) != (r0 != r0)]
    eq = [str(i + 1) for i, x in enumerate(v) if x == x and abs(julia - x) <= 1e-8 + 1e-6 * abs(x)]
    gap = abs(julia - r0); move = max((abs(x - r0) for x in v if x == x), default=math.nan); ratio = move / gap if r0 == r0 else math.nan
    ok = (ratio == ratio and ratio >= 1) or len(na) > 0
    why = "R moves at least the gap" if ratio == ratio and ratio >= 1 else "R's NA status differs from its seed 0 in %d seeds" % len(na)
    row = [name, rec, cid, element, g(julia), g(r0), g(gap), g(move), "NA" if ratio != ratio else "%.5g" % ratio, ",".join(eq) or "-", ",".join(na) or "-", "; ".join(map(g, v)), ("FOUND (%s)" % why) if ok else "NOT FOUND", note]
    with open(os.path.join(H, folder, "r1-ratio-table.tsv"), "w") as f:
        f.write("# 20 Dec 2026, lane jl-p100-a: rule R1, 20 seeds, relative 1e-12 jitter of yi and vi, live R 4.6.0 with metafor 5.3-4 on macOS arm64. Seed 0 = unchanged inputs. Raw values: %s.\n" % src)
        f.write(COLS); f.write("\t".join(row) + "\n")
    print(folder, "seed0", g(r0), "gap", g(gap), "move", g(move), "ratio", row[8], "na", row[10], row[12])
dj = float(sys.argv[1])
table("confint-delta", "r1-confint-delta-R.json", "confint", "argsweep_confint_fresh", "confint.rma.uni.selmodel::delta", "random[3]", lambda r: r["random"][2], dj,
      "upper limit of the delta interval of the beta selection model, delta = 1 (the call of the row is the base call)")
