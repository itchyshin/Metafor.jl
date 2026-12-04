#!/usr/bin/env python3
"""Build shared/cross.json: the Python-vs-Julia evidence comparison shown on BOTH sites (identical copy in both worktrees).

Reads (written by the two generators):  <python worktree>/docs-port/_build/evidence-by-name.json
                                         <julia  worktree>/docs-port/_build/evidence-by-name.json
and shared/name-map.json.  Writes shared/cross.json (then copy it to the other worktree; see ALIGNMENT-REPORT.md).

Counterparts: two exports are counterparts when they have the same name, or the same primary R name, or one primary R name is the
other followed by '.' (addpoly / addpoly.default).  Numbers are compared as the LEADING integer of each reported string; the strings
themselves are always shown next to each other.  Nothing is smoothed: any difference is flagged DIFFER.
"""
import json, os, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PYWT = Path(os.environ.get("PYWT", str(Path(os.environ.get("METAFOR_WORK", Path.home() / "metafor-work")) / "metafor-py-m2")))
JLWT = Path(os.environ.get("JLWT", str(Path(os.environ.get("METAFOR_WORK", Path.home() / "metafor-work")) / "Metafor.jl-m2")))
NM = json.loads((HERE / "name-map.json").read_text())["names"]
EV = {"py": json.loads((PYWT / "docs-port/_build/evidence-by-name.json").read_text()),
      "jl": json.loads((JLWT / "docs-port/_build/evidence-by-name.json").read_text())}
PY = [n for n, v in NM.items() if v["in_py"]]
JL = [n for n, v in NM.items() if v["in_jl"]]


def prim(n):
    return NM[n]["primary_r"]


def counterpart(p, j):
    if p == j:
        return True
    a, b = prim(p), prim(j)
    if not a or not b:
        return False
    if a == b:
        return True
    if p not in JL and j not in PY:
        if b.startswith(a + ".") or a.startswith(b + "."):
            return True
        return bool(set(NM[p]["r_names"]) & set(NM[j]["r_names"])) and len(NM[p]["r_names"]) <= 3


edges = {}
for p in PY:
    for j in JL:
        if counterpart(p, j):
            edges.setdefault("py:" + p, []).append(j)
            edges.setdefault("jl:" + j, []).append(p)


def first_int(s):
    m = re.match(r"^[\W_]*(\d[\d,]*)", s or "")   # only a count that STARTS the string; digits inside tags such as 'W4' or 'section 4' are ignored
    return int(m.group(1).replace(",", "")) if m else None


def compare(py, jl):
    sp, sj = py["status"], jl["status"]
    if sp == "none" and sj == "none":
        return "SAME", "Both ports: NOT VERIFIED against R (no numbers to compare)."
    if sp == "none" or sj == "none":
        return "DIFFER", f"Status differs: Python is {py['status_label']}, Julia is {jl['status_label']}."
    parts, flag = [], "SAME"
    for key, lab in (("rcases", "R oracle case count"), ("result", "matched count")):
        a, b = first_int(py[key]), first_int(jl[key])
        if a is None or b is None:
            if key == "result" and sj == "loose":
                parts.append("Julia lists this name as a group member without itemising it, so no matched count is compared.")
            else:
                parts.append(f"{lab}: not comparable by number (Python {a}, Julia {b}); read both texts.")
                if flag == "SAME":
                    flag = "NOT COMPARABLE"
        elif a != b:
            parts.append(f"{lab} DIFFERS: Python {a}, Julia {b}.")
            flag = "DIFFER"
        else:
            parts.append(f"{lab}: {a} on both.")
    if flag != "DIFFER" and py["group_id"] != jl["group_id"]:
        parts.append("The two ports' reports divide the functions into different groups, so the group figures cover different sets of functions.")
    return flag, " ".join(parts)


def source_lines(py, jl):
    if py["lines"]:
        return py["lines"]
    out = []
    if jl["source_tag"]:
        out.append("Julia report source tag (no verbatim line recorded on the Julia side): " + jl["source_tag"])
    if py["source_tag"]:
        out.append("Python report source tag: " + py["source_tag"])
    return out or ["No R comparison is on record in either port for this name."]


def rec(side, n):
    r = dict(EV[side][n])
    r.pop("lines", None)
    return r


by_name = {}
for key, others in edges.items():
    side, n = key.split(":")
    other_side = "jl" if side == "py" else "py"
    others = sorted(others, key=lambda x: (x != n, x.lower()))
    mine = n
    theirs = others[0]
    pn, jn = (mine, theirs) if side == "py" else (theirs, mine)
    pr, jr = EV["py"][pn], EV["jl"][jn]
    flag, detail = compare(pr, jr)
    by_name[key] = {"counterparts": others, "py_names": [mine] if side == "py" else others, "jl_names": [mine] if side == "jl" else others,
                    "py": rec("py", pn), "jl": rec("jl", jn), "flag": flag, "flag_detail": detail,
                    "source": source_lines(pr, jr)}

pairs, seen = [], {}
for key in sorted(by_name):
    if not key.startswith("py:"):
        continue
    e = by_name[key]
    pn = key[3:]
    jn = e["counterparts"][0]
    pr, jr = EV["py"][pn], EV["jl"][jn]
    if pr["status"] == "none" and jr["status"] == "none":
        continue
    gk = (pr["group_id"] or "NV", jr["group_id"] or "NV")
    if gk in seen:
        seen[gk]["_names"].append(pn)
        continue
    d = {"py_group": pr["group"] or "NOT VERIFIED against R", "jl_group": jr["group"] or "NOT VERIFIED against R",
         "py_rcases": pr["rcases"], "jl_rcases": jr["rcases"], "py_result": pr["result"] or pr["status_label"],
         "jl_result": jr["result"] or jr["status_label"], "flag": e["flag"], "flag_detail": e["flag_detail"], "_names": [pn]}
    seen[gk] = d
    pairs.append(d)
for d in pairs:
    ns = d.pop("_names")
    d["names"] = ", ".join(ns[:8]) + (f", ... ({len(ns)} names)" if len(ns) > 8 else "")
order = {"DIFFER": 0, "NOT COMPARABLE": 1, "SAME": 2}
nvtxt = "NOT VERIFIED against R"
pairs.sort(key=lambda d: (1 if nvtxt in (d["py_group"], d["jl_group"]) else 0, order[d["flag"]], d["py_group"]))
json.dump({"by_name": by_name, "pairs": pairs}, open(HERE / "cross.json", "w"), indent=1)
from collections import Counter
print("names with a counterpart:", len(by_name), "| pairs:", len(pairs), "| flags:", dict(Counter(d["flag"] for d in pairs)))
print("by-name flags:", dict(Counter(v["flag"] for k, v in by_name.items() if k.startswith("py:"))))
