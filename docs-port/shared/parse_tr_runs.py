#!/usr/bin/env python3
"""Read the logs of one run of each test/port/runtests_tr_*.jl file and write shared/tr-runs-jl.json.
Usage: python3 docs-port/shared/parse_tr_runs.py <log folder> <run date> <commit>
Each log is the full output of `julia --project=test/port test/port/runtests_tr_<x>.jl`, followed by a line
"exit <code>". The figures are copied from Julia's own "Test Summary" table; nothing is computed except sums
over the top-level test sets of one file. The file header comment (the R oracle and tolerance it names) is
copied as written. The R names each file covers are the exported names that occur in the file."""
import json, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
WT = HERE.parent.parent

def summary(log):
    lines = log.splitlines(); tot = {"pass": 0, "fail": 0, "error": 0, "broken": 0}; found = False
    for i, ln in enumerate(lines):
        if not ln.startswith("Test Summary:"):
            continue
        cols = [c.strip().lower() for c in ln.split("|", 1)[1].split()]
        if i + 1 >= len(lines):
            continue
        vals = lines[i + 1].split("|", 1)
        if len(vals) < 2:
            continue
        nums = vals[1].split()
        found = True
        # Julia prints only the non-zero columns of Pass/Fail/Error/Broken, in header order, then Total and Time
        for c, v in zip(cols, nums):
            if c in tot and v.isdigit():
                tot[c] += int(v)
    return tot if found else None

def main(logdir, date, commit):
    names = set(json.load(open(HERE / "name-map.json"))["names"])
    out = []
    for f in sorted((WT / "test" / "port").glob("runtests_tr_*.jl")):
        src = f.read_text(encoding="utf-8", errors="replace")
        head = " ".join(l[1:].strip() for l in src.splitlines()[1:12] if l.startswith("#") and not l.startswith("# Run:"))
        log = (Path(logdir) / (f.stem + ".log")).read_text(encoding="utf-8", errors="replace")
        ex = re.findall(r"^exit (\d+)$", log, re.M)
        s = summary(log)
        nm = sorted(n for n in names if re.search(r"(?<![A-Za-z0-9_.])" + re.escape(n) + r"(?![A-Za-z0-9_!])", src))
        out.append({"file": f.name, "header": head, "exit": int(ex[-1]) if ex else None, "summary": s, "names_in_file": nm})
    json.dump({"run_date": date, "commit": commit, "note": "one run of each file on the working copy (uncommitted src changes present)", "runs": out},
              open(HERE / "tr-runs-jl.json", "w"), indent=1)
    for r in out:
        print(r["file"], r["exit"], r["summary"])

if __name__ == "__main__":
    main(*sys.argv[1:4])
