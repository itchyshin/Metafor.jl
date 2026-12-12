#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-only
"""Label counts before and after the Phase 2 fresh records, from two labels-summary.json files written by gen.jl.

Usage: label_report.py BEFORE/labels-summary.json AFTER/labels-summary.json [report.md [noise_wire.json]]
Prints (and writes, if a third argument is given) a Markdown report: label counts, the names whose label or record changed, every record
with its counts, and the audit list: every record whose counts do not add up, that has no matched-of-cases count, or that has no tolerance
token. Exit 1 if any record on the audit list reads Measured (it must not), or if a name's label is stronger than a record that covers it,
unless that record is wired as R noise for that name (the fourth argument, noise_wire.json, lists exactly its unmatched cases).
Nothing here decides a label: all figures are read from the generator's own output.
"""
import json
import sys

ORDER = ["measured", "recorded", "gaps", "unrec", "trtest", "scope", "loose", "none", "norc"]
RANK = {"norc": -1, "none": 0, "loose": 1, "scope": 2, "trtest": 3, "unrec": 4, "gaps": 5, "recorded": 6, "measured": 7}
TITLE = {"measured": "Measured", "recorded": "Matches R, tolerance not recorded", "gaps": "Partly matches R",
         "unrec": "Recorded comparison, counts not reconciled", "trtest": "Translation test against R",
         "scope": "Group result only; this function itself not verified", "loose": "Group member, not itemised", "none": "Not verified", "norc": "No R counterpart"}


def main():
    before = json.load(open(sys.argv[1]))
    after = json.load(open(sys.argv[2]))
    out = []
    w = out.append
    w("# Julia site: label counts before and after the Phase 2 fresh records")
    w("")
    w(f"Records read from `{after.get('records_root', '?')}` on {after.get('build_date', '?')}. "
      "Before = the Phase 1 fresh records only (lanes jl-fits, jl-plots, jl-fits-club left out); after = all fresh records. "
      "Same generator, same exports, same rule in both runs.")
    w("")
    w("## Label counts")
    w("")
    w("| label | before | after | change |")
    w("|---|--:|--:|--:|")
    for k in ORDER:
        b, a = before["counts"].get(k, 0), after["counts"].get(k, 0)
        w(f"| {TITLE[k]} | {b} | {a} | {a - b:+d} |")
    w(f"| total | {before['total_names']} | {after['total_names']} | {after['total_names'] - before['total_names']:+d} |")
    w("")

    groups = {g["id"]: g for g in after["groups"]}
    changed = []
    for n in sorted(after["names"], key=str.lower):
        x, y = before["names"].get(n), after["names"][n]
        if x is None or x["label"] != y["label"] or x["group_id"] != y["group_id"] or x.get("also_in") != y.get("also_in"):
            changed.append((n, x, y))
    lab = [c for c in changed if c[1] is None or c[1]["label"] != c[2]["label"]]
    w(f"## Names whose label changed: {len(lab)} (record changed, label the same: {len(changed) - len(lab)})")
    w("")
    w("| name | before | after | record before | record after (and second records) |")
    w("|---|---|---|---|---|")
    for n, x, y in changed:
        rec = y["group_id"]
        g = groups.get(rec)
        cnt = f" ({g['passes']} of {g['cases']})" if g and g["passes"] is not None and g["cases"] is not None else ""
        also = "".join(f"; also `{i}` ({groups[i]['label']}, {groups[i]['passes']} of {groups[i]['cases']})" for i in y.get("also_in", []) if i in groups)
        mark = "" if (x is not None and x["label"] == y["label"]) else "**"
        w(f"| `{n}` | {x['label'] if x else '(new name)'} | {mark}{y['label']}{mark} | `{x['group_id'] if x else ''}` | `{rec}`{cnt}{also} |")
    w("")

    sa = [g for g in after["groups"] if g.get("set_aside")]
    nsa = [(n, y["set_aside"]) for n, y in sorted(after["names"].items()) if y.get("set_aside")]
    w(f"## Measured with cases set aside as R numerical noise: {len(sa)} records, {len(nsa)} names")
    w("")
    for g in sa:
        w(f"- `{g['id']}`: {g['passes']} matched + {g['set_aside']} set aside = {g['cases']}; case ids: " + ", ".join(g["set_aside_ids"]))
    for n, k in nsa:
        w(f"- name `{n}`: Measured, {k} set aside")
    if not sa:
        w("(none: no record has only noise-classified unmatched cases)")
    w("")

    w("## Every record after (in page order; folded = its names are shown under another record)")
    w("")
    w("| record | lane | shown | label | matched of cases | tolerance | names |")
    w("|---|---|---|---|--:|---|--:|")
    for g in after["groups"]:
        c = "" if g["passes"] is None and g["cases"] is None else f"{g['passes'] if g['passes'] is not None else '?'} of {g['cases'] if g['cases'] is not None else '?'}"
        w(f"| `{g['id']}` | {g['lane'] or 'old record'} | {'yes' if g['displayed'] else 'folded'} | {g['label']} | {c} | {g['tolerance'] or 'not recorded'} | {g['n_names']} |")
    w("")

    w("## Audit: records that can not read Measured (counts do not add up, no matched-of-cases count, or no tolerance token)")
    w("")
    bad = []
    rows = [g for g in after["groups"] if g["reasons_not_measured"] and not g["id"].startswith("tr-")]
    w("| record | fresh | label | reason |")
    w("|---|---|---|---|")
    for g in rows:
        w(f"| `{g['id']}` | {'yes' if g['fresh'] else 'no'} | {g['label']} | {'; '.join(g['reasons_not_measured'])} |")
        if g["kind"] == "measured":
            bad.append(f"record {g['id']} reads Measured although: {'; '.join(g['reasons_not_measured'])}")
    if not rows:
        w("| (none) | | | |")
    w("")
    # a fresh record with every case matched and a tolerance that still does not read Measured: say why (its gap text is not 'none')
    odd = [g for g in after["groups"] if g["fresh"] and g["kind"] != "measured" and not g["reasons_not_measured"]
           and g["passes"] is not None and g["passes"] == g["cases"]]
    if odd:
        w("Fresh records with every case matched and a tolerance that still do not read Measured (their gap text is not the word \"none\", "
          "or a carried limit applies; step 2 of the rule):")
        w("")
        for g in odd:
            w(f"- `{g['id']}`: {g['passes']} of {g['cases']}, {g['tolerance']}, label {g['label']}")
        w("")
    # weakest member wins: no name may be stronger than any record that covers it.
    # Exempt (12 Dec 2026, Shinichi: "yes, exempt them"): a Measured name over a Partly record that the generator wired as R noise for that
    # name ("noise_wired"), where noise_wire.json lists exactly as many cases for that record as the record has unmatched cases. Each
    # exemption is listed in the report; any other stronger-than-record name still fails the audit.
    wire = {}
    if len(sys.argv) > 4:
        wire = json.load(open(sys.argv[4]))
    exempt = []
    for n, y in after["names"].items():
        for i in [y["group_id"]] + list(y.get("also_in", [])):
            g = groups.get(i)
            if g and not g["id"].startswith("tr-") and RANK[y["kind"]] > RANK[g["kind"]]:
                ids = wire.get(n, {}).get("cases", {}).get(i)
                if (y["kind"] == "measured" and g["kind"] == "gaps" and i in y.get("noise_wired", []) and ids is not None
                        and g["cases"] is not None and g["passes"] is not None and len(ids) == g["cases"] - g["passes"]):
                    exempt.append(f"name {n} reads {y['label']} over record {i} ({g['label']}, {g['passes']} of {g['cases']}): "
                                  f"{len(ids)} failing case(s) set aside as R noise: {', '.join(ids)}")
                else:
                    bad.append(f"name {n} reads {y['label']}, stronger than its record {i} ({g['label']})")
    w("## Checks")
    w("")
    w(f"- names add up: before {sum(before['counts'].values())} = {before['total_names']}, after {sum(after['counts'].values())} = {after['total_names']}")
    w(f"- generator warnings: {len(after.get('warnings', []))}")
    w(f"- records that read Measured against the audit, or names stronger than a record that covers them: {len(bad)}")
    for b in bad:
        w(f"  - {b}")
    w(f"- names stronger than a record, exempt because every failing case of that record is wired as R noise (noise_wire.json): {len(exempt)}")
    for e in exempt:
        w(f"  - {e}")
    w("")
    w("## How the records were wired (generator log)")
    w("")
    w("```")
    out.extend(after.get("fresh_log", []))
    w("```")
    text = "\n".join(out) + "\n"
    if len(sys.argv) > 3:
        open(sys.argv[3], "w").write(text)
    print(text)
    ok = not bad and sum(after["counts"].values()) == after["total_names"]
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
