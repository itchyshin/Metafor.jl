#!/usr/bin/env python3
"""Add name-map.json entries for exports that are new since build_shared.py last ran. Additive only:
existing entries are never changed. Run from the worktree root:
    python3 docs-port/shared/add_new_exports.py <file with one current Julia export per line>
R names come from the API contract (julia column) or, where the contract lists the name only under a method
signature, from the table below. Every R name used here is checked against an \\alias{} in the pinned man/*.Rd,
and the section comes from the pinned _pkgdown.yml (pkgdown-0031b3e.json, rd_first_section). A name with no R
counterpart gets section None (the final, Julia-side section), like the other helpers. Nothing here sets a status.
"""
import csv, glob, json, os, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINNED = Path(os.environ.get("METAFOR_PINNED",
    "/private/tmp/claude-503/-Users-z3437171--claude-spares-spare-wRsNKE/890d0f3e-7962-4f8a-92c7-e3a9b7d4511d/scratchpad/pinned/x/metafor-0031b3ea9d76a38fde69961af957a3fe16f40c1a"))
CONTRACT = Path(os.environ.get("METAFOR_PLAN", str(Path.home() / "Dropbox" / "Github Local" / "metafor-py" / "planning"))) / "m2" / "api-contract.csv"

# exports whose contract row is a method signature only (as_data_frame(::AnovaRma) and so on): R method name
MANUAL = {
    "as_data_frame_anova": ["as.data.frame.anova.rma"], "as_data_frame_confint": ["as.data.frame.confint.rma"],
    "as_data_frame_list_anova": ["as.data.frame.list.anova.rma"], "as_data_frame_list_confint": ["as.data.frame.list.confint.rma"],
    "as_data_frame_list_rma": ["as.data.frame.list.rma"], "as_data_frame_vif": ["as.data.frame.vif.rma"],
    "as_matrix_list_rma": ["as.matrix.list.rma"], "head_list_rma": ["head.list.rma"], "tail_list_rma": ["tail.list.rma"],
    "subset_list_rma": ["[.list.rma"], "set_list_rma": ["$<-.list.rma"],
    "subset_vcovmat": ["[.vcovmat"], "format_vcovmat": ["print.vcovmat"],
    "coef_deltamethod": ["coef.deltamethod"], "vcov_deltamethod": ["vcov.deltamethod"], "print_deltamethod": ["print.deltamethod"],
    "confint_rma_mv": ["confint.rma.mv"], "confint_selmodel": ["confint.rma.uni.selmodel"],
    "matreg_confint": ["confint.matreg"], "matreg_predict": ["predict.matreg"], "matreg_print": ["print.matreg"],
    "matreg_summary": ["summary.matreg"], "formula_rma": ["formula.rma"], "model_matrix_rma": ["model.matrix.rma"],
    "simulate_rma": ["simulate.rma"], "update_rma": ["update.rma"], "se_rma": ["se.rma"],
    "plot_permutest": ["plot.permutest.rma.uni"], "plot_rma_glmm": ["plot.rma.glmm"], "plot_rma_mv": ["plot.rma.mv"],
    "plot_selmodel": ["plot.rma.uni.selmodel"], "plot_vif": ["plot.vif.rma"], "points_regplot": ["points.regplot"],
    "qqnorm_rma_glmm": ["qqnorm.rma.glmm"], "qqnorm_rma_mv": ["qqnorm.rma.mv"],
    "rtext_fsn": ["print.fsn"], "rtext_gosh": ["print.gosh.rma"], "rtext_hc": ["print.hc.rma.uni"], "rtext_hettest": ["print.hettest"],
    "rtext_infl": ["print.infl.rma.uni"], "rtext_mv": ["print.rma.mv"], "rtext_permutest": ["print.permutest.rma.uni"],
    "rtext_profile": ["print.profile.rma"], "rtext_ranktest": ["print.ranktest"], "rtext_regtest": ["print.regtest"],
    "rtext_tes": ["print.tes"], "rtext_vif": ["print.vif.rma"],
}
# result types: the R class they hold (only where the class exists in the pinned NAMESPACE)
TYPE_R = {"ListAnovaRma": "list.anova.rma", "DeltaMethod": "deltamethod", "MatregSummary": "summary.matreg"}

def main(exports_file):
    m = json.load(open(HERE / "name-map.json", encoding="utf-8"))
    pk = json.load(open(HERE / "pkgdown-0031b3e.json", encoding="utf-8"))
    alias = {}
    for f in glob.glob(str(PINNED / "man" / "*.Rd")):
        rd = os.path.basename(f)[:-3]
        for a in re.findall(r"\\alias\{([^}]*)\}", open(f, encoding="utf-8", errors="replace").read()):
            alias.setdefault(a, rd)
    by = {}
    for r in csv.DictReader(open(CONTRACT, encoding="utf-8")):
        mm = re.match(r"^([A-Za-z_][A-Za-z0-9_!]*)$", r["julia"].strip())
        if mm:
            by.setdefault(mm.group(1), []).append((r["r_name"], r["rd_page"].replace(".Rd", "")))
    now = [l.strip() for l in open(exports_file) if l.strip()]
    added = []
    for n in now:
        if n in m["names"]:
            continue
        refs = list(by.get(n, [])) or [(r, alias[r]) for r in MANUAL.get(n, []) if r in alias]
        for r in MANUAL.get(n, []):
            r in alias or sys.exit(f"{n}: R name {r!r} has no alias in the pinned man/*.Rd")
        prim = next((r for r in refs if r[0].replace(".", "_") == n), refs[0] if refs else None)
        sec = pk["rd_first_section"].get(prim[1]) if prim else None
        if prim and sec is None:
            sys.exit(f"{n}: Rd page {prim[1]!r} is in no pkgdown section")
        m["names"][n] = {"r_names": [r for r, _ in refs], "primary_r": prim[0] if prim else None, "rd": prim[1] if prim else None,
                         "section": sec, "r_class": TYPE_R.get(n), "in_py": False, "in_jl": True, "added": os.environ.get("ADDED_DATE", "2026-11-28")}
        added.append((n, prim[0] if prim else None, sec))
    json.dump(m, open(HERE / "name-map.json", "w", encoding="utf-8"), indent=1)
    (HERE / "exports-jl.txt").write_text("\n".join(now) + "\n")
    for a in added:
        print("added", *a, sep="\t")
    print(len(added), "entries added;", sum(1 for a in added if a[2] is None), "with no R counterpart (final section)")

if __name__ == "__main__":
    main(sys.argv[1])
