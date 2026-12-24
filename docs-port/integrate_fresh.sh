#!/bin/sh
# SPDX-License-Identifier: GPL-2.0-only
# Re-run the fresh-record integration of the Julia site after a record file under planning/w5 has changed.
#
#   docs-port/integrate_fresh.sh [OUTDIR]            label counts only (about 1.5 minutes; writes no page)
#   docs-port/integrate_fresh.sh --site [OUTDIR]     the same, then the whole site and check.jl into OUTDIR/site (not the served folder)
#
# The records are read from their own folders (planning/w5/jl-*/evidence-jl-*-fresh.jl and jl-fits-club/run-club.log), so nothing has to be
# copied: change or regenerate a record file and run this again. OUTDIR defaults to a new temporary folder. Written there:
#   before/labels-summary.json   labels with the Phase 1 fresh records only (lanes jl-fits, jl-plots, jl-fits-club left out)
#   after/labels-summary.json    labels with every fresh record
#   label-report.md              counts before and after, names that changed, every record, the audit list
# After a clean audit the copies in docs-port/evidence_fresh/ are refreshed from the record files (they are a fallback only).
# Exit 1 if the generator warns, if a record that fails the audit reads Measured, or if a name is stronger than a record that covers it.
# This script never writes to docs-port/_build (the folder served on port 8766) and never publishes. To rebuild the served site, run
#   julia --project=docs-port docs-port/gen.jl && julia --project=docs-port docs-port/check.jl
# from the worktree root once the label report is clean.
set -eu
SITE=0
[ "${1:-}" = "--site" ] && { SITE=1; shift; }
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(dirname "$HERE")
OUT=${1:-$(mktemp -d "${TMPDIR:-/tmp}/jl-fresh-labels.XXXXXX")}
JULIA=${JULIA:-$HOME/.juliaup/bin/julia}
PHASE2_LANES=${PHASE2_LANES:-jl-fits,jl-plots,jl-fits-club}
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=${JULIA_NUM_THREADS:-4}
case "$OUT" in "$HERE/_build"|"$HERE/_build"/*) echo "refusing to write into the served folder $OUT" >&2; exit 2;; esac
mkdir -p "$OUT/before" "$OUT/after"
cd "$REPO"
echo "before (without $PHASE2_LANES) ..."
METAFOR_LABELS_ONLY=1 METAFOR_FRESH_SKIP="$PHASE2_LANES" METAFOR_BUILD_DIR="$OUT/before" "$JULIA" --project=docs-port docs-port/gen.jl > "$OUT/before.log" 2>&1 || { tail -20 "$OUT/before.log"; echo "before run failed (log: $OUT/before.log)" >&2; exit 1; }
echo "after (every fresh record) ..."
METAFOR_LABELS_ONLY=1 METAFOR_BUILD_DIR="$OUT/after" "$JULIA" --project=docs-port docs-port/gen.jl > "$OUT/after.log" 2>&1 || { tail -20 "$OUT/after.log"; echo "after run failed (log: $OUT/after.log)" >&2; exit 1; }
python3 "$HERE/tools/label_report.py" "$OUT/before/labels-summary.json" "$OUT/after/labels-summary.json" "$OUT/label-report.md" > /dev/null || { echo "label audit FAILED, see $OUT/label-report.md (section Checks)" >&2; exit 1; }
sed -n '/^## Label counts/,/^## Names/p' "$OUT/label-report.md" | sed '$d'
sed -n '/^## Audit/,/^## How/p' "$OUT/label-report.md" | sed '$d'
echo "report: $OUT/label-report.md"
# keep the fallback copies (used only by a checkout that has no planning folder) equal to the records just read
W5=${METAFOR_W5:-${METAFOR_PLAN:-$HOME/Dropbox/Github Local/metafor-py/planning}/w5}
for f in "$W5"/jl-*/evidence-jl-*-fresh.jl; do
    [ -f "$f" ] && { cmp -s "$f" "$HERE/evidence_fresh/$(basename "$f")" || { cp -p "$f" "$HERE/evidence_fresh/" && echo "copy refreshed: evidence_fresh/$(basename "$f")"; }; }
done
if [ "$SITE" = 1 ]; then
    echo "whole site into $OUT/site ..."
    METAFOR_BUILD_DIR="$OUT/site" "$JULIA" --project=docs-port docs-port/gen.jl > "$OUT/site-gen.log" 2>&1 || { tail -30 "$OUT/site-gen.log"; echo "site build failed (log: $OUT/site-gen.log)" >&2; exit 1; }
    METAFOR_BUILD_DIR="$OUT/site" "$JULIA" --project=docs-port docs-port/check.jl > "$OUT/site-check.log" 2>&1 || { tail -30 "$OUT/site-check.log"; echo "check.jl failed (log: $OUT/site-check.log)" >&2; exit 1; }
    tail -3 "$OUT/site-check.log"
    echo "site: $OUT/site/html"
fi
