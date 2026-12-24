#!/usr/bin/env python3
"""Per-case evidence for setaside_wire_removals_glmm_16dec.json.

For every set-aside entry named in the removals file, read the case in two runs of the same comparison (same R oracle, same inputs, same tolerance):
the run behind the published record and the rerun of 16 Dec 2026 (default arithmetic on macOS arm64), and write one row per entry.
usage: make_evidence.py <planning/w5/julia-l2-build-16dec/lanes> <merged set-aside wire json> <removals json> <out.tsv>
The merged wire is the pinned wire plus every additions file (as docs-port/gen.jl builds it) before the removals of this file are applied.
"""
import json, sys, hashlib, os
lanes, wiref, remf, out = sys.argv[1:5]
RES = {  # record id -> (lane folder, results file, key prefix)
    'glmm_fits_fresh': ('fits', 'results-jl-fits.json', ''),
    'glmm_fresh': ('mh', 'results-jl-mh-methods.json', ''),
    'glmm_methods_fresh': ('mh', 'results-jl-mh-methods.json', ''),
    'print_fresh': ('mh', 'results-jl-mh-methods.json', ''),
    'methods_predict_fresh': ('mh', 'results-jl-mh-methods.json', ''),
    'vcov_mat_coercion_fresh': ('listcoerc', 'results-jl-w2-listrma-coercion-thin.json', 'vcov_mat::'),
    'as_data_frame_list_confint_coercion_fresh': ('listcoerc', 'results-jl-w2-listrma-coercion-thin.json', 'as_data_frame_list_confint::'),
}
wire = json.load(open(wiref)); rem = json.load(open(remf))['removals']
cache = {}
def res(lane, f, which):
    k = (lane, f, which)
    if k not in cache:
        p = os.path.join(lanes, lane, 'prev', f) if which == 'old' else os.path.join(lanes, lane, f)
        cache[k] = (json.load(open(p))['cases'], hashlib.sha256(open(p, 'rb').read()).hexdigest())
    return cache[k]
def first_issue(c):
    iss = c.get('issues') or []
    return (iss[0] if iss else (c.get('julia_error') or '')).replace('\t', ' ').replace('\n', ' ')[:240]
rows = []; bad = []
for name, r in sorted(rem.items()):
    for rid, cs in r['cases'].items():
        lane, f, pre = RES[rid]
        for c in cs:
            ent = [x for x in wire[name]['cases'][rid] if x['case'].strip() == c]
            assert len(ent) == 1, (name, rid, c)
            old, _ = res(lane, f, 'old'); new, _ = res(lane, f, 'new')
            o, n = old[pre + c], new[pre + c]
            if o['pass'] or not n['pass']: bad.append((name, rid, c, o['pass'], n['pass']))
            rows.append([name, rid, c, ent[0]['rule'], 'fail', first_issue(o), 'match', str(n.get('maxrel_ok', n.get('max_rel_gap', ''))), str(n.get('num_compared', '')), f'{lane}/{f}'])
assert not bad, bad
with open(out, 'w') as fh:
    fh.write('# Cases whose set-aside entry is retired because the case matches R in the rerun of 16 Dec 2026. old = run behind the published record (lanes/<lane>/prev/<file>), new = rerun (lanes/<lane>/<file>); same oracle and tolerance.\n')
    for lane, f in sorted(set((v[0], v[1]) for v in RES.values())):
        fh.write(f'# sha256 {lane}/prev/{f} {res(lane, f, "old")[1]}\n# sha256 {lane}/{f} {res(lane, f, "new")[1]}\n')
    fh.write('name\trecord\tcase\told_rule\told_result\told_first_difference\tnew_result\tnew_max_rel_gap\tnew_numbers_compared\tresults_file\n')
    for r in rows: fh.write('\t'.join(r) + '\n')
print(len(rows), 'rows')
