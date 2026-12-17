#!/usr/bin/env python3
"""Per-case evidence for setaside_wire_removals_jg2_17dec.json (lane jl-jg2-16dec, 17 Dec 2026).

For every set-aside entry named in the removals file, read the case in two runs of the same comparison (same R oracle, same inputs, same tolerance):
the run behind the published record (lanes/<lane>/prev/<file>) and the rerun on the merged tree (lanes/<lane>/<file>); write one row per entry.
usage: make_evidence.py <planning/w5/julia-jg2-16dec/lanes> <pinned setaside_wire.json> <removals json> <out.tsv>
"""
import json, sys, hashlib, os
lanes, wiref, remf, out = sys.argv[1:5]
RES = {'coef_fresh': ('predconf', 'results-jl-predict-confint-allclasses.json')}
wire = json.load(open(wiref)); rem = json.load(open(remf))['removals']
cache = {}
def res(lane, f, which):
    k = (lane, f, which)
    if k not in cache:
        p = os.path.join(lanes, lane, 'prev', f) if which == 'old' else os.path.join(lanes, lane, f)
        cache[k] = ({v.get('rcase', kk): v for kk, v in json.load(open(p))['cases'].items()}, hashlib.sha256(open(p, 'rb').read()).hexdigest())
    return cache[k]
def first_issue(c):
    iss = c.get('issues') or []
    return (iss[0] if iss else (c.get('julia_error') or '')).replace('\t', ' ').replace('\n', ' ')[:240]
rows = []; bad = []
for name, r in sorted(rem.items()):
    for rid, cs in r['cases'].items():
        lane, f = RES[rid]
        for c in cs:
            ent = [x for x in wire[name]['cases'][rid] if x['case'].strip() == c]
            assert len(ent) == 1, (name, rid, c)
            o = res(lane, f, 'old')[0][c]; n = res(lane, f, 'new')[0][c]
            if o['pass'] or not n['pass']: bad.append((name, rid, c, o['pass'], n['pass']))
            rows.append([name, rid, c, ent[0]['rule'], 'fail', first_issue(o), 'match', str(n.get('max_rel_gap', '')), f'{lane}/{f}'])
assert not bad, bad
with open(out, 'w') as fh:
    fh.write('# Cases whose set-aside entry is retired because the case matches R in the rerun of 17 Dec 2026. old = run behind the published record (lanes/<lane>/prev/<file>), new = rerun (lanes/<lane>/<file>); same oracle and tolerance.\n')
    for lane, f in sorted(set(RES.values())):
        fh.write(f'# sha256 {lane}/prev/{f} {res(lane, f, "old")[1]}\n# sha256 {lane}/{f} {res(lane, f, "new")[1]}\n')
    fh.write('name\trecord\tcase\told_rule\told_result\told_first_difference\tnew_result\tnew_max_rel_gap\tresults_file\n')
    for r in rows: fh.write('\t'.join(r) + '\n')
print(len(rows), 'rows')
