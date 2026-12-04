# merges the parts written by make_selmodel_cg_brent.R into selmodel_cg_brent.json (noise already in that file is kept)
import json, glob, os
o = json.load(open("part_cases.json"))
old = json.load(open("selmodel_cg_brent.json")) if os.path.exists("selmodel_cg_brent.json") else {"noise": {}}
o["noise"] = dict(old.get("noise", {}))
for f in sorted(glob.glob("part_noise_*.json")):
    o["noise"].update(json.load(open(f))["noise"])
json.dump(o, open("selmodel_cg_brent.json", "w"))
