# SPDX-License-Identifier: GPL-2.0-only
"""Write expected.json for test/port/runtests_nlminb_drmnf.jl.

The expected values come from the Stage 2 Python translation of DRMNF (gay_drmnf.py, bitwise equal to the
compiled drmnf_ of R 4.6.0 at every reverse-communication step) and are then checked, case by case,
against real R nlminb() run on arm64 with the reference BLAS. A case whose R result differs stops the
script, so every case in the file carries the flag "R-checked".

Usage (the Stage 2 folder holds gay_drmnf.py, cases.py and refblas/):
    OPENBLAS_NUM_THREADS=1 python3 make_expected.py /path/to/nlminb-stage2 [--no-r]

Layout of expected.json: {"meta": {...}, "fields": [...], "cases": [[...], ...]}; every float is stored as
its 8 bytes (little endian), base64 encoded, so nothing depends on decimal parsing.
"""
import base64, json, os, subprocess, sys, warnings
import numpy as np

S2 = os.path.abspath(sys.argv[1])
sys.path.insert(0, S2)
import cases as CS          # noqa: E402
import gay_drmnf as G       # noqa: E402

RHOME = "/Library/Frameworks/R.framework/Resources"
HERE = os.path.dirname(os.path.abspath(__file__))
warnings.simplefilter("ignore")


def b64(a):
    return base64.b64encode(np.asarray(a, dtype="<f8").tobytes()).decode("ascii")


def msg(m):
    return " | ".join(m) if isinstance(m, list) else m


def run_r(cs, tmp):
    blob, lines = CS.pack(cs)
    dp, mp, sp = [os.path.join(tmp, f) for f in ("data.bin", "manifest.txt", "runner.R")]
    open(dp, "wb").write(blob); open(mp, "w").write("\n".join(lines) + "\n")
    open(sp, "w").write(CS.R_RUNNER % CS.RFAM)
    env = dict(os.environ, DYLD_LIBRARY_PATH=os.path.join(S2, "refblas"), R_HOME=RHOME)
    out = subprocess.run([RHOME + "/bin/exec/R", "--vanilla", "--slave", "-f", sp, "--args", dp, str(len(blob) // 8), mp],
                         capture_output=True, text=True, env=env)
    if out.returncode != 0:
        raise SystemExit("R failed: " + out.stderr[-2000:])
    res, blas = {}, ""
    for ln in out.stdout.splitlines():
        t = ln.split("\t")
        if t[0] == "BLAS":
            blas = t[1]; continue
        if len(t) < 10:
            continue
        fl = lambda h: float(h) if h.lstrip("-").lower() in ("inf", "nan") else float.fromhex(h)
        res[t[0]] = dict(par=[fl(h) for h in t[1].split(",")], objective=fl(t[2]), convergence=int(t[3]),
                         iterations=int(t[4]), function=int(t[5]), gradient=int(t[6]), message=t[7],
                         nan_warnings=int(t[8]), objective_calls=int(t[9]))
    return res, blas


def bits(a):
    return np.asarray(a, dtype=np.float64).view(np.int64).tolist()


def main():
    use_r = "--no-r" not in sys.argv
    sets = [("", CS.build_cases()), ("a_", CS.fuzz_cases(300, 20261201)), ("b_", CS.fuzz_cases(2000, 7))]
    rows, blas, nr = [], "", 0
    tmp = os.path.join(HERE, "_tmp"); os.makedirs(tmp, exist_ok=True)
    for prefix, cs in sets:
        rres = {}
        if use_r:
            rres, blas = run_r(cs, tmp)
            if "libRblas.0" not in blas:
                raise SystemExit("R did not load the reference BLAS: " + blas)
        for c in cs:
            f = CS.mk(c["fam"], c["n"], c["params"])
            m = G.nlminb(c["start"], f, scale=c["scale"], control=c["control"])
            if use_r:
                r = rres[c["name"]]
                same = (bits(m["par"]) == bits(r["par"]) and bits([m["objective"]]) == bits([r["objective"]])
                        and m["convergence"] == r["convergence"] and m["iterations"] == r["iterations"]
                        and m["evaluations"]["function"] == r["function"] and m["evaluations"]["gradient"] == r["gradient"]
                        and msg(m["message"]) == r["message"] and m["nan_warnings"] == r["nan_warnings"]
                        and m["objective_calls"] == r["objective_calls"])
                if not same:
                    raise SystemExit("R differs from the translation in case " + c["name"])
                nr += 1
            cn = list(c["control"].keys())
            rows.append([prefix + c["name"], c["fam"], int(c["n"]), cn,
                         b64(np.concatenate([c["start"], c["scale"], [c["control"][k] for k in cn], c["params"]])),
                         b64(m["par"]), b64([m["objective"]]), int(m["convergence"]), int(m["iterations"]),
                         int(m["evaluations"]["function"]), int(m["evaluations"]["gradient"]), msg(m["message"]),
                         int(m["nan_warnings"]), int(m["objective_calls"])])
    for f in os.listdir(tmp):
        os.remove(os.path.join(tmp, f))
    os.rmdir(tmp)
    meta = dict(source="Stage 2 Python translation of DRMNF (gay_drmnf.py)",
                r_checked=nr, r_blas=os.path.basename(blas) if blas else "not run",
                r_version="R 4.6.0, arm64 macOS", sets="44 named cases (seed 20261130), 300 random objectives (seed 20261201), "
                "2000 random objectives (seed 7)", inputs="start(n), scale(n), control values, family parameters")
    fields = ["name", "family", "n", "control_names", "inputs_b64", "par_b64", "objective_b64", "convergence",
              "iterations", "function_evals", "gradient_evals", "message", "nan_warnings", "objective_calls"]
    with open(os.path.join(HERE, "expected.json"), "w") as fh:
        fh.write('{"meta": ' + json.dumps(meta) + ',\n "fields": ' + json.dumps(fields) + ',\n "cases": [\n')
        fh.write(",\n".join(json.dumps(r, separators=(",", ":")) for r in rows))
        fh.write("\n]}\n")
    print("cases:", len(rows), "checked against R:", nr, "BLAS:", blas)


if __name__ == "__main__":
    main()
