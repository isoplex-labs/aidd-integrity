"""Unscored controls. Replay B's first key, and move a common late-folder item to position zero in A and C."""

import os, sys, json, subprocess as sp
from pathlib import Path as P
import numpy as np


def read(p):
    return json.loads(P(p).read_bytes())


def root(job, k):
    return P("work/s3") / job / "round0/traces" / k


def comparison(a, b, i, j):
    x = read(a / "trace.json")
    y = read(b / "trace.json")
    assert x["id"] == y["id"] and x["yaml_sha256"] == y["yaml_sha256"] and x["stack"] == y["stack"]
    assert x["cycle"] == y["cycle"] == 0
    out = dict(id=x["id"], source=i, second=j, input_sha256=x["yaml_sha256"])
    for h in ("structure", "affinity"):
        v, w = x[h], y[h]
        delta = dict(
            positions=[v["position"], w["position"]],
            same_gpu_rng=v["rng_before"] == w["rng_before"],
            same_cpu_rng=v["cpu_before"] == w["cpu_before"],
            first=v["draw_sha256"],
            second=w["draw_sha256"],
            identical_draws=v["draw_sha256"] == w["draw_sha256"],
        )
        p = np.load(a / (h + ".npy"))
        q = np.load(b / (h + ".npy"))
        u, vv = p[v["selected"], v["ligand_indices"]], q[w["selected"], w["ligand_indices"]]
        delta["selected_indices"] = [v["selected"], w["selected"]]
        delta["selected_ligand_coordinate_max_abs_A"] = float(abs(u - vv).max())
        if v.get("source_indices") == w.get("source_indices"):
            delta["max_abs_all_A"] = float(abs(p - q).max())
        out[h] = delta
    mode = "native" if x["stack"] == "A" else "locked"
    out.update(mode=mode, probabilities=[x[mode]["probability"], y[mode]["probability"]])
    return out


def main(s):
    A = read("out/w12_s3_A_common.json")
    C = read("out/w12_s3_C.json")

    def pos(d):
        return {r["id"]: r["structure"]["position"] for r in d["attempts"] if not r["cycle"]}

    a, c = pos(A), pos(C)
    assert a.keys() == c.keys()
    selected = max(sorted(a), key=lambda k: min(a[k], c[k]))
    source = "A_common" if s == "A" else s
    k = C["input_ids"][0] if s == "B" else selected
    repeat = s + "_repeat"
    log = P("logs/repeat_" + s + ".log")
    with log.open("wb") as f:
        sp.run(
            [os.environ["BOL"], "-u", "src/fold.py", s, repeat, "0", k],
            stdout=f,
            stderr=sp.STDOUT,
            check=True,
        )
    sp.run([os.environ["CHEM"], "-u", "src/inspect_fold.py", repeat, s, "0", k], check=True)
    v = comparison(root(source, k), root(repeat, k), source, repeat)
    print(
        v["id"], v["structure"]["identical_draws"], v["affinity"]["identical_draws"], v["probabilities"]
    )
    out = dict(stack=s, comparison=v, audit=read(root(repeat, k) / "audit.json"))
    if (
        s == "B"
        and (P("work/early/B/round0/traces") / k / "trace.json").exists()
        and (P("work/seed_control/B/round0/traces") / k / "trace.json").exists()
    ):
        out["pilot_seed_only"] = comparison(
            P("work/early/B/round0/traces") / k,
            P("work/seed_control/B/round0/traces") / k,
            "pilot_1",
            "pilot_2",
        )
    P("out/w12_repeat_" + s + ".json").write_text(json.dumps(out, allow_nan=False, indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
