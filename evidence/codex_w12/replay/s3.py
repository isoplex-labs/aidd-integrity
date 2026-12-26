"""Consume the actual ranked 24. Keep secondary matched inputs and any extra attempts separate."""

import json, os, subprocess as sp, sys, datetime, time
from pathlib import Path as P
from hashlib import sha256


def log(*args):
    print(datetime.datetime.now(datetime.timezone.utc).isoformat(), *args, flush=True)


def main(st, job):
    source = "B" if job == "A_common" else st
    s2 = P("out") / f"w12_s2_{source}.json"
    original = json.loads(s2.read_text())["next_ids"]
    assert len(set(original)) == len(original) == 24
    if st == "C":
        assert original == json.loads(P("out/w12_s2_B.json").read_text())["next_ids"]
    keys = original[:]
    attempts = []
    final = {}
    for cycle in range(4):
        groups = [[k] for k in keys] if st == "B" else [keys]
        for ks in groups:
            start = time.monotonic()
            log("start", job, cycle, ks)
            with open(f"logs/fold_{job}_{cycle}_{ks[0]}.log", "wb") as fh:
                sp.run(
                    [os.environ["BOL"], "-u", "src/fold.py", st, job, str(cycle), *ks],
                    check=True,
                    stdout=fh,
                    stderr=sp.STDOUT,
                )
            log("complete", job, cycle, ks, round(time.monotonic() - start, 2))
        sp.run([os.environ["CHEM"], "-u", "src/inspect_fold.py", job, st, str(cycle), *keys], check=True)
        for k in keys:
            v = json.loads((P("work/s3") / job / f"round{cycle}/traces" / k / "audit.json").read_text())
            attempts.append(v)
            final[k] = v
        keys = [k for k in original if not final[k]["eligible"]]
        if len(keys) <= 12:
            break
    order = sorted(original, key=lambda k: (not final[k]["eligible"], -final[k]["score"], k))
    assert all(final[k]["eligible"] for k in order[:12])
    summary = dict(
        stack=st,
        job=job,
        S2=source,
        s2_sha256=sha256(s2.read_bytes()).hexdigest(),
        input_ids=original,
        attempts=attempts,
        rank_order=order,
        next_ids=order[:12],
        chosen_cycle={k: final[k]["cycle"] for k in order},
    )
    P(f"out/w12_s3_{job}.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
    log("finished", job, "eligible", 24 - len(keys), "n extra", len(attempts) - 24)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
