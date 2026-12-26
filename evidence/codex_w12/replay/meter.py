"""Measure a whole job, including worker startup and the optional dedicated MPS daemon."""

import os, json, subprocess as sp, sys, time, threading, datetime
from pathlib import Path
import pynvml as nv


def main():
    tag = sys.argv[1]
    mps = sys.argv[2] == "mps"
    assert sys.argv[2] in ("serial", "mps")
    slot = os.environ["CUDA_VISIBLE_DEVICES"]
    assert slot.isdecimal() and os.environ.get("CUDA_DEVICE_ORDER") == "PCI_BUS_ID"
    nv.nvmlInit()
    handle = nv.nvmlDeviceGetHandleByIndex(int(slot))

    def joules_milli():
        return int(nv.nvmlDeviceGetTotalEnergyConsumption(handle))

    def pids():
        return [p.pid for p in nv.nvmlDeviceGetComputeRunningProcesses(handle)]

    def mpsctl(s):
        return sp.check_output(["nvidia-cuda-mps-control"], input=s + "\n", text=True).strip()

    assert not pids(), pids()
    dest = Path("out/meters")
    dest.mkdir(parents=True, exist_ok=True)
    out = dest / (tag + ".json")
    assert not out.exists()
    states = []
    stats = []
    errors = []
    end = threading.Event()

    def sample():
        while not end.is_set():
            try:
                states.append(
                    [
                        time.monotonic() - start,
                        joules_milli(),
                        int(nv.nvmlDeviceGetPowerUsage(handle)),
                        int(nv.nvmlDeviceGetMemoryInfo(handle).used // 1048576),
                        len(pids()),
                    ]
                )
                if mps and (not stats or states[-1][0] - stats[-1][0] > 0.3):
                    reply = mpsctl("get_server_list")
                    clients = [
                        mpsctl("get_client_list " + s).split() for s in reply.split() if s.isdecimal()
                    ]
                    stats.append([states[-1][0], len(clients), sum(map(len, clients))])
            except Exception as e:
                errors.append(type(e).__name__)
            end.wait(0.1)

    tm = datetime.datetime.now(datetime.timezone.utc).isoformat()
    start = time.monotonic()
    before = joules_milli()
    if mps:
        sp.run(["nvidia-cuda-mps-control", "-d"], check=True)
    meter = threading.Thread(target=sample, daemon=True)
    meter.start()
    try:
        ret = sp.call(sys.argv[3:])
    finally:
        end.set()
        meter.join()
        if mps:
            mpsctl("quit")
    after = joules_milli()
    elapsed = time.monotonic() - start
    v = dict(
        tag=tag,
        started=tm,
        exit=ret,
        elapsed_s=elapsed,
        energy_Wh=(after - before) / 3600000,
        initial_mJ=before,
        final_mJ=after,
        mean_W=(after - before) / 1000 / elapsed,
        peak_W=max(x[2] for x in states) / 1000,
        peak_memory_MiB=max(x[3] for x in states),
        max_compute_processes=max(x[4] for x in states),
        samples=len(states),
        poll_errors=errors,
        mps=mps,
        max_mps_clients=max([s[2] for s in stats] or [0]),
        device=nv.nvmlDeviceGetName(handle),
        driver=nv.nvmlSystemGetDriverVersion(),
    )
    print(v, flush=True)
    import gzip

    with gzip.open(dest / (tag + ".json.gz"), "wt") as f:
        json.dump(
            dict(
                cols=["t_s", "total_mJ", "power_mW", "memory_MiB", "n_processes"],
                polls=states,
                mps_t_servers_clients=stats,
            ),
            f,
            separators=(",", ":"),
        )
    out.write_text(json.dumps(v, indent=2))
    assert before < after
    nv.nvmlShutdown()
    sys.exit(ret)


if __name__ == "__main__":
    main()
