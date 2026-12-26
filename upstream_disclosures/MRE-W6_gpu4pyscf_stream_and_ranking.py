#!/usr/bin/env python3
"""Embargoed. Frozen public conformers, DF-RKS streams, repeatability and ranking.

Run fixtures with RDKit, cpu and gpu with PySCF, then merge with NumPy.
Use one visible device. No network access. All jobs read the same fixture file.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import sys
import time
from importlib.metadata import version
from pathlib import Path

import numpy as np

EH = 627.5094740631
BOHR = 0.529177210903
AUX = "def2-universal-jkfit"
# CIDs identify parents, not individual protonation, stereochemical or tautomer choices.
PANEL = [
    ("Fluorouracil", 3385, "O=c1[nH]c(=O)c(F)c[nH]1", "O=c1[nH]c(O)c(F)cn1"),
    ("Aspirin", 2244, "CC(=O)Oc1ccccc1C(=O)O", None),
    ("Cyclophosphamide", 2907, "C1CN[P@](=O)(OC1)N(CCCl)CCCl", None),
    ("Valproate", 3121, "CCCC(CCC)C(=O)[O-]", None),
    ("Propylthiouracil", 657298, "O=c1[nH]c(=S)[nH]c(CCC)c1", "O=c1nc(S)[nH]c(CCC)c1"),
    ("Metronidazole", 4173, "Cc1ncc([N+](=O)[O-])n1CCO", None),
    ("Guaifenesin", 3516, "COc1ccccc1OC[C@H](O)CO", None),
    ("Gabapentin", 3446, "[NH3+]CC1(CC(=O)[O-])CCCCC1", None),
    ("Ibuprofen", 3672, "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1", None),
    ("Brompheniramine", 6834, "C[NH+](C)CC[C@H](c1ccc(Br)cc1)c1ccccn1", None),
]
SUBSET = ("Fluorouracil", "Aspirin", "Valproate")
METHODS = {"B3LYP": "6-31g*", "wb97x-d": "def2-svp"}


def write(path, obj):
    dest = Path(path)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    tmp.replace(dest)


def read(path):
    return json.loads(Path(path).read_text())


def fixtures():
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize

    def generate(smi, seed):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        p = AllChem.ETKDGv3()
        p.randomSeed = seed
        p.numThreads = 1
        ids = list(AllChem.EmbedMultipleConfs(m, numConfs=32, params=p))
        energies = AllChem.MMFFOptimizeMoleculeConfs(
            m, numThreads=1, maxIters=2000, mmffVariant="MMFF94s"
        )
        good = sorted((e, i) for i, (status, e) in zip(ids, energies) if status == 0)
        assert good and not any(
            s == "?" for _, s in Chem.FindMolChiralCenters(m, useLegacyImplementation=False)
        )
        return m, good

    def record(smi, m, item):
        e, idx = item
        xyz = m.GetConformer(idx).GetPositions()
        nums = [a.GetAtomicNum() for a in m.GetAtoms()]
        q = Chem.GetFormalCharge(m)
        assert (sum(nums) - q) % 2 == 0
        md = hashlib.sha256(np.asarray(nums, "<i4").tobytes() + xyz.astype("<f8").tobytes())
        return dict(
            smiles=smi,
            formula=rdMolDescriptors.CalcMolFormula(m),
            stereocenters=Chem.FindMolChiralCenters(m, useLegacyImplementation=False),
            charge=q,
            spin_2S=0,
            n_atoms=len(nums),
            Z=nums,
            xyz_A=xyz.tolist(),
            sha256=md.hexdigest(),
            MMFF94s_kcal_mol=e,
            conformer_id=idx,
        )

    pairs = []
    for j, (name, cid, a, b) in enumerate(PANEL):
        seed = 61500 + 2 * j
        m, good = generate(a, seed)
        ref = record(a, m, good[0])
        if b:
            te = rdMolStandardize.TautomerEnumerator()
            assert Chem.MolToSmiles(te.Canonicalize(Chem.MolFromSmiles(a))) == Chem.MolToSmiles(
                te.Canonicalize(Chem.MolFromSmiles(b))
            )
            m2, good2 = generate(b, seed + 1)
            other = record(b, m2, good2[0])
            rms = None
        else:
            heavy = Chem.RemoveHs(m)
            for item in good[1:]:
                rms = rdMolAlign.GetBestRMS(Chem.Mol(heavy), heavy, item[1], good[0][1])
                if rms >= 0.2 and item[0] - good[0][0] >= 0.05:
                    other = record(a, m, item)
                    break
            else:
                raise ValueError("No distinct conformer for " + name)
        assert ref["formula"] == other["formula"] and ref["charge"] == other["charge"]
        print(name, ref["formula"], ref["stereocenters"], rms, flush=True)
        pairs.append(
            dict(
                name=name,
                parent_CID=cid,
                seed=seed,
                kind="tautomer" if b else "conformer",
                heavy_RMSD_A=rms,
                A=ref,
                B=other,
            )
        )
    return dict(rdkit=version("rdkit"), pairs=pairs)


def dispersion(z, xyz):
    """Chai–Head-Gordon atom pair term, a=6. C6 in J nm^6/mol, R0 in angstrom."""
    params = {1: (0.14, 1.001), 6: (1.75, 1.452), 7: (1.23, 1.397), 8: (0.70, 1.342), 9: (0.75, 1.287)}
    c, radii = np.array([params[i] for i in z]).T
    i, j = np.triu_indices(len(z), k=1)
    dr = xyz[i] - xyz[j]
    r = np.linalg.norm(dr, axis=1)
    ratio = 6.0 * ((radii[i] + radii[j]) / r) ** 12
    terms = -np.sqrt(c[i] * c[j]) * (10 / r) ** 6 / (4184 * EH) / (1 + ratio)
    deriv = terms * (-6.0 + 12.0 * ratio / (1 + ratio)) / r
    g = np.zeros_like(xyz)
    np.add.at(g, i, (deriv / r)[:, None] * dr)
    np.add.at(g, j, -(deriv / r)[:, None] * dr)
    return float(terms.sum()), g * BOHR


def check_dispersion(f):
    z, xyz = f["Z"], np.array(f["xyz_A"])
    e, g = dispersion(z, xyz)
    fd = np.empty_like(g)
    h = 1e-5
    for idx in np.ndindex(g.shape):
        d = np.zeros_like(xyz)
        d[idx] = h
        fd[idx] = (dispersion(z, xyz + d)[0] - dispersion(z, xyz - d)[0]) * BOHR / (2 * h)
    err = float(np.max(np.abs(fd - g)))
    assert err < 1e-10
    return dict(energy_Eh=e, gradient_FD_max_Eh_bohr=err, step_A=h)


def single(f, xc, grid, fit, mode, grad, partial=None):
    """Fresh molecule and solver. Time SCF and gradient separately."""
    from contextlib import nullcontext

    from pyscf import dft, gto

    gpu = mode != "cpu"
    if gpu:
        import cupy as cp
        from gpu4pyscf.dft import rks

        cp.cuda.runtime.deviceSynchronize()
        stream = (
            cp.cuda.Stream.null
            if mode in ("default", "gradient", "gradient_first", "gradient_first_blocked")
            else cp.cuda.Stream(non_blocking=True)
        )
    else:
        stream = nullcontext()
    mol = gto.M(
        atom=list(zip(f["Z"], f["xyz_A"])),
        basis=METHODS[xc],
        unit="Angstrom",
        charge=f["charge"],
        spin=0,
        max_memory=12000,
        verbose=0,
    )
    edisp, gdisp = (0.0, 0.0)
    if xc == "wb97x-d":
        edisp, gdisp = dispersion(f["Z"], np.array(f["xyz_A"]))
    row = dict(
        geometry=f["sha256"],
        xc=xc,
        basis=METHODS[xc],
        grid=grid,
        df=fit,
        stream=mode,
        nao=mol.nao,
        exception=None,
        converged=False,
    )
    with stream:
        mf = rks.RKS(mol) if gpu else dft.RKS(mol)
        # The short wB97X-D spelling raises NotImplementedError in parse_dft.
        # XC 471 supplies the electronic functional, add the CHG term once.
        mf.xc = "HYB_GGA_XC_WB97X_D" if xc == "wb97x-d" else xc
        if fit:
            mf = mf.density_fit(auxbasis=AUX)
        mf.grids.level = grid
        if grid == 4:
            mf.conv_tol = 1e-10
        mf.chkfile = None
        if gpu and mode in (
            "default",
            "sync",
            "gradient",
            "gradient_first",
            "gradient_first_blocked",
            "blocking_launch",
        ):
            cp.cuda.runtime.deviceSynchronize()
        t = time.perf_counter_ns()
        energy = mf.kernel()
        # The unsynchronized variant stays in its own stream across the two calls.
        if gpu and mode in (
            "default",
            "sync",
            "gradient",
            "gradient_first",
            "gradient_first_blocked",
            "blocking_launch",
        ):
            stream.synchronize()
            cp.cuda.runtime.deviceSynchronize()
        dt = (time.perf_counter_ns() - t) * 1e-9
        if partial is not None:
            partial.update(converged=bool(mf.converged), cycles=int(mf.cycles), SCF_s=dt)
            # Keep a returned host scalar even if a later gradient call fails.
            if isinstance(energy, (float, np.floating)) and math.isfinite(float(energy)):
                partial.update(SCF_Eh=float(energy), dispersion_Eh=edisp, total_Eh=float(energy) + edisp)
        if grad and mf.converged:
            t = time.perf_counter_ns()
            if mode in ("gradient_first", "gradient_first_blocked"):
                # First derivative on this converged state. No preceding gradient call.
                derivative_stream = cp.cuda.Stream(non_blocking=True)
                with derivative_stream:
                    g = mf.nuc_grad_method().kernel()
                    derivative_stream.synchronize()
            else:
                g = mf.nuc_grad_method().kernel()
            if gpu:
                stream.synchronize()
                cp.cuda.runtime.deviceSynchronize()
            tg = (time.perf_counter_ns() - t) * 1e-9
            g = np.asarray(cp.asnumpy(g) if gpu else g)
            if not np.isfinite(g).all():
                raise FloatingPointError("nonfinite gradient")
            row.update(grad_s=tg, grad_dtype=str(g.dtype), gradient_Eh_bohr=(g + gdisp).tolist())
            if mode == "gradient":
                # Reuse the converged default-stream solution. A fresh Gradients
                # object for every evaluation. Synchronize both sides of the call.
                tests = []
                for stream_label in ("nonblocking", "default_after"):
                    s = (
                        cp.cuda.Stream(non_blocking=True)
                        if stream_label == "nonblocking"
                        else cp.cuda.Stream.null
                    )
                    obs = dict(stream=stream_label, exception=None)
                    try:
                        cp.cuda.runtime.deviceSynchronize()
                        with s:
                            val = mf.nuc_grad_method().kernel()
                            s.synchronize()
                        cp.cuda.runtime.deviceSynchronize()
                        val = cp.asnumpy(val)
                        obs.update(finite=bool(np.isfinite(val).all()))
                        if obs["finite"]:
                            obs.update(
                                gradient_Eh_bohr=(val + gdisp).tolist(),
                                max_delta_vs_default_Eh_bohr=float(np.abs(val - g).max()),
                            )
                    except Exception as exc:
                        obs.update(exception=type(exc).__name__)
                    tests.append(obs)
                row["gradient_replay"] = tests
        if gpu:
            cp.cuda.runtime.deviceSynchronize()
        if not math.isfinite(float(energy)):
            raise FloatingPointError("nonfinite energy")
        row.update(
            converged=bool(mf.converged),
            conv_tol=mf.conv_tol,
            cycles=int(mf.cycles),
            grid_size=int(mf.grids.coords.shape[0]),
            SCF_s=dt,
            SCF_Eh=float(energy),
            dispersion_Eh=edisp,
            total_Eh=float(energy) + edisp,
            MO_dtype=str(mf.mo_coeff.dtype),
        )
        if "dispersion" in mf.scf_summary:
            raise ValueError("Unexpected automatic dispersion")
    return row


def run(folder, job, restrict=None):
    import pyscf
    from pyscf.dft import libxc

    gpu = job.startswith("gpu")
    base = read(folder / "qgeom.json")
    meta = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        pyscf=pyscf.__version__,
        libxc=libxc.__version__,
        omp_threads=pyscf.lib.num_threads(),
        openblas_num_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
        xc_ids={k: int(libxc.parse_xc(k)[1][0][0]) for k in METHODS},
        launch_blocking=os.getenv("CUDA_LAUNCH_BLOCKING", "0"),
    )
    if gpu:
        import cupy as cp
        import gpu4pyscf

        assert cp.cuda.runtime.getDeviceCount() == 1
        meta.update(
            gpu4pyscf=gpu4pyscf.__version__,
            cupy=cp.__version__,
            gpu4pyscf_libxc=version("gpu4pyscf-libxc-cuda12x"),
            device=cp.cuda.runtime.getDeviceProperties(cp.cuda.runtime.getDevice())["name"].decode(),
            cuda_runtime=cp.cuda.runtime.runtimeGetVersion(),
            cuda_driver=cp.cuda.runtime.driverGetVersion(),
        )
    print(job, meta, flush=True)
    out = folder / job
    out.mkdir(exist_ok=True)
    if job == "cpu_serial_repeat":
        assert meta["omp_threads"] == 1
    if not (out / "config.json").exists():
        write(out / "config.json", meta)

    def measure(xc, p, side, level, fit, mode, grad, rep, tag="warm"):
        label = f"{tag}_{xc}_{p['name']}_{side}_{level}_{int(fit)}_{mode}_{rep}"
        dest = out / (label + ".json")
        if dest.exists() and tag != "first":
            return
        try:
            r = single(p[side], xc, level, fit, mode, grad)
        except Exception as exc:
            # Do not serialize file paths or tracebacks. Retain the exception class and stage.
            import traceback

            frame = traceback.extract_tb(exc.__traceback__)[-1]
            r = dict(
                geometry=p[side]["sha256"],
                xc=xc,
                basis=METHODS[xc],
                grid=level,
                df=fit,
                stream=mode,
                exception=type(exc).__name__,
                source=Path(frame.filename).name,
                function=frame.name,
                converged=False,
            )
            traceback.print_exc()
        r.update(name=p["name"], side=side, repetition=rep, phase=tag)
        if tag == "first":
            # Keep the first call separate across restarts.
            dest = out / (label + "_" + str(time.time_ns()) + ".json")
        write(dest, r)
        print(label, r["converged"], r.get("total_Eh"), r.get("SCF_s"), r.get("grad_s"), flush=True)
        if r["exception"] and mode in ("cpu", "default"):
            raise RuntimeError("Failed " + label)

    pairs = base["pairs"]
    for xc in METHODS:
        eligible = [p for p in pairs if xc == "B3LYP" or p["name"] in SUBSET]
        if job.endswith("repeat"):
            if xc != "B3LYP":
                continue
            eligible = eligible[:4]
        if restrict:
            eligible = [p for p in eligible if p["name"] in restrict]
        if not eligible:
            continue
        normal = "default" if gpu else "cpu"
        mode = normal
        # A process-first observation per method and integral strategy.
        measure(
            xc,
            eligible[0],
            "A",
            4,
            not job.endswith("exact"),
            mode,
            not job.endswith("exact"),
            0,
            "first",
        )
        for p in eligible:
            if job.endswith("repeat"):
                for rep in range(10):
                    measure(xc, p, "A", 4, True, mode, True, rep)
                continue
            for side in ("A", "B"):
                if job in ("cpu", "cpu_exact"):
                    measure(xc, p, side, 4, job == "cpu", mode, job == "cpu", 0)
                elif job in ("gpu", "gpu_exact"):
                    for grid in (4, 3, 2, 1):
                        fit = job == "gpu"
                        measure(xc, p, side, grid, fit, mode, fit and grid == 4, 0)
                else:
                    raise ValueError(job)


def stream_call(folder, mode, xc, name, side, path):
    """One process, one geometry. Persist the Python outcome before interpreter teardown."""
    import cupy as cp

    assert cp.cuda.runtime.getDeviceCount() == 1
    assert (os.getenv("CUDA_LAUNCH_BLOCKING") == "1") == (
        mode in ("blocking_launch", "gradient_first_blocked")
    )
    p = next(p for p in read(folder / "qgeom.json")["pairs"] if p["name"] == name)
    geom = p[side]
    partial = {"converged": None}
    try:
        r = single(geom, xc, 4, True, mode, True, partial)
    except Exception as exc:
        import traceback

        frame = traceback.extract_tb(exc.__traceback__)[-1]
        code = getattr(exc, "status", None)
        r = dict(
            partial,
            source=Path(frame.filename).name,
            function=frame.name,
            exception=type(exc).__name__,
            cuda_status=int(code) if isinstance(code, int) else None,
        )
        if isinstance(exc, FloatingPointError) and str(exc) in ("nonfinite gradient", "nonfinite energy"):
            r.update(exception=None, finite=False, check=str(exc))
            write(path, r)
            return
        write(path, r)
        raise
    write(path, r)


def isolated(folder, modes, source=None, restrict=None, replicate=None):
    """No context from a previous nonblocking call can survive into another trial."""
    import subprocess

    if source is None:
        source = Path(__file__).read_bytes()
    out = folder / ("isolated" if replicate is None else f"confirm_{replicate:02d}")
    out.mkdir(exist_ok=True)
    for xc in METHODS:
        if replicate is not None and xc != "B3LYP":
            continue
        for p in read(folder / "qgeom.json")["pairs"]:
            name = p["name"]
            if xc != "B3LYP" and name not in SUBSET:
                continue
            if restrict and name not in restrict:
                continue
            for side in ("A", "B"):
                for mode in modes:
                    dest = out / f"{xc}_{name}_{side}_{mode}.json"
                    if dest.exists() and "process_exit" in read(dest):
                        continue
                    env = dict(
                        os.environ,
                        CUDA_LAUNCH_BLOCKING="1"
                        if mode in ("blocking_launch", "gradient_first_blocked")
                        else "0",
                    )
                    args = [
                        sys.executable,
                        "-B",
                        "-u",
                        "-",
                        "one",
                        "--folder",
                        str(folder),
                        "--case",
                        mode,
                        xc,
                        name,
                        side,
                        str(dest),
                    ]
                    completed = subprocess.run(
                        args, input=source, env=env, capture_output=True, check=False
                    )
                    row = (
                        read(dest)
                        if dest.exists()
                        else dict(exception=None, converged=None, no_python_result=True)
                    )
                    if completed.returncode and not row.get("exception") and "SCF_Eh" not in row:
                        print(completed.stderr.decode(errors="replace")[-600:], flush=True)
                    row.update(
                        name=name,
                        side=side,
                        stream=mode,
                        xc=xc,
                        basis=METHODS[xc],
                        geometry=p[side]["sha256"],
                        process_exit=completed.returncode,
                        phase="fresh_process",
                        grid=4,
                        df=True,
                    )
                    write(dest, row)
                    print(
                        xc,
                        name,
                        side,
                        mode,
                        completed.returncode,
                        row.get("exception"),
                        row.get("converged"),
                        row.get("total_Eh"),
                        [x.get("max_delta_vs_default_Eh_bohr") for x in row.get("gradient_replay", [])],
                        flush=True,
                    )


def ulp_width(xs):
    """Difference of ordered binary64 bit patterns, with -0 and +0 one value."""

    def key(x):
        signed = int(np.float64(x).view(np.int64))
        return -(2**63) - signed if signed < 0 else signed

    words = [key(x) for x in xs]
    return max(words) - min(words)


def repeat_metrics(rows):
    assert len(rows) == 10 and all(r["converged"] for r in rows)
    assert len({r["geometry"] for r in rows}) == 1
    e = np.array([r["total_Eh"] for r in rows])
    g = np.array([r["gradient_Eh_bohr"] for r in rows])
    widths = np.array([ulp_width(x) for x in g.reshape(len(g), -1).T], dtype=object)
    imax = int(np.argmax(widths))
    return dict(
        n=len(rows),
        energy_distinct_bits=len(set(e.view(np.uint64))),
        gradient_distinct_bit_arrays=len({x.tobytes() for x in g}),
        spread_Eh=float(np.ptp(e)),
        spread_energy_ulp=ulp_width(e),
        max_component_spread_Eh_bohr=float(np.ptp(g, axis=0).max()),
        max_component_spread_ulp=int(max(widths)),
        max_ulp_component_zero_based=[imax // 3, imax % 3],
        value_range_at_max_ulp_Eh_bohr=[float(fn(g[:, imax // 3, imax % 3])) for fn in (np.min, np.max)],
        replicates=rows,
    )


def measurements(folder, job):
    return [read(p) for p in sorted((folder / job).glob("warm*.json"))]


def stream_metrics(row, cpu, default):
    assert row["geometry"] == cpu["geometry"] == default["geometry"]
    r = dict(row)
    if "total_Eh" in row:
        for label, ref in (("cpu", cpu), ("default", default)):
            delta = row["total_Eh"] - ref["total_Eh"]
            r["delta_vs_" + label + "_Eh"] = delta
            r["delta_vs_" + label + "_kcal_mol"] = delta * EH
            r["SCF_delta_vs_" + label + "_Eh"] = row["SCF_Eh"] - ref["SCF_Eh"]
            r["converged_below_1e_9_Eh_vs_" + label] = bool(row["converged"] and abs(delta) < 1e-9)
            if "gradient_Eh_bohr" in row:
                g = np.array(row["gradient_Eh_bohr"])
                r["max_gradient_delta_vs_" + label + "_Eh_bohr"] = float(
                    np.abs(g - np.array(ref["gradient_Eh_bohr"])).max()
                )
    for t in r.get("gradient_replay", []):
        if t.get("finite"):
            t["max_delta_vs_cpu_Eh_bohr"] = float(
                np.abs(np.array(t["gradient_Eh_bohr"]) - np.array(cpu["gradient_Eh_bohr"])).max()
            )
    return r


def stream_summary(records):
    summary = {}
    for key in ("default", "nonblocking", "sync", "blocking_launch", "gradient", "gradient_first"):
        rs = [r[key] for r in records]
        returned = [r for r in rs if "total_Eh" in r]
        converged = [r for r in returned if r["converged"]]
        invalid = [r for r in returned if not r["converged"]]

        def max_abs(rows, field):
            return max((abs(x[field]) for x in rows if field in x), default=None)

        s = dict(
            n=len(rs),
            process_exit_zero=sum(r.get("process_exit") == 0 for r in rs),
            python_exceptions=sum(r.get("exception") is not None for r in rs),
            finite_energy_returned=len(returned),
            finite_gradient_returned=sum("gradient_Eh_bohr" in r for r in rs),
            unconverged=len(invalid),
            converged=len(converged),
            converged_below_1e_9_Eh_vs_cpu=sum(r["converged_below_1e_9_Eh_vs_cpu"] for r in converged),
            converged_below_1e_9_Eh_vs_default=sum(
                r["converged_below_1e_9_Eh_vs_default"] for r in converged
            ),
            max_abs_converged_delta_vs_cpu_Eh=max_abs(converged, "delta_vs_cpu_Eh"),
            max_abs_unconverged_delta_vs_cpu_Eh=max_abs(invalid, "delta_vs_cpu_Eh"),
            max_abs_gradient_vs_cpu_Eh_bohr=max_abs(converged, "max_gradient_delta_vs_cpu_Eh_bohr"),
        )
        if key == "gradient":
            for label in ("nonblocking", "default_after"):
                values = [v for r in rs for v in r.get("gradient_replay", []) if v["stream"] == label]
                s[label] = dict(
                    attempted=len(values),
                    finite=sum(bool(x.get("finite")) for x in values),
                    exceptions=sum(bool(x["exception"]) for x in values),
                    max_delta_Eh_bohr=max_abs(values, "max_delta_vs_default_Eh_bohr"),
                    max_delta_to_cpu_Eh_bohr=max_abs(values, "max_delta_vs_cpu_Eh_bohr"),
                    above_1e_3_Eh_bohr=sum(
                        x.get("max_delta_vs_default_Eh_bohr", 0) > 1e-3 for x in values
                    ),
                )
        summary[key] = s
    return summary


def ranking_row(p, xc, level, df, cpu, exact, gpu):
    assert len(cpu) == len(exact) == len(gpu) == 2
    for group in (cpu, exact, gpu):
        assert [r["geometry"] for r in group] == [p[side]["sha256"] for side in ("A", "B")]
        assert all(r["converged"] for r in group)

    def gap(group):
        return (group[1]["total_Eh"] - group[0]["total_Eh"]) * EH

    def wall(group):
        return sum(r["SCF_s"] for r in group)

    ref = cpu if df else exact
    err = gap(gpu) - gap(cpu)
    return dict(
        name=p["name"],
        parent_CID=p["parent_CID"],
        kind=p["kind"],
        charge=p["A"]["charge"],
        xc=xc,
        basis=METHODS[xc],
        gpu_grid=level,
        gpu_integrals="DF" if df else "exact",
        gpu_conv_tol=gpu[0]["conv_tol"],
        cpu_DF4_A_Eh=cpu[0]["total_Eh"],
        cpu_DF4_B_Eh=cpu[1]["total_Eh"],
        cpu_exact4_A_Eh=exact[0]["total_Eh"],
        cpu_exact4_B_Eh=exact[1]["total_Eh"],
        gpu_A_Eh=gpu[0]["total_Eh"],
        gpu_B_Eh=gpu[1]["total_Eh"],
        cpu_DF4_gap_kcal_mol=gap(cpu),
        cpu_exact4_gap_kcal_mol=gap(exact),
        gpu_gap_kcal_mol=gap(gpu),
        delta_vs_DF4_kcal_mol=err,
        abs_delta_vs_DF4_kcal_mol=abs(err),
        flip_vs_DF4=gap(gpu) * gap(cpu) < 0,
        tie_vs_DF4=gap(gpu) * gap(cpu) == 0,
        delta_vs_same_integrals_kcal_mol=gap(gpu) - gap(ref),
        flip_vs_same_integrals=gap(gpu) * gap(ref) < 0,
        cpu_DF4_pair_s=wall(cpu),
        cpu_exact4_pair_s=wall(exact),
        gpu_pair_s=wall(gpu),
        speedup_vs_cpu_DF4=wall(cpu) / wall(gpu),
        speedup_vs_cpu_same_integrals4=wall(ref) / wall(gpu),
    )


def ranking_summary(rows):
    table = []
    for xc in METHODS:
        for fit in ("DF", "exact"):
            for grid in (4, 3, 2, 1):
                s = [
                    r
                    for r in rows
                    if r["xc"] == xc and r["gpu_integrals"] == fit and r["gpu_grid"] == grid
                ]
                errors = [x["abs_delta_vs_DF4_kcal_mol"] for x in s]
                table.append(
                    dict(
                        xc=xc,
                        integrals=fit,
                        grid=grid,
                        n_pairs=len(s),
                        MAE_vs_cpu_DF4_kcal_mol=float(np.mean(errors)),
                        max_vs_cpu_DF4_kcal_mol=max(errors),
                        worst_pair=s[int(np.argmax(errors))]["name"],
                        flips_vs_cpu_DF4=sum(x["flip_vs_DF4"] for x in s),
                        median_paired_speedup_vs_cpu_DF4=float(
                            np.median([x["speedup_vs_cpu_DF4"] for x in s])
                        ),
                        median_paired_speedup_same_integrals4=float(
                            np.median([x["speedup_vs_cpu_same_integrals4"] for x in s])
                        ),
                        max_same_integrals4_kcal_mol=max(
                            abs(x["delta_vs_same_integrals_kcal_mol"]) for x in s
                        ),
                        flips_same_integrals4=sum(x["flip_vs_same_integrals"] for x in s),
                    )
                )
    return table


def merge(folder):
    fixtures_data = read(folder / "qgeom.json")
    groups = ("cpu", "gpu", "cpu_exact", "gpu_exact", "cpu_repeat", "gpu_repeat", "cpu_serial_repeat")
    result = dict(
        fixtures=fixtures_data,
        kcal_mol_per_Eh=EH,
        auxbasis=AUX,
        protocol=dict(
            xc="B3LYP or HYB_GGA_XC_WB97X_D with CHG pair term added once",
            gradient="Analytic, default grid_response=False",
            reference="DF grid 4. Conventional grid 4 for the matched-integral control.",
            timings="Warmed SCF kernel call only. First per method/process and all gradients separate.",
            streams="Each stream trial runs in a new interpreter. The timed ranking sweep is separate.",
            synchronized="Device fences at solver boundaries and stream plus device fences after each call.",
        ),
        config={k: read(folder / k / "config.json") for k in groups},
        first_calls={k: [read(p) for p in sorted((folder / k).glob("first*.json"))] for k in groups},
    )
    for k in ("cpu", "gpu"):
        for rec in result["first_calls"][k]:
            if rec["exception"] == "NotImplementedError" and rec["xc"] == "wb97x-d":
                rec["input_alias"] = "wb97x-d"
    reps = {}
    for key in ("cpu_repeat", "gpu_repeat", "cpu_serial_repeat"):
        data = measurements(folder, key)
        reps[key] = {
            p["name"]: repeat_metrics([x for x in data if x["name"] == p["name"]])
            for p in fixtures_data["pairs"][:4]
        }
    result["repeatability"] = reps
    pilot = list((folder / "gpu_nb").glob("warm*.json"))
    if pilot:
        # Solver order is explicit. Consecutive fast failures can share file timestamps.
        order = {p["name"]: i for i, p in enumerate(fixtures_data["pairs"])}
        diagnostic = sorted(
            (read(p) for p in pilot),
            key=lambda r: (list(METHODS).index(r["xc"]), order[r["name"]], r["side"]),
        )
        first = next((i for i, x in enumerate(diagnostic) if x["exception"]), len(pilot))
        result["shared_process_pilot"] = dict(
            scope="Preliminary nonblocking process. No rows counted in the isolated trial.",
            through_first_exception=diagnostic[: first + 1],
            later_calls_excluded=max(0, len(pilot) - first - 1),
        )
    runs = {k: measurements(folder, k) for k in groups[:4]}
    result["ranking_runs"] = runs

    def lookup(group, p, xc, level=4):
        a = [r for r in runs[group] if r["name"] == p["name"] and r["xc"] == xc and r["grid"] == level]
        assert len(a) == 2 and all(r["converged"] for r in a)
        return sorted(a, key=lambda r: r["side"])

    streams, ranking, checks = [], [], {}
    for xc in METHODS:
        for p in fixtures_data["pairs"]:
            name = p["name"]
            if xc != "B3LYP" and name not in SUBSET:
                continue
            cpu = lookup("cpu", p, xc)
            for i, side in enumerate(("A", "B")):
                if xc == "wb97x-d":
                    checks[name + "_" + side] = check_dispersion(p[side])
                baseline = read(folder / "isolated" / f"{xc}_{name}_{side}_default.json")
                assert baseline["process_exit"] == 0 and baseline["converged"]
                rec = dict(
                    xc=xc,
                    name=name,
                    side=side,
                    geometry=p[side]["sha256"],
                    cpu=cpu[i],
                    default=stream_metrics(baseline, cpu[i], baseline),
                )
                for mode in ("nonblocking", "sync", "gradient", "blocking_launch", "gradient_first"):
                    row = read(folder / "isolated" / f"{xc}_{name}_{side}_{mode}.json")
                    rec[mode] = stream_metrics(row, cpu[i], baseline)
                streams.append(rec)
            for method in ("gpu", "gpu_exact"):
                for level in (4, 3, 2, 1):
                    ranking.append(
                        ranking_row(
                            p,
                            xc,
                            level,
                            method == "gpu",
                            cpu,
                            lookup("cpu_exact", p, xc),
                            lookup(method, p, xc, level),
                        )
                    )
    result.update(
        dispersion_checks=checks,
        streams=streams,
        stream_summary={
            **{xc: stream_summary([r for r in streams if r["xc"] == xc]) for xc in METHODS},
            "combined": stream_summary(streams),
        },
        ranking_summary=ranking_summary(ranking),
    )
    assert len(ranking) == 104 and len(streams) == 26
    result["fluorouracil_confirmation"] = confirmation_records(folder, streams)
    write(folder / "w6_gpu4pyscf_integrity.json", result)
    with open(folder / "w6_gpu4pyscf_conformer_table.csv", "w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(ranking[0]))
        writer.writeheader()
        writer.writerows(ranking)


def finite_differences(folder):
    """Post hoc check on the same atom/axis in both fluorouracil tautomers."""
    import copy

    from pyscf import lib

    mol = next(p for p in read(folder / "qgeom.json")["pairs"] if p["name"] == "Fluorouracil")
    axis = (7, 1)
    rows = []
    for side in ("A", "B"):
        f = mol[side]
        for h in (0.001, 0.0005):
            totals = []
            for sign in (-1.0, 1.0):
                displaced = copy.deepcopy(f)
                displaced["xyz_A"][axis[0]][axis[1]] += sign * h * BOHR
                xyz = np.array(displaced["xyz_A"], dtype="<f8")
                displaced["sha256"] = hashlib.sha256(
                    np.array(f["Z"], dtype="<i4").tobytes() + xyz.tobytes()
                ).hexdigest()
                run = single(displaced, "B3LYP", 4, True, "cpu", False)
                assert run["converged"]
                totals.append(run)
            fd = (totals[1]["total_Eh"] - totals[0]["total_Eh"]) / (2 * h)
            analytic = read(folder / "cpu" / f"warm_B3LYP_Fluorouracil_{side}_4_1_cpu_0.json")
            g = analytic["gradient_Eh_bohr"][axis[0]][axis[1]]
            rows.append(
                dict(
                    side=side,
                    geometry=f["sha256"],
                    step_bohr=h,
                    minus=totals[0],
                    plus=totals[1],
                    FD_Eh_bohr=fd,
                    CPU_analytic_Eh_bohr=g,
                    abs_difference_Eh_bohr=abs(fd - g),
                )
            )
            print(side, h, fd, g, flush=True)
    write(
        folder / "finite_differences.json",
        dict(
            atom_axis_zero_based=list(axis),
            selection="Post hoc, maximum observed discrepancy in both initial first-gradient trials.",
            omp_threads=lib.num_threads(),
            rows=rows,
        ),
    )


def confirm_streams(folder, source):
    # Ten fresh independent processes per mode and tautomer, separate from the panel.
    import itertools

    modes = ("default", "gradient_first", "gradient_first_blocked")
    orders = list(itertools.permutations(modes))
    for rep in range(10):
        isolated(folder, orders[rep % len(orders)], source, ["Fluorouracil"], rep)


def confirmation_records(folder, streams):
    cases = []
    for s in streams:
        if s["xc"] != "B3LYP" or s["name"] != "Fluorouracil":
            continue
        for rep in range(10):
            record = dict(side=s["side"], rep=rep)
            for mode in ("default", "gradient_first", "gradient_first_blocked"):
                file = folder / f"confirm_{rep:02d}" / f"B3LYP_Fluorouracil_{s['side']}_{mode}.json"
                row = read(file)
                if mode == "default":
                    baseline = row
                    assert baseline["converged"]
                record[mode] = stream_metrics(row, s["cpu"], baseline)
            cases.append(record)
    assert len(cases) == 20
    summary = {}
    for mode in ("default", "gradient_first", "gradient_first_blocked"):
        runs = [x[mode] for x in cases]
        finite = [x for x in runs if "gradient_Eh_bohr" in x]
        errors = [x["max_gradient_delta_vs_cpu_Eh_bohr"] for x in finite]
        summary[mode] = dict(
            n=len(runs),
            exit_zero=sum(x["process_exit"] == 0 for x in runs),
            converged_energy_below_1e_9_Eh_vs_cpu=sum(
                x.get("converged_below_1e_9_Eh_vs_cpu", False) for x in runs
            ),
            finite_gradients=len(finite),
            min_gradient_max_error_vs_cpu_Eh_bohr=min(errors, default=None),
            max_gradient_max_error_vs_cpu_Eh_bohr=max(errors, default=None),
            max_gradient_error_vs_paired_default_Eh_bohr=max(
                (x["max_gradient_delta_vs_default_Eh_bohr"] for x in finite), default=None
            ),
        )
    return dict(
        summary=summary,
        selection="Both 5-fluorouracil tautomers selected after observing the primary panel.",
        cases=cases,
        finite_difference=read(folder / "finite_differences.json"),
    )


def main(source=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "job",
        choices=(
            "fixtures",
            "cpu",
            "cpu_exact",
            "gpu",
            "gpu_exact",
            "cpu_repeat",
            "gpu_repeat",
            "cpu_serial_repeat",
            "streams",
            "confirm",
            "fd",
            "one",
            "merge",
        ),
    )
    parser.add_argument("--folder", type=Path, default=Path("."))
    parser.add_argument("--case", nargs=5)
    parser.add_argument("--names", nargs="+")
    parser.add_argument(
        "--modes",
        nargs="+",
        default=["default", "nonblocking", "sync", "gradient", "blocking_launch", "gradient_first"],
    )
    a = parser.parse_args()
    a.folder.mkdir(exist_ok=True, parents=True)
    if a.job == "fixtures":
        write(a.folder / "qgeom.json", fixtures())
    elif a.job == "one":
        stream_call(a.folder, *a.case)
    elif a.job == "streams":
        isolated(a.folder, a.modes, source, a.names)
    elif a.job == "confirm":
        confirm_streams(a.folder, source)
    elif a.job == "fd":
        finite_differences(a.folder)
    elif a.job == "merge":
        merge(a.folder)
    else:
        run(a.folder, a.job, a.names)


if __name__ == "__main__":
    main()
