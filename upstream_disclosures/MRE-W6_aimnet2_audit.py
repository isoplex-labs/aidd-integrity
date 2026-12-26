#!/usr/bin/env python3
"""Embargoed. AIMNet2 ASE input audit, precision controls and NVE.

Keep the sibling OMOL MRE beside this file for shared inputs, metrics and MD.
No network access. The registry digest is required. The promoted calculation
uses the same checkpoint and PyTorch autograd for all three energy terms.
"""

from __future__ import annotations

import argparse
import warnings
from importlib import import_module
from pathlib import Path

import numpy as np
import torch
from ase.calculators.calculator import Calculator, all_changes

w6 = import_module("MRE-W6_mace_omol_fp64e0_and_charge")
URL = "https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2/aimnet2_wb97m_d3_0.pt"
SHA256 = "f0f7c054539ad3261bd36f9b11c56d12f87cb723e25bea7521755bbd3ec24e28"


def load(path, promoted=False):
    if w6.digest(path) != SHA256:
        raise ValueError("Unexpected AIMNet2 checkpoint")
    from aimnet.calculators import AIMNet2Calculator

    base = AIMNet2Calculator(str(path), device="cuda")
    assert not base.is_nse and base.external_coulomb.method == "simple"
    if promoted:
        base.model.double()
        base.external_coulomb.double()
        base.external_dftd3.double()
        # The published default casts floating inputs back to float32 inside
        # the model. Promote the model's declared input dtypes on this copy.
        for field in ("_required_keys_dtype", "_optional_keys_dtype"):
            setattr(
                base.model,
                field,
                [torch.float64 if t == torch.float32 else t for t in getattr(base.model, field)],
            )
    return base


def ase_charges(folder, base):
    from aimnet.calculators import AIMNet2ASE

    def predict(a, route, q):
        c = AIMNet2ASE(
            base,
            charge=q if route.startswith("constructor") else 0,
            mult=3 if route == "constructor_mult3" else 1,
        )
        c.calculate(a, ["energy", "forces"])
        return (
            float(c.results["energy"]),
            c.results["forces"].copy(),
            dict(
                effective_charge=int(c.charge),
                effective_spin=1,
                ase_mult=int(c.mult),
                predicted_charge_sum=float(np.sum(c.results["charges"], dtype=float)),
            ),
        )

    experiment = w6.charge_panel(folder, predict, {"constructor": {}, "constructor_mult3": {}})
    # Separate from the fresh-calculator denominator. Does the fallback change
    # when an instance just read an explicit charge from a different Atoms?
    replay = []
    panel = [r for r in w6.systems(folder) if r["q"] and r["name"] != w6.EXTRA]
    for i, r in enumerate(panel):
        prev = next(p for p in panel[i + 1 :] + panel[:i] if p["q"] * r["q"] < 0)
        c = AIMNet2ASE(base)
        a = w6.structure(prev)
        a.info["charge"] = prev["q"]
        a.calc = c
        a.get_forces()
        b = w6.structure(r)
        b.set_initial_charges(r["formal_charges"])
        b.calc = c
        f = b.get_forces()
        e = float(b.get_potential_energy())
        actual = int(c.charge)
        pred = float(np.sum(c.results["charges"], dtype=float))
        correct, ref, _ = predict(w6.structure(r), "constructor", r["q"])
        same, _, _ = predict(w6.structure(r), "constructor", prev["q"])
        replay.append(
            dict(
                previous=prev["name"],
                previous_q=prev["q"],
                name=r["name"],
                true_q=r["q"],
                effective_charge=actual,
                predicted_charge_sum=pred,
                energy_eV=e,
                delta_vs_Q_kcal_mol=(e - correct) * w6.KCAL,
                delta_vs_previous_q_kcal_mol=(e - same) * w6.KCAL,
                **w6.force_errors(f, ref),
            )
        )
    experiment["reuse_after_opposite_sign"] = replay
    return experiment


def inputs(a, q):
    return dict(
        coord=torch.as_tensor(a.positions, dtype=torch.float32, device="cuda").unsqueeze(0),
        numbers=torch.as_tensor(a.numbers, dtype=torch.long, device="cuda").unsqueeze(0),
        charge=torch.tensor([q], device="cuda", dtype=torch.float32),
        mult=torch.tensor([1], device="cuda", dtype=torch.float32),
    )


def compute(base, a, q, mode, inspect=False):
    """Native calculator against two matched differentiable paths.

    Frozen neighbor indices are prepared using the official input path for
    all three modes. The promoted path reinstates unrounded positions.
    """
    obs, hooks = {}, []
    if inspect:

        def dtype_hook(key):
            def hook(module, args, out):
                obs[key] = str(out["energy"].dtype)

            return hook

        for k in ("energy_mlp", "atomic_shift", "atomic_sum", "srcoulomb"):
            hooks.append(base.model.outputs[k].register_forward_hook(dtype_hook(k)))
    try:
        data = inputs(a, q)
        if mode in ("fp64_promoted", "fp32_autograd"):
            data = base.prepare_input(data)
            x = data["coord"]
            if mode == "fp64_promoted":
                x = x.double()
                x.reshape(-1, 3)[: len(a)] = torch.as_tensor(
                    a.positions, device="cuda", dtype=torch.float64
                )
                data["charge"] = data["charge"].double()
            data["coord"] = x.requires_grad_(True)
            out = base.model(data)
            out = base.external_coulomb(out, hessian=True)
            # Select the package's differentiable D3 energy. No Hessian is requested.
            out = base.external_dftd3(out, hessian=True)
            f = -torch.autograd.grad(out["energy"].sum(), x)[0].reshape(-1, 3)[: len(a)]
        else:
            with torch.autocast("cuda", dtype=torch.bfloat16, enabled=mode == "bf16_autocast"):
                out = base.eval(data, forces=True)
            f = out["forces"].reshape(-1, 3)[: len(a)]
        obs["total"] = str(out["energy"].dtype)
        obs["forces"] = str(f.dtype)
        obs["charges"] = str(out["charges"].dtype)
        energy = float(out["energy"].detach().item())
        forces = f.detach().double().cpu().numpy()
        if not np.isfinite(energy) or not np.isfinite(forces).all():
            raise FloatingPointError("nonfinite energy or forces")
        return energy, forces, obs
    finally:
        for h in hooks:
            h.remove()


def sweep(folder, base, ref):
    modes = ["fp64_promoted", "fp32_native", "fp32_autograd", "bf16_autocast"]
    rows = []
    for r in w6.systems(folder):
        if r["name"] not in (*w6.SOLUTES, w6.EXTRA):
            continue
        for nw in w6.WATERS:
            parts = w6.cluster(r, nw)
            values = {}
            for key in modes:
                calc = ref if key == "fp64_promoted" else base
                try:
                    e, f, dtypes = compute(calc, parts[0], r["q"], key, True)
                    if nw:
                        water = compute(calc, parts[1], 0, key)[0]
                        drug = compute(calc, parts[2], r["q"], key)[0]
                    else:
                        water, drug = 0.0, e
                    values[key] = dict(energies_eV=[e, water, drug], forces=f, dtypes=dtypes)
                    if key == "fp32_native":
                        values["postcast_control"] = dict(
                            energies_eV=[float(np.float32(x)) for x in (e, water, drug)], forces=f
                        )
                except (RuntimeError, TypeError, FloatingPointError) as exc:
                    if key != "bf16_autocast" or isinstance(exc, torch.cuda.OutOfMemoryError):
                        raise
                    reason = str(exc).splitlines()[0]
                    if "/" in reason or len(reason) > 220:
                        reason = "autocast evaluation failed"
                    values[key] = dict(exception=type(exc).__name__, reason=reason)
            row = w6.assemble(r, nw, values, "fp64_promoted")
            rows.append(row)
            print(
                r["name"],
                nw,
                [v.get("error_kcal_mol", v.get("exception")) for v in values.values()],
                flush=True,
            )
        w6.write(folder / "aim_sweep_partial.json", rows)
    return dict(
        rows=rows,
        summary=w6.panel_summary(rows),
        max_reserved_GiB=torch.cuda.max_memory_reserved() / 2**30,
    )


def static(folder, path):
    info = w6.new_result(folder)
    info["environment"] = w6.environment(("aimnet", "nvalchemi-toolkit-ops", "warp-lang"))
    base, ref = load(path), load(path, True)
    meta = base.model._metadata
    info["checkpoint"] = dict(
        url=URL,
        filename=URL.split("/")[-1],
        sha256=SHA256,
        registry_id="aimnet2-wb97m-d3_0",
        metadata=meta,
        shift_dtype=str(base.model.outputs["atomic_shift"].shifts.weight.dtype),
    )
    info["charge"] = ase_charges(folder, base)
    w6.write(folder / "aim_charge.json", info)
    info["sweep"] = sweep(folder, base, ref)
    w6.write(folder / "aim_static.json", info)


class AIMDriver(Calculator):
    """NVE needs a fixed charge and one energy-and-force call for each geometry."""

    implemented_properties = ("energy", "forces")

    def __init__(self, base, mode, q):
        super().__init__()
        self.base = base
        self.mode = mode
        self.q = q

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        if self.atoms.info["charge"] != self.q:
            raise ValueError("Trajectory charge changed")
        e, f, _ = compute(self.base, self.atoms, self.q, self.mode)
        self.results = {"energy": e, "forces": f}


def md(folder, path, start):
    result = w6.read(folder / "aim_static.json")
    base, ref = load(path), load(path, True)
    r = next(r for r in w6.systems(folder) if r["name"] == w6.MD)
    raw = AIMDriver(base, "fp32_native", r["q"])
    if start:
        initial = w6.read(start)
        if "nve" in initial:
            initial = initial["nve"]["initial"]
    else:
        a = w6.cluster(r, 300)[0]
        a.info = dict(charge=r["q"], spin=1)
        initial = w6.init_md(a, raw)
        initial["preparation"] = "AIMNet2 native"
        w6.write(folder / "start_aim.json", initial)
    calcs = dict(fp64_promoted=AIMDriver(ref, "fp64_promoted", r["q"]), fp32_native=raw)
    if not result["sweep"]["summary"]["bf16_autocast"]["hydrated"]["failed"]:
        calcs["bf16_autocast"] = AIMDriver(base, "bf16_autocast", r["q"])
    info, traces, _ = w6.nve(initial, calcs)
    info["traces"] = traces
    result["nve"] = info
    w6.write(folder / "w6_aimnet2_charge_and_precision.json", result)


NSE_URL = "https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2NSE/aimnet2nse_wb97m_0.pt"
NSE_SHA256 = "b98b3449b2a3765de6a188edff9344a38cc72df75f9d9bf68f4b898a253c5864"


def spin_control(folder, path, nse_path):
    """Fictitious multiplicities at fixed geometry. Never subtract across models."""
    from aimnet.calculators import AIMNet2ASE, AIMNet2Calculator

    if w6.digest(nse_path) != NSE_SHA256 or w6.digest(path) != SHA256:
        raise ValueError("Unexpected checkpoint")
    nse = AIMNet2Calculator(str(nse_path), device="cuda")
    assert nse.is_nse
    result = w6.read(folder / "w6_aimnet2_charge_and_precision.json")
    assert result["fixtures_sha256"] == w6.digest(folder / "fixtures.json")

    def call(base, r, constructor_mult=1, **info):
        a = w6.structure(r)
        a.info.update(charge=r["q"], **info)
        c = AIMNet2ASE(base, mult=constructor_mult)
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            c.calculate(a, ["energy", "forces"])
        f = c.results["forces"]
        e = float(c.results["energy"])
        assert np.isfinite(f).all() and np.isfinite(e)
        meta = dict(
            energy_eV=e,
            ase_mult=int(c.mult),
            ase_charge=int(c.charge),
            warned_ignored_mult=any("is ignored" in str(w.message) for w in ws),
            n_warnings=len(ws),
        )
        if "spin_charges" in c.results:
            meta["sum_spin_charges"] = float(np.sum(c.results["spin_charges"], dtype=float))
        return meta, f

    cases = []
    for r in w6.systems(folder):
        if not r["q"] or r["name"] == w6.EXTRA:
            continue
        row = dict(name=r["name"], charge=r["q"], geometry_sha256=r["conformers"][0]["sha256"])
        for family, base in (("closed_shell", load(path)), ("nse", nse)):
            first = call(base, r)
            entries = {
                "singlet": first,
                "ase_mult3_after_singlet": call(base, r, constructor_mult=3),
                "info_spin3": call(base, r, spin=3),
                "info_mult3": call(base, r, mult=3),
                "info_total_spin3": call(base, r, total_spin=3),
            }
            if family == "closed_shell":
                entries["ase_mult3_first"] = call(load(path), r, constructor_mult=3)
            row[family] = {}
            for label, (data, f) in entries.items():
                data.update(
                    delta_vs_singlet_kcal_mol=(data["energy_eV"] - first[0]["energy_eV"]) * w6.KCAL,
                    **w6.force_errors(f, first[1]),
                )
                row[family][label] = data
        cases.append(row)
    w6.charge_sensitivity(result["charge"])
    result["spin_control"] = dict(
        n=len(cases),
        scope="Conformer A only. Multiplicity is a routing probe.",
        nse_checkpoint=dict(
            url=NSE_URL,
            filename=NSE_URL.split("/")[-1],
            sha256=NSE_SHA256,
            registry_id="aimnet2-nse_0",
            metadata=nse.model._metadata,
        ),
        cases=cases,
    )
    w6.write(folder / "w6_aimnet2_charge_and_precision.json", result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=("static", "md", "spin"))
    p.add_argument("--folder", type=Path, default=Path("."))
    p.add_argument("--model", type=Path, required=True)
    p.add_argument("--nse", type=Path, help="Official NSE checkpoint for the spin control")
    p.add_argument("--start", type=Path, help="Saved AIMNet2 initial state or full result")
    a = p.parse_args()
    if a.stage == "static":
        static(a.folder, a.model)
    elif a.stage == "spin":
        spin_control(a.folder, a.model, a.nse)
    else:
        md(a.folder, a.model, a.start)


if __name__ == "__main__":
    main()
