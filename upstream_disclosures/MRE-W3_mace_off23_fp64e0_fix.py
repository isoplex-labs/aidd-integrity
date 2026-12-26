#!/usr/bin/env python3
"""Embargoed W3 example for a trusted MACE-OFF23 small checkpoint.

Use "load" for the CPU deserialization probe, "cpu" for the reference
calculations and "gpu" for the solvent sweep, dynamics and paired timings.
The patch applies to a single unpadded, single-head ScaleShiftMACE graph.
All energies are in eV internally. No model fetch or package changes.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import statistics
import time
import traceback
from importlib.metadata import version
from pathlib import Path

import numpy as np
import torch

SHA256 = "165cce4cfec5a34b9c64d4ebf95de15d71106bb584b7291c8470f0749977c46f"
KCAL = 23.060548
WATERS = (0, 50, 150, 300, 500)
DRUGS = {
    "Ibuprofen": ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "C13H18O2"),
    "Atorvastatin": ("CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O", "C33H35FN2O5"),
    "Sotorasib": ("CC(C)c1nccc(C)c1N1C(=O)N=C(N2CCN(C(=O)C=C)C[C@@H]2C)c2cc(F)c(-c3c(O)cccc3F)nc21", "C30H30F2N6O3"),
    "Remdesivir": ("CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@](C#N)(c2ccc3c(N)ncnn23)[C@H](O)[C@@H]1O)Oc1ccccc1", "C27H35N6O8P"),
    "Sofosbuvir": ("CC(C)OC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@H](n2ccc(=O)[nH]c2=O)[C@](C)(F)[C@@H]1O)Oc1ccccc1", "C22H29FN3O9P"),
    "Cyclophosphamide": ("O=P1(N(CCCl)CCCl)NCCCO1", "C7H15Cl2N2O2P"),
    "Omeprazole": ("COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1", "C17H19N3O3S"),
    "Brompheniramine": ("CN(C)CCC(c1ccc(Br)cc1)c1ccccn1", "C16H19BrN2"),
    "Diclofenac": ("O=C(O)Cc1ccccc1Nc1c(Cl)cccc1Cl", "C14H11Cl2NO2"),
    "Ritonavir": ("CC(C)c1nc(CN(C)C(=O)N[C@@H](C(C)C)C(=O)N[C@@H](Cc2ccccc2)C[C@H](O)[C@H](Cc2ccccc2)NC(=O)OCc2cncs2)cs1", "C37H48N6O5S2"),
}


def write(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def probe(path, folder):
    """Check the secure default separately, before importing MACE."""
    assert not os.getenv("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD")
    assert not os.getenv("TORCH_FORCE_WEIGHTS_ONLY_LOAD")
    record = dict(sha256=SHA256, torch=torch.__version__, e3nn=version("e3nn"),
                  mace=version("mace-torch"), tests=[])
    for options in ({}, {"weights_only": True}, {"weights_only": False}):
        t = dict(kwargs=options, map_location="cpu")
        try:
            model = torch.load(path, map_location="cpu", **options)
            t.update(success=True, model=type(model).__name__,
                     dtype=str(next(model.parameters()).dtype),
                     Z=model.atomic_numbers.tolist(),
                     E0_eV=model.atomic_energies_fn.atomic_energies.tolist(),
                     cutoff_A=float(model.r_max.item()))
        except Exception as error:
            lines = str(error).splitlines()
            msg = next((s for s in lines if "Unsupported global:" in s), lines[0])
            last = traceback.extract_tb(error.__traceback__)[-1]
            t.update(success=False, exception=type(error).__name__,
                     message=msg.split(" Please use")[0].strip()[:240],
                     origin=f"{Path(last.filename).name}:{last.lineno} {last.name}")
        record["tests"].append(t)
    write(folder / f"load_{record['e3nn']}.json", record)
    print(record, flush=True)


def reference_table(path):
    model = torch.load(path, map_location="cpu", weights_only=False)
    values = model.atomic_energies_fn.atomic_energies
    assert values.ndim == 1 and values.dtype == torch.float64
    table = np.full(int(model.atomic_numbers.max())+1, np.nan)
    table[model.atomic_numbers.numpy()] = values.numpy()
    return table


def correct_readout(results, numbers, table):
    """MACE 0.3.17 ASE returns de-offset per-atom terms in CPU float64.

    The original node energies are double(E0_i.float()) + double(readout_i).
    ASE subtracts the same rounded E0_i in double. Never subtract from the
    rounded scalar. Preserve the forces computed from the interaction branch.
    """
    interactions = results["node_energy"]
    refs = table[numbers]
    if interactions.dtype != np.float64 or not np.isfinite(refs).all():
        raise ValueError("Expected float64 de-offset node energies and known atomic numbers")
    e0 = refs.sum(dtype=np.float64)
    energy = float(e0 + interactions.sum(dtype=np.float64))
    results.update(energy=energy, free_energy=energy, energies=refs+interactions)


def calculator(path, device, dtype, cueq=False, table=None):
    from mace.calculators import MACECalculator

    class Readout64(MACECalculator):
        def calculate(self, atoms=None, properties=None, system_changes=None):
            super().calculate(atoms, properties, system_changes)
            self.raw_energy = self.results["energy"]
            correct_readout(self.results, self.atoms.numbers, table)

    cls = Readout64 if table is not None else MACECalculator
    model = torch.load(path, map_location="cpu", weights_only=False)
    return cls(models=model, default_dtype=dtype, device=device,
               enable_cueq=cueq, compute_stress=False)


def geometry_hash(atoms):
    data = atoms.numbers.astype("<i4").tobytes() + atoms.positions.astype("<f8").tobytes()
    return hashlib.sha256(data).hexdigest()


def clusters(seed=7830):
    """Nonperiodic clusters with a nested solvent shell and no counterions."""
    from ase import Atoms
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors

    angle = math.radians(104.52)
    water = 0.9572 * np.array([[0.,0.,0.], [1.,0.,0.],
                               [math.cos(angle),math.sin(angle),0.]])
    grid = np.indices((17,17,17)).reshape(3,-1).T - 8
    for j, (name,(smiles,formula)) in enumerate(DRUGS.items()):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert rdMolDescriptors.CalcMolFormula(mol) == formula
        params = AllChem.ETKDGv3()
        params.randomSeed = seed+j
        params.numThreads = 1
        assert AllChem.EmbedMolecule(mol,params) == 0, name
        status = AllChem.MMFFOptimizeMolecule(mol,mmffVariant="MMFF94s",maxIters=2500)
        assert status == 0, (name, status)
        pos = mol.GetConformer().GetPositions()
        solute = Atoms(numbers=[a.GetAtomicNum() for a in mol.GetAtoms()],
                       positions=pos-pos.mean(axis=0))
        rng = np.random.default_rng(seed+j)
        sites = 3.10*(grid+rng.uniform(-0.5,0.5,3))
        d = np.linalg.norm(sites[:,None,:]-solute.positions[None,:,:],axis=2)
        heavy = solute.numbers > 1
        valid = (d[:,heavy].min(1) >= 2.90) & (d[:,~heavy].min(1) >= 2.15)
        sites = sites[valid][np.argsort(d[valid].min(axis=1))]
        coords = np.empty((500,3,3))
        count = 0
        for oxygen in sites:
            # Uniform random rotations from orthonormal frames. Check that
            # H atoms do not collide with solute or preceding water H atoms.
            for _ in range(32):
                x,y = rng.normal(size=(2,3))
                x /= np.linalg.norm(x)
                y -= np.dot(y,x)*x
                y /= np.linalg.norm(y)
                xyz = oxygen + water @ np.stack((x,y,np.cross(x,y)))
                h = xyz[1:]
                r = np.linalg.norm(h[:,None,:]-solute.positions[None,:,:],axis=2)
                if r[:,heavy].min() < 1.85 or r[:,~heavy].min() < 1.55:
                    continue
                prev = coords[:count,1:].reshape(-1,3)
                if count and np.linalg.norm(h[:,None,:]-prev[None,:,:],axis=2).min() < 1.55:
                    continue
                coords[count] = xyz
                count += 1
                break
            if count == 500:
                break
        assert count == 500
        waters = Atoms(numbers=[8,1,1]*500, positions=coords.reshape(-1,3))
        full = solute + waters
        info = dict(smiles=smiles, formula=formula, InChIKey=Chem.MolToInchiKey(mol),
                    N_solute=len(solute), seed=seed+j, cluster_500_sha256=geometry_hash(full))
        yield name, solute, waters, info


def evaluate(calc, atoms, table, check=False):
    """Forward-hook validation is confined to the untimed accuracy sweep."""
    captured = {}
    def store(layer, inputs, out):
        captured["nodes"] = out.detach().cpu().numpy().copy()
    def report(layer, inputs, out):
        captured["interaction"] = float(out["interaction_energy"].item())
        captured["energy_dtype"] = str(out["energy"].dtype)
    hooks = []
    if check:
        model = calc.models[0]
        hooks = [model.scale_shift.register_forward_hook(store),
                 model.register_forward_hook(report)]
    try:
        calc.calculate(atoms, ["energy","forces"])
    finally:
        for hook in hooks:
            hook.remove()
    result = calc.results
    energy = float(result["energy"])
    e0 = float(table[atoms.numbers].sum(dtype=np.float64))
    interactions = result["node_energy"]
    sum64 = float(interactions.sum(dtype=np.float64))
    item = dict(energy_eV=energy, E0_fp64_eV=e0, interaction_sum64_eV=sum64,
                scalar_minus_reconstructed_eV=energy-(e0+sum64))
    if check:
        nodes = captured["nodes"]
        item.update(raw_energy_dtype=captured["energy_dtype"],
                    node_readout_dtype=str(nodes.dtype),
                    graph_interaction_eV=captured["interaction"],
                    max_node_recovery_err_eV=float(np.max(np.abs(nodes-interactions))))
        if nodes.dtype == np.float32:
            assert item["max_node_recovery_err_eV"] == 0
        if hasattr(calc,"raw_energy"):
            item["same_forward_raw_eV"] = float(calc.raw_energy)
            assert energy == e0+sum64
    assert np.isfinite(energy) and np.isfinite(result["forces"]).all()
    return item, result["forces"].copy()


def run_sweep(calcs, table, systems, cpu=False):
    rows = []
    for name, drug, waters, info in systems:
        if cpu and name != "Remdesivir":
            continue
        guests = {k:evaluate(c,drug,table,True) for k,c in calcs.items()}
        for nw in WATERS:
            if cpu and nw not in (0,50,300):
                continue
            host = waters[:3*nw]
            joint = drug+host
            row = dict(name=name, waters=nw, n_atoms=len(joint),
                       geometry_sha256=geometry_hash(joint), variants={})
            for label, calc in calcs.items():
                guest, gf = guests[label]
                if nw:
                    solvent, _ = evaluate(calc,host,table,True)
                    complex_, forces = evaluate(calc,joint,table,True)
                else:
                    solvent, complex_, forces = None, guest, gf
                def binding(key):
                    return (complex_[key] - (solvent[key] if solvent else 0.) - guest[key])*KCAL
                b = binding("energy_eV")
                if label == "fp64_eager":
                    reference = b
                    ref_forces = forces
                    row["fp32_ULP_eV"] = abs(float(np.spacing(np.float32(complex_["energy_eV"]))))
                    row["fp32_ULP_kcal_mol"] = row["fp32_ULP_eV"]*KCAL
                item = dict(complex=complex_, drug=guest, water_cluster=solvent,
                            binding_kcal_mol=b, error_kcal_mol=b-reference,
                            max_force_delta_eV_A=float(np.max(np.abs(forces-ref_forces))),
                            rms_force_delta_eV_A=float(np.mean((forces-ref_forces)**2)**0.5),
                            readout_only_binding_kcal_mol=binding("interaction_sum64_eV"),
                            scalar_rounding_contribution_kcal_mol=binding("scalar_minus_reconstructed_eV"))
                if label == "fp32_cueq":
                    raw_forces = forces
                if "same_forward_raw_eV" in complex_:
                    item["same_forward_raw_binding_kcal_mol"] = binding("same_forward_raw_eV")
                    if not cpu:
                        item["max_force_delta_vs_separate_cueq_eV_A"] = float(
                            np.max(np.abs(forces-raw_forces)))
                row["variants"][label] = item
            print(name, nw, len(joint), "errors kcal/mol",
                  [round(x["error_kcal_mol"],6) for x in row["variants"].values()], flush=True)
            rows.append(row)
    return rows


def cpu_reference(path, folder):
    table = reference_table(path)
    systems = list(clusters())
    print("Validated formulas and solvent geometries", flush=True)
    meta = {n:info for n,d,w,info in systems}
    write(folder/"clusters.json",meta)
    calcs = dict(fp64_eager=calculator(path,"cpu","float64"),
                 fp32_eager=calculator(path,"cpu","float32"),
                 fp32_eager_fix=calculator(path,"cpu","float32",table=table))
    analytical = []
    for name, drug, waters, info in systems:
        for nw in WATERS:
            atoms = drug+waters[:3*nw]
            e0 = math.fsum(table[atoms.numbers])
            ulp = abs(float(np.spacing(np.float32(e0))))
            analytical.append(dict(name=name, waters=nw, n_atoms=len(atoms), E0_eV=e0,
                ulp_eV=ulp, ulp_kcal_mol=ulp*KCAL,
                half_kcal_perturbation_observed_kcal_mol=KCAL*float(
                    np.float32(e0+0.5/KCAL)-np.float32(e0))))
    result = dict(analytical_E0=analytical, structures=meta,
                  eager_remdesivir=run_sweep(calcs,table,systems,cpu=True))
    write(folder/"cpu_reference.json",result)


def summarize_sweep(rows):
    """Exclude the algebraic zero-water controls from accuracy statistics."""
    out = {}
    for mode in rows[0]["variants"]:
        groups = {}
        for key in (*WATERS, "hydrated"):
            sub = [r for r in rows if (r["waters"] > 0 if key == "hydrated" else r["waters"] == key)]
            err = np.array([r["variants"][mode]["error_kcal_mol"] for r in sub])
            worst = sub[int(np.argmax(np.abs(err)))]
            groups[str(key)] = dict(n=len(sub), mean_abs=float(np.abs(err).mean()),
                median_abs=float(np.median(np.abs(err))), max_abs=float(np.abs(err).max()),
                signed_mean=float(err.mean()), rmse=float(np.mean(err**2)**0.5),
                abs_below_0_01=int((np.abs(err)<0.01).sum()),
                abs_above_1=int((np.abs(err)>1).sum()),
                worst_case=[worst["name"],worst["waters"]],
                max_force_delta_eV_A=max(r["variants"][mode]["max_force_delta_eV_A"] for r in sub))
        out[mode] = groups
    return out


def repeated_binding(calc, drug, waters, rows, table, reps=12):
    """Compare raw and corrected totals from the very same FP32 forward passes."""
    result = []
    for nw in (150,300,500):
        row = next(r for r in rows if r["name"]=="Remdesivir" and r["waters"]==nw)
        ref = row["variants"]["fp64_eager"]["binding_kcal_mol"]
        host = waters[:3*nw]
        observations = []
        for rep in range(reps):
            pieces = [evaluate(calc,a,table)[0] for a in (drug+host,host,drug)]
            for piece in pieces:
                piece["fixed_eV"] = piece["E0_fp64_eV"] + piece["interaction_sum64_eV"]
            def binding(key):
                return (pieces[0][key]-pieces[1][key]-pieces[2][key])*KCAL
            observations.append(dict(rep=rep, raw_error_kcal_mol=binding("energy_eV")-ref,
                       fixed_error_kcal_mol=binding("fixed_eV")-ref))
        result.append(dict(waters=nw, reference_kcal_mol=ref, observations=observations))
    return result


def initial_state(atoms, calculator_, restart):
    from ase import Atoms, units
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import Stationary, thermalize_momenta
    from ase.optimize import FIRE

    if restart:
        meta = json.loads(Path(restart).read_text())["nve"]["initial"]
        a = Atoms(numbers=meta["Z"], positions=meta["positions_A"])
        a.set_momenta(meta["momenta_ase"])
        assert geometry_hash(a) == meta["geometry_sha256"]
        return a, meta
    a = atoms.copy()
    a.calc = calculator_
    optimizer = FIRE(a, logfile=None, maxstep=0.08)
    converged = optimizer.run(fmax=0.1, steps=200)
    maxforce = float(np.linalg.norm(a.get_forces(),axis=1).max())
    rng = np.random.default_rng(30977)
    thermalize_momenta(a, temperature_K=300, exact_temperature=True, rng=rng)
    Stationary(a)
    warm = Langevin(a, 0.5*units.fs, temperature_K=300, friction=0.02/units.fs,
                    fixcm=False, rng=rng, logfile=None)
    warm.run(160)
    Stationary(a)
    meta = dict(source="Remdesivir with 300 waters. FP32 cuEq preparation only. "
                "FIRE maxstep 0.08 A, fmax 0.1 eV/A, limit 200. Initial momenta "
                "at 300 K. Langevin 160 x 0.5 fs, 300 K, friction 0.02/fs, seed 30977. "
                "Center-of-mass momentum removed before and after warm-up.",
                fire_steps=int(optimizer.nsteps), fire_converged=bool(converged),
                fire_final_max_force_eV_A=maxforce, temperature_K=a.get_temperature(),
                geometry_sha256=geometry_hash(a), Z=a.numbers.tolist(),
                positions_A=a.positions.tolist(), momenta_ase=a.get_momenta().tolist())
    return a.copy(), meta


def paired_timing(blocks):
    """Resample whole matched timing blocks to keep local timing dependence."""
    data = np.array([[b[k] for k in ("fp64_eager","fp32_cueq","fp32_cueq_fix")] for b in blocks])
    boot = np.random.default_rng(661).integers(0,len(blocks),size=(10000,len(blocks)))
    draws = data[boot].mean(axis=1)
    means = data.mean(axis=0)
    return dict(mean_ms=dict(zip(("fp64_eager","fp32_cueq","fp32_cueq_fix"),means.tolist())),
                overhead_percent=100*(means[2]/means[1]-1), speedup_vs_fp64=means[0]/means[2],
                overhead_percent_paired_bootstrap95=np.percentile(
                    100*(draws[:,2]/draws[:,1]-1),[2.5,97.5]).tolist(),
                speedup_vs_fp64_paired_bootstrap95=np.percentile(
                    draws[:,0]/draws[:,2],[2.5,97.5]).tolist(),
                block_bootstrap="10000 percentile resamples, seed 661. Descriptive, single run.",
                blocks=blocks)


def trajectory_stats(trace):
    p = np.array([r["E_pot_eV"] for r in trace])
    e = np.array([r["E_tot_eV"] for r in trace])
    dev = (e-e[0])*KCAL
    step = np.arange(len(e))
    times = np.array([r["wall_ms"] for r in trace[1:]])
    ulp = abs(float(np.spacing(np.float32(p[0]))))
    dp = np.diff(p)/ulp
    corr = np.array([r["same_frame_fp64_readout_eV"]-r["E_pot_eV"] for r in trace])
    corrected_dev = dev+(corr-corr[0])*KCAL
    return dict(steps=len(e)-1, mean_ms=float(times.mean()), median_ms=float(np.median(times)),
                p95_ms=float(np.percentile(times,95)), initial_E_tot_eV=e[0],
                endpoint_change_kcal_mol=dev[-1], max_abs_change_kcal_mol=float(np.abs(dev).max()),
                std_total_kcal_mol=float(dev.std()), rms_change_kcal_mol=float(np.mean(dev**2)**0.5),
                peak_to_peak_kcal_mol=float(np.ptp(dev)),
                ols_drift_kcal_mol_ps=float(np.polyfit(step*0.0005,dev,1)[0]),
                same_frame_corrected_std_total_kcal_mol=float(corrected_dev.std()),
                same_frame_corrected_endpoint_kcal_mol=corrected_dev[-1],
                fp32_ulp_eV=ulp, fp32_ulp_kcal_mol=ulp*KCAL,
                max_distance_to_ULP_lattice_eV=float(np.max(np.abs(p/ulp-np.rint(p/ulp)))*ulp),
                exact_integer_ulp_increments=int((dp == np.rint(dp)).sum()),
                zero_increments=int((dp==0).sum()), one_ulp_increments=int((np.abs(dp)==1).sum()),
                smallest_nonzero_increment_eV=float(np.min(np.abs(np.diff(p)[dp!=0]))))


def nve(calcs, table, a0, folder, n_blocks=48, steps_per_block=10):
    from ase import units
    from ase.md.verlet import VelocityVerlet
    from itertools import permutations

    labels = ("fp64_eager","fp32_cueq","fp32_cueq_fix")
    orderings = list(permutations(labels))
    states, traces, blocks = {}, {k:[] for k in labels}, []
    assert len(a0)==977
    for key in labels:
        a = a0.copy()
        a.calc = calcs[key]
        dyn = VelocityVerlet(a, 0.5*units.fs, logfile=None)
        states[key] = [a, dyn, a.get_forces()]

    def sample(key, step, block, elapsed, pot, kin):
        a = states[key][0]
        r = a.calc.results
        corrected = float(np.sum(table[a.numbers],dtype=np.float64)+
                          np.sum(r["node_energy"],dtype=np.float64))
        raw = float(getattr(a.calc,"raw_energy",pot))
        row = dict(variant=key, step=step, time_fs=step*0.5, block=block,
                   E_pot_eV=pot, E_kin_eV=kin, E_tot_eV=pot+kin, wall_ms=elapsed,
                   same_frame_raw_eV=raw, same_frame_fp64_readout_eV=corrected,
                   temperature_K=float(a.get_temperature()))
        if key == "fp32_cueq_fix":
            assert pot == corrected
        traces[key].append(row)

    for key in labels:
        a = states[key][0]
        sample(key,0,-1,0.0,a.get_potential_energy(),a.get_kinetic_energy())
    for ib in range(n_blocks):
        order = orderings[ib%len(orderings)]
        block = dict(block=ib, order=list(order))
        for key in order:
            a,dyn,forces = states[key]
            ms = []
            for j in range(steps_per_block):
                torch.cuda.synchronize()
                t0 = time.perf_counter_ns()
                forces = dyn.step(forces=forces)
                pot = float(a.get_potential_energy())
                kin = float(a.get_kinetic_energy())
                torch.cuda.synchronize()
                dt = (time.perf_counter_ns()-t0)/1e6
                ms.append(dt)
                sample(key,ib*steps_per_block+j+1,ib,dt,pot,kin)
            states[key][2] = forces
            block[key] = statistics.mean(ms)
        blocks.append(block)
        if (ib+1)%6 == 0:
            print("NVE steps", (ib+1)*steps_per_block, paired_timing(blocks)["mean_ms"],flush=True)
    trace_path = folder/"w3_mace_off23_nve_trace.csv"
    with trace_path.open("w",newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(traces[labels[0]][0]))
        writer.writeheader()
        for key in labels:
            writer.writerows(traces[key])
    stats = {k:trajectory_stats(t) for k,t in traces.items()}
    # Compare changes from each variant's own initial total, not absolute offsets.
    ref = np.array([r["E_tot_eV"] for r in traces["fp64_eager"]])
    for key in labels[1:]:
        e = np.array([r["E_tot_eV"] for r in traces[key]])
        diff = ((e-e[0])-(ref-ref[0]))*KCAL
        stats[key].update(rms_delta_total_vs_fp64_kcal_mol=float(np.mean(diff**2)**0.5),
                          max_abs_delta_total_vs_fp64_kcal_mol=float(np.max(np.abs(diff))))
    return dict(algorithm="ASE VelocityVerlet.step with recycled forces, isolated nonperiodic "
                "cluster. No thermostat, constraints or rescaling in production.",
                dt_fs=0.5, steps=n_blocks*steps_per_block, n_atoms=len(a0),
                timing_method="Synchronized wall time per complete ASE step, potential and "
                "kinetic energy reads included. Warmed calculators. Each permutation of "
                "the three methods once per six blocks. Step zero is untimed.",
                trace_sha256=hashlib.sha256(trace_path.read_bytes()).hexdigest(),
                timing=paired_timing(blocks), variants=stats)


def patch_diagnostic(calc, table, atoms):
    """Measure only the small host-side correction on an already returned result."""
    calc.calculate(atoms,["energy","forces"])
    results = calc.results.copy()
    f0 = results["forces"].copy()
    raw = float(results["energy"])
    timings = []
    for _ in range(25):
        t0 = time.perf_counter_ns()
        for _ in range(200):
            correct_readout(results,atoms.numbers,table)
        timings.append((time.perf_counter_ns()-t0)/200000)
    return dict(loops_per_block=200, block_us_per_call=timings,
                median_us_per_call=statistics.median(timings),
                same_forward_forces_bitwise_unchanged=bool(np.array_equal(f0,results["forces"])),
                raw_eV=raw, fixed_eV=results["energy"],
                sum_atomic_minus_fixed_eV=float(results["energies"].sum()-results["energy"]))


def device_readout(out, rounded_nodes, e0):
    """GPU-resident equivalent for a fixed composition and one unpadded graph."""
    # MACE 0.3.17 has already promoted both operands before forming node_energy.
    node_interactions = out["node_energy"] - rounded_nodes
    return (node_interactions.sum(dtype=torch.float64) + e0).reshape(1)


def resident_timing(calcs, table, atoms):
    """Supplementary fixed-graph measurement. Primary timings come from NVE."""
    from itertools import permutations
    from mace.tools import torch_tools
    labels = ("fp64_eager","fp32_cueq","fp32_cueq_fix")
    batches, checks, blocks = {}, {}, []
    for key in labels:
        calc = calcs[key]
        batch = calc._atoms_to_batch(atoms).to_dict()
        assert batch["ptr"].numel() == 2 and batch["node_attrs"].shape[0] == len(atoms)
        batches[key] = batch
    model = calcs["fp32_cueq_fix"].models[0]
    rounded = model.atomic_energies_fn(batches["fp32_cueq_fix"]["node_attrs"]).flatten().double()
    e0 = torch.as_tensor(table[atoms.numbers],dtype=torch.float64,device="cuda").sum()
    assert torch.equal(rounded,torch.as_tensor(table[atoms.numbers],device="cuda").float().double())

    def launch(key):
        out = calcs[key].models[0](batches[key], training=False, compute_stress=False)
        if key == "fp32_cueq_fix":
            out["energy"] = device_readout(out,rounded,e0)
        return out

    for key in labels:
        with torch_tools.default_dtype(calcs[key].default_dtype):
            for _ in range(4):
                out = launch(key)
            assert out["node_energy"].dtype == torch.float64
            assert out["forces"].shape == (len(atoms),3)
            measured = float(out["energy"].item())
            checks[key] = dict(energy_eV=measured, dtype=str(out["energy"].dtype),
                               force_max_eV_A=float(out["forces"].abs().max().item()))
            if key == "fp32_cueq_fix":
                restored = (out["node_energy"]-rounded).detach().cpu().numpy()
                host_sum = table[atoms.numbers].sum()+restored.sum(dtype=np.float64)
                checks[key]["same_forward_minus_host_sum_eV"] = float(measured-host_sum)
                assert abs(measured-host_sum) < 1e-8
    orders = list(permutations(labels))
    n_calls = 6
    for j in range(24):
        order = orders[j%6]
        block = dict(block=j,order=list(order))
        for key in order:
            with torch_tools.default_dtype(calcs[key].default_dtype):
                torch.cuda.synchronize()
                t0 = time.perf_counter_ns()
                for _ in range(n_calls):
                    launch(key)
                torch.cuda.synchronize()
                block[key] = (time.perf_counter_ns()-t0)/1e6/n_calls
        blocks.append(block)
    return dict(scope="Fixed initial NVE graph resident on device. Energy and forces, no "
                "neighbor rebuild, ASE integration or result transfers. Cache per-composition "
                "FP64 E0 and rounded per-atom offsets. Per-block synchronization.",
                calls_per_block=n_calls, checks=checks, timing=paired_timing(blocks))


def gpu_run(path, folder, restart):
    assert torch.cuda.device_count() == 1, "Expose only one authorized device"
    table = reference_table(path)
    cpu = json.loads((folder/"cpu_reference.json").read_text())
    systems = list(clusters())
    assert cpu["structures"] == {n:info for n,d,w,info in systems}
    result = dict(checkpoint="MACE-OFF23_small.model", sha256=SHA256,
        versions={k:version(k) for k in ("torch","e3nn","mace-torch","cuequivariance",
                  "cuequivariance-torch","ase","rdkit","numpy","matscipy")},
        device=torch.cuda.get_device_name(), cuda=torch.version.cuda,
        matmul_precision=torch.get_float32_matmul_precision(),
        kcal_mol_per_eV=KCAL, CPU=cpu,
        deserialization=dict(default_env_unset=True,
            installed=[json.loads((folder/f"load_{v}.json").read_text()) for v in ("0.4.4","0.6.0")],
            cross_environment=[json.loads(p.read_text()) for p in sorted(folder.glob("cross_*.json"))],
            cross_method="Only e3nn resolved from the other installed site-packages in a fresh "
                         "CPU process. No changes to the environments."),
        sweep_method="Gas-phase neutral parent and explicit finite solvent shell. ETKDGv3 then "
            "MMFF94s, nested 3.10 A oxygen lattice, random orientations with contact filtering. "
            "Frozen interaction = E(drug+water)-E(water)-E(drug), subtracted in float64. "
            "No solvent at n=0, so identical terms cancel by construction. No free energies.",
        fix="MACE 0.3.17 ScaleShiftMACE, ASE de-offset float64 node_energy tested against "
            "scale_shift outputs. Sum node_energy and original checkpoint E0 by element "
            "separately in float64 on the host. Preserve existing force evaluation.")
    calcs = dict(fp64_eager=calculator(path,"cuda","float64"),
                 fp32_eager=calculator(path,"cuda","float32"),
                 fp32_cueq=calculator(path,"cuda","float32",True),
                 fp32_cueq_fix=calculator(path,"cuda","float32",True,table))
    result["sweep"] = run_sweep(calcs,table,systems)
    result["summary_kcal_mol"] = summarize_sweep(result["sweep"])
    write(folder/"sweep_checkpoint.json",result)
    _,drug,water,_ = next(s for s in systems if s[0]=="Remdesivir")
    result["same_forward_repeats"] = repeated_binding(
        calcs["fp32_cueq"],drug,water,result["sweep"],table)
    atoms = drug + water[:900]
    print("Preparing NVE initial state",flush=True)
    a0,meta = initial_state(atoms,calcs["fp32_cueq"],restart)
    write(folder/"nve_initial.json",dict(nve=dict(initial=meta)))
    print("Initial T", meta["temperature_K"], "K, force",meta["fire_final_max_force_eV_A"],flush=True)
    result["patch_diagnostic"] = patch_diagnostic(calcs["fp32_cueq"],table,a0)
    result["nve"] = nve(calcs,table,a0,folder)
    result["nve"]["initial"] = meta
    write(folder/"w3_mace_off23_fp32_exhaustion_and_fix.json",result)
    result["resident_graph"] = resident_timing(calcs,table,a0)
    write(folder/"w3_mace_off23_fp32_exhaustion_and_fix.json",result)
    print("Sweep", {k:v["hydrated"] for k,v in result["summary_kcal_mol"].items()},flush=True)
    print("NVE", {k:v for k,v in result["nve"]["timing"].items() if k!="blocks"},flush=True)


def cross_load(path,folder,other_site):
    """Only the e3nn package is resolved from an alternate installed environment."""
    import importlib.machinery
    import sys
    class E3NNOnly:
        @staticmethod
        def find_spec(fullname, path=None, target=None):
            if fullname == "e3nn":
                return importlib.machinery.PathFinder.find_spec(fullname,[str(other_site)])
    sys.meta_path.insert(0,E3NNOnly)
    import e3nn
    assert Path(e3nn.__file__).resolve().is_relative_to(other_site.resolve())
    rec = dict(e3nn=e3nn.__version__, mace=version("mace-torch"),
               torch=torch.__version__, weights_only=False)
    try:
        m = torch.load(path,map_location="cpu",weights_only=False)
        rec.update(success=True, model=type(m).__name__)
    except Exception as exc:
        src = traceback.extract_tb(exc.__traceback__)[-1]
        rec.update(success=False,exception=type(exc).__name__,message=str(exc)[:180],
                   origin=f"{Path(src.filename).name}:{src.lineno} {src.name}")
    write(folder/f"cross_{e3nn.__version__}.json",rec)
    print(rec)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["load","cross","cpu","gpu"])
    parser.add_argument("--model",type=Path,required=True)
    parser.add_argument("--folder",type=Path,default=Path("."))
    parser.add_argument("--restart",type=Path,help="JSON containing nve.initial to replay")
    parser.add_argument("--e3nn-site",type=Path,help="Second environment's site-packages, for cross only")
    args = parser.parse_args()
    if hashlib.sha256(args.model.read_bytes()).hexdigest() != SHA256:
        raise ValueError("This example loads only the specified trusted OFF23 small checkpoint")
    if args.stage == "load":
        probe(args.model,args.folder)
    elif args.stage == "cross":
        if not args.e3nn_site:
            parser.error("cross needs --e3nn-site")
        cross_load(args.model,args.folder,args.e3nn_site)
    elif args.stage == "cpu":
        cpu_reference(args.model,args.folder)
    else:
        gpu_run(args.model,args.folder,args.restart)

