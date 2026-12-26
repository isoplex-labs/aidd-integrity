#!/usr/bin/env python3
"""Embargoed W3 reproduction. Run the four stages with the indicated environments.

uma: FairChem, RDKit and ASE. cpu/gpu: PySCF, plus GPU4PySCF for gpu.
merge: standard Python, tier1_public CSVs and outputs from all three stages.
The charge panel specifies test inputs, not experimental pKa measurements.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import statistics
import time
from collections import Counter
from importlib.metadata import version
from pathlib import Path

# Single organic moieties, counterions stripped. Chiral labels are unnecessary
# for this metadata-only test. The compounds are grouped by expected net charge.
PANEL = {
    "neutral": {
        "Acetaminophen": "CC(=O)Nc1ccc(O)cc1",
        "Caffeine": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
        "Theophylline": "Cn1c(=O)c2[nH]cnc2n(C)c1=O",
        "Carbamazepine": "NC(=O)N1c2ccccc2C=Cc2ccccc21",
        "Ethosuximide": "CCC1(C)CC(=O)NC1=O",
        "Diazepam": "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21",
        "Fluconazole": "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F",
        "Metronidazole": "Cc1ncc([N+](=O)[O-])n1CCO",
        "Propofol": "CC(C)c1cccc(C(C)C)c1O",
        "Hydroxyurea": "NC(=O)NO",
    },
    "-1": {
        "Aspirin": "CC(=O)Oc1ccccc1C(=O)[O-]",
        "Ibuprofen": "CC(C)Cc1ccc(C(C)C(=O)[O-])cc1",
        "Naproxen": "COc1ccc2cc([C@H](C)C(=O)[O-])ccc2c1",
        "Diclofenac": "O=C([O-])Cc1ccccc1Nc1c(Cl)cccc1Cl",
        "Ketoprofen": "CC(C(=O)[O-])c1cccc(C(=O)c2ccccc2)c1",
        "Flurbiprofen": "CC(C(=O)[O-])c1ccc(-c2ccccc2)c(F)c1",
        "Valproate": "CCCC(CCC)C(=O)[O-]",
        "Probenecid": "CCCN(CCC)S(=O)(=O)c1ccc(C(=O)[O-])cc1",
        "Fenoprofen": "CC(C(=O)[O-])c1cccc(Oc2ccccc2)c1",
        "Gemfibrozil": "Cc1ccc(C)c(OCCCC(C)(C)C(=O)[O-])c1",
        "Mefenamic acid": "Cc1cccc(Nc2ccccc2C(=O)[O-])c1C",
        "Tolmetin": "Cn1c(CC(=O)[O-])ccc1C(=O)c1ccc(C)cc1",
    },
    "+1": {
        "Lidocaine": "CC[NH+](CC)CC(=O)Nc1c(C)cccc1C",
        "Propranolol": "CC(C)[NH2+]CC(O)COc1cccc2ccccc12",
        "Metoprolol": "COCCc1ccc(OCC(O)C[NH2+]C(C)C)cc1",
        "Atenolol": "CC(C)[NH2+]CC(O)COc1ccc(CC(N)=O)cc1",
        "Diphenhydramine": "C[NH+](C)CCOC(c1ccccc1)c1ccccc1",
        "Fluoxetine": "C[NH2+]CCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1",
        "Sertraline": "C[NH2+]C1CCC(c2ccc(Cl)c(Cl)c2)c2ccccc21",
        "Venlafaxine": "COc1ccc(C(C[NH+](C)C)C2(O)CCCCC2)cc1",
        "Amitriptyline": "C[NH+](C)CCC=C1c2ccccc2CCc2ccccc21",
        "Dextroamphetamine": "C[C@@H](Cc1ccccc1)[NH3+]",
        "Phenylephrine": "C[NH2+]CC(O)c1cccc(O)c1",
        "Methylphenidate": "COC(=O)C(c1ccccc1)C1CCCC[NH2+]1",
    },
    "-2": {
        "Azelaic acid": "O=C([O-])CCCCCCCC(=O)[O-]",
        "Succimer": "O=C([O-])C(S)C(S)C(=O)[O-]",
        "Fosfomycin": "CC1OC1P(=O)([O-])[O-]",
        "Cromolyn": "O=C([O-])c1cc(=O)c2c(OCC(O)COc3cccc4oc(C(=O)[O-])cc(=O)c34)cccc2o1",
        "Methotrexate": "CN(Cc1cnc2nc(N)nc(N)c2n1)c1ccc(C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])cc1",
    },
    "+2": {
        "Succinylcholine": "C[N+](C)(C)CCOC(=O)CCC(=O)OCC[N+](C)(C)C",
        "Pentamidine": "NC(=[NH2+])c1ccc(OCCCCCOc2ccc(C(N)=[NH2+])cc2)cc1",
        "Chlorhexidine": "Clc1ccc(NC(=[NH2+])NC(=N)NCCCCCCNC(=N)NC(=[NH2+])Nc2ccc(Cl)cc2)cc1",
        "Ambenonium": "CC[N+](CC)(CCNC(=O)C(=O)NCC[N+](CC)(CC)Cc1ccccc1Cl)Cc1ccccc1Cl",
    },
    "zwitterion": {
        "Gabapentin": "[NH3+]CC1(CC(=O)[O-])CCCCC1",
        "Pregabalin": "CC(C)CC(C[NH3+])CC(=O)[O-]",
        "Levodopa": "[NH3+][C@@H](Cc1ccc(O)c(O)c1)C(=O)[O-]",
        "Baclofen": "[NH3+]CC(c1ccc(Cl)cc1)CC(=O)[O-]",
        "Tranexamic acid": "[NH3+]CC1CCC(C(=O)[O-])CC1",
        "Vigabatrin": "C=CC([NH3+])CCC(=O)[O-]",
        "Levocarnitine": "C[N+](C)(C)CC(O)CC(=O)[O-]",
    },
}


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Warnings:
    def __init__(self):
        self.messages = []

    def warning(self, message):
        self.messages.append(message)


def uma(folder):
    from ase import Atoms
    from fairchem.core.units.mlip_unit.api.inference import validate_uma_atoms_data
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors

    def validate(atoms, **kwargs):
        probe = atoms.copy()
        probe.info.update(kwargs)
        log = Warnings()
        try:
            validate_uma_atoms_data(probe, "omol", logger=log)
        except (TypeError, ValueError) as exc:
            return dict(accepted=False, exception=type(exc).__name__, warnings=len(log.messages))
        z = int(probe.numbers.sum())
        q, s = int(probe.info["charge"]), int(probe.info["spin"])
        return dict(accepted=True, charge=q, spin=s, warnings=len(log.messages),
                    initial_charge_after=int(probe.get_initial_charges().sum()),
                    parity_ok=(z-q) % 2 == (s-1) % 2, positive_spin=s >= 1)

    records, groups = [], {}
    for group, drugs in PANEL.items():
        for name, smi in drugs.items():
            mol = Chem.AddHs(Chem.MolFromSmiles(smi))
            nums = [a.GetAtomicNum() for a in mol.GetAtoms()]
            charges = [a.GetFormalCharge() for a in mol.GetAtoms()]
            q = sum(charges)
            assert q == (0 if group in ("neutral", "zwitterion") else int(group))
            assert (sum(nums)-q) % 2 == 0
            assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            if group == "zwitterion":
                assert min(charges) < 0 < max(charges)
            atoms = Atoms(numbers=nums)
            atoms.set_initial_charges(charges)
            assert not atoms.info
            default = validate(atoms)
            record = dict(name=name, charge_class=group, smiles=smi,
                          formula=rdMolDescriptors.CalcMolFormula(mol), n_atoms=len(nums),
                          Z_sum=sum(nums), reference_charge=q, electrons=sum(nums)-q,
                          nonzero_formal_charges=[[i,c] for i,c in enumerate(charges) if c],
                          initial_only=default, explicit_singlet=validate(atoms,charge=q,spin=1),
                          spin_zero=validate(atoms,charge=q,spin=0),
                          wrong_parity=validate(atoms,charge=q,spin=2),
                          invalid_range=validate(atoms,charge=q,spin=-1))
            records.append(record)
    assert len(records) == len({r["name"] for r in records}) == 50
    for group in list(PANEL) + ["all"]:
        rows = [r for r in records if group == "all" or r["charge_class"] == group]
        counts = Counter()
        for r in rows:
            d = r["initial_only"]
            assert d["accepted"]
            counts.update(dict(
                wrong_charge=int(d["charge"] != r["reference_charge"]),
                parity_failure=int(not d["parity_ok"]),
                accepted_spin_zero=int(r["spin_zero"]["accepted"]),
                accepted_wrong_parity=int(r["wrong_parity"]["accepted"]),
                correct_explicit_singlet=int(r["explicit_singlet"]["accepted"] and
                    r["explicit_singlet"]["charge"] == r["reference_charge"] and
                    r["explicit_singlet"]["spin"] == 1),
                rejected_negative_spin=int(not r["invalid_range"]["accepted"]),
                warned=int(d["warnings"] > 0)))
        groups[group] = dict(n=len(rows), counts=dict(counts),
                             fractions={k: v/len(rows) for k,v in counts.items()})
    example = Warnings()
    validate_uma_atoms_data(Atoms("H2O"), "omol", logger=example)
    write(folder/"uma.json", dict(
        versions={k: version(k) for k in ("fairchem-core","ase","rdkit")},
        task="omol", target_pH=7.4,
        scope="Manually assigned plausible pH 7.4 microstates, one per compound. "
              "No pKa inference, population weighting or model inference. Counterions omitted. "
              "A resonance-form nitro group is neutral, not a separate pair of acid/base sites. "
              "Coordinates unused. Spin is multiplicity. Atom indices are zero-based after AddHs.",
        missing_info_warnings=example.messages, by_class=groups, drugs=records))
    print(groups["all"], flush=True)
    smi = "CC(=O)Oc1ccccc1C(=O)O"
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    params = AllChem.ETKDGv3()
    params.randomSeed = 2244
    assert AllChem.EmbedMolecule(mol, params) == 0
    assert AllChem.MMFFOptimizeMolecule(mol, maxIters=1000) == 0
    geometry = [[a.GetSymbol(), xyz] for a,xyz in zip(
        mol.GetAtoms(), mol.GetConformer().GetPositions().tolist())]
    write(folder/"aspirin.json", dict(name="Aspirin", smiles=smi, geometry_A=geometry,
          preparation="RDKit AddHs, ETKDGv3 seed 2244, MMFF94. Neutral closed shell."))


def single_point(folder, backend):
    import numpy as np
    import pyscf
    from pyscf import gto
    if backend == "gpu":
        import cupy
        import gpu4pyscf
        from gpu4pyscf.dft import rks
        sync = cupy.cuda.runtime.deviceSynchronize
        extra = dict(gpu4pyscf=gpu4pyscf.__version__, cupy=cupy.__version__,
                     device=cupy.cuda.runtime.getDeviceProperties(0)["name"].decode())
    else:
        from pyscf.dft import rks
        sync = lambda: None
        extra = {}
    spec = json.loads((folder/"aspirin.json").read_text())
    params = dict(xc="b3lyp", basis="6-31g*", auxbasis="def2-universal-jkfit",
                  grid_level=2, conv_tol=1e-10, charge=0, spin_2S=0,
                  grid_response=False, unit="Angstrom")
    mol = gto.M(atom=spec["geometry_A"], basis=params["basis"], unit=params["unit"],
                charge=params["charge"], spin=params["spin_2S"], verbose=0)
    mf = rks.RKS(mol, xc=params["xc"]).density_fit(auxbasis=params["auxbasis"])
    mf.grids.level = params["grid_level"]
    mf.conv_tol = params["conv_tol"]
    mf.chkfile = None
    sync()
    t0 = time.perf_counter()
    energy = float(mf.kernel())
    sync()
    t1 = time.perf_counter()
    assert mf.converged
    grad_method = mf.nuc_grad_method()
    grad_method.grid_response = params["grid_response"]
    grad = grad_method.kernel()
    sync()
    t2 = time.perf_counter()
    if hasattr(grad, "get"):
        grad = grad.get()
    assert grad.dtype == np.float64 and mf.mo_coeff.dtype == np.float64
    assert np.isfinite(grad).all() and np.isfinite(energy)
    result = dict(backend=backend, pyscf=pyscf.__version__, numpy=np.__version__, **extra,
                  parameters=params, geometry_sha256=digest(folder/"aspirin.json"),
                  scf_s=t1-t0, gradient_s=t2-t1, converged=bool(mf.converged),
                  cycles=int(mf.cycles), atoms=mol.natm, aos=mol.nao_nr(),
                  grid_points=len(mf.grids.weights), threads=pyscf.lib.num_threads(),
                  mo_coeff_dtype=str(mf.mo_coeff.dtype), gradient_dtype=str(grad.dtype),
                  energy_Eh=energy, gradient_Eh_bohr=grad.tolist())
    write(folder/f"aspirin_{backend}.json", result)
    print(backend, result["energy_Eh"], result["scf_s"], result["gradient_s"], flush=True)


def public_tables(tier):
    def read(name):
        with (tier/name).open() as source:
            return list(csv.DictReader(source))
    parity = read("qm_parity.csv")
    summary = [r for r in read("summary.csv") if r["series"] == "qm"]
    assert len(summary) == 8 and len(parity) == 12
    def stats(values):
        x = list(values)
        return dict(min=min(x), median=statistics.median(x), max=max(x))
    def describe(rows):
        result = dict(n=len(rows), passed=sum(r["check"] == "True" for r in rows))
        for key in ("dE_Eh","max_component_Eh_bohr","max_vector_Eh_bohr",
                    "rms_component_Eh_bohr","scf_speedup","gradient_speedup"):
            result[key] = stats(float(r[key]) for r in rows)
        result["abs_dE_Eh"] = stats(abs(float(r["dE_Eh"])) for r in rows)
        result["above_2e_10_Eh"] = sum(abs(float(r["dE_Eh"])) > 2e-10 for r in rows)
        return result
    cases = {}
    for case in sorted({r["case"] for r in parity}):
        rows = [r for r in parity if r["case"] == case]
        assert sorted(int(r["rep"]) for r in rows) == [0,1,2]
        timings = {r["variant"]: {k:float(r[k]) for k in
                   ("scf_s","gradient_s","seconds","rate","cycles")} for r in summary
                   if r["case"] == case}
        x = next(r for r in summary if r["case"] == case and r["variant"] == "gpu")
        cases[case] = dict(parity=describe(rows),timings=timings,
                           paired_total_speedup={k: float(x[k]) for k in
                           ("cpu_x","cpu_x_q1","cpu_x_q3")})
    assert len(cases) == 4
    return dict(sha256={n:digest(tier/n) for n in ("qm_parity.csv","summary.csv")},
                all_replicates=describe(parity), cases=cases,
                case_median_total_speedup=stats(
                    c["paired_total_speedup"]["cpu_x"] for c in cases.values()))


def merge(folder, tier):
    from math import sqrt
    def get(name):
        return json.loads((folder/(name+".json")).read_text())
    cpu, gpu = get("aspirin_cpu"), get("aspirin_gpu")
    assert cpu["geometry_sha256"] == gpu["geometry_sha256"] == digest(folder/"aspirin.json")
    assert cpu["parameters"] == gpu["parameters"]
    assert len(cpu["gradient_Eh_bohr"]) == len(gpu["gradient_Eh_bohr"]) == 21
    delta = [[a-b for a,b in zip(ga,gb)] for ga,gb in
             zip(gpu["gradient_Eh_bohr"],cpu["gradient_Eh_bohr"])]
    err = [x for row in delta for x in row]
    diff = dict(dE_Eh=gpu["energy_Eh"]-cpu["energy_Eh"],
                max_component_Eh_bohr=max(map(abs,err)),
                max_vector_Eh_bohr=max(sqrt(sum(x*x for x in row)) for row in delta),
                rms_component_Eh_bohr=sqrt(sum(x*x for x in err)/len(err)))
    write(folder/"w3_fairchem_uma_50drugs_and_qm.json", dict(
        uma=get("uma"), tier1_public_qm=public_tables(tier),
        aspirin_fp64=dict(geometry=get("aspirin"), cpu=cpu, gpu=gpu, gpu_minus_cpu=diff,
        scope="Independent single geometry. First-call timings include setup within each "
              "kernel call. Do not pool with paired public benchmark timings.")))
    print(diff)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("uma","cpu","gpu","tables","merge"))
    parser.add_argument("--folder", default=Path("."), type=Path)
    parser.add_argument("--tier", default=Path("evidence/tier1_public"), type=Path)
    args = parser.parse_args()
    if args.stage == "uma":
        uma(args.folder)
    elif args.stage in ("cpu","gpu"):
        single_point(args.folder, args.stage)
    elif args.stage == "tables":
        print(json.dumps(public_tables(args.tier),indent=2))
    else:
        merge(args.folder,args.tier)
