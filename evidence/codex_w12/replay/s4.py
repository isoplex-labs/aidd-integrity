"""Single-point ligand-water interaction on unrelaxed, explicit 300-water shells. No protein binding claim."""

import csv, os, json, time, sys
from pathlib import Path as P
import numpy as np
from scipy.spatial import cKDTree
from rdkit import Chem
from ase import Atoms
from chemistry import digest

K = 23.06054783061903


def read(p):
    return json.loads(P(p).read_bytes())


def write(p, v):
    P(p).write_text(json.dumps(v, indent=2, allow_nan=False))


def geometry(a):
    return digest(a.numbers.astype("<i4").tobytes() + a.positions.astype("<f8").tobytes())


def solvate(lig):
    """Rotate and translate a cofold rigidly into a reproducible ligand frame and select intact waters."""
    x = np.asarray(lig.GetConformer().GetPositions(), dtype=float)
    num = np.array([a.GetAtomicNum() for a in lig.GetAtoms()])
    q = np.array([a.GetFormalCharge() for a in lig.GetAtoms()])
    heavy = num > 1
    y = x[heavy]
    # Three atom indices define the common local frame. Fixed selection rule is independent of scores.
    center = y.mean(0)
    i0 = 0
    i1 = int(np.argmax(np.linalg.norm(y - y[i0], axis=1)))
    a = y[i1] - y[i0]
    a /= np.linalg.norm(a)
    transverse = y - y[i0] - np.outer((y - y[i0]) @ a, a)
    i2 = int(np.argmax(np.linalg.norm(transverse, axis=1)))
    b = transverse[i2] / np.linalg.norm(transverse[i2])
    R = np.stack([a, b, np.cross(a, b)], axis=1)
    assert abs(np.linalg.det(R) - 1) < 1e-10
    pos = (x - center) @ R
    drug = Atoms(numbers=num, positions=pos)
    raw = P("raw/tip3p.pdb").read_text().splitlines()
    coords = np.asarray(
        [[float(l[j : j + 8]) for j in (30, 38, 46)] for l in raw if l.startswith("ATOM")]
    )
    assert len(coords) % 3 == 0
    w = coords.reshape(-1, 3, 3)
    lengths = np.linalg.norm(w[:, 1:] - w[:, 0:1], axis=2)
    assert 0.90 < lengths.min() and lengths.max() < 1.02
    box = np.asarray([float(v) for v in next(l for l in raw if l.startswith("CRYST1")).split()[1:4]])
    assert np.array_equal(box, [30.0] * 3)
    w -= box / 2
    shifts = (np.indices((3, 3, 3)).reshape(3, -1).T - 1) * box
    water = (w[None] + shifts[:, None, None, :]).reshape(-1, 3, 3)
    ij = cKDTree(pos[heavy]).query(water)[0]
    ih = cKDTree(pos[~heavy]).query(water)[0]
    keep = (
        (ij[:, 0] >= 2.90)
        & (ih[:, 0] >= 2.15)
        & (ij[:, 1:].min(axis=1) >= 1.85)
        & (ih[:, 1:].min(axis=1) >= 1.55)
    )
    selected = np.flatnonzero(keep)[np.argsort(ij[keep, 0], kind="stable")[:300]]
    assert len(selected) == 300
    waters = water[selected]
    min_oo = float(cKDTree(waters[:, 0]).query(waters[:, 0], k=2)[0][:, 1].min())
    assert min_oo > 2.2
    bath = Atoms(numbers=[8, 1, 1] * 300, positions=waters.reshape(-1, 3))
    drug.set_initial_charges(q)
    bath.set_initial_charges(np.zeros(900))
    combo = drug + bath
    meta = dict(
        rotation=R.tolist(),
        translation=center.tolist(),
        frame_atoms=[i0, i1, i2],
        selected_tip3p=selected.tolist(),
        waters=300,
        total_atoms=len(combo),
        n_ligand=len(drug),
        min_OO_A=min_oo,
        min_oxygen_ligand_heavy_A=float(ij[selected, 0].min()),
        max_oxygen_ligand_heavy_A=float(ij[selected, 0].max()),
        geometry_sha256=geometry(combo),
    )
    return (combo, bath, drug), meta


def save(path, atoms):
    np.savez_compressed(
        path,
        z=atoms.numbers.astype("<i4"),
        xyz=atoms.positions.astype("<f8"),
        charges=atoms.get_initial_charges().astype("<i2"),
    )


def load(path, n):
    a = np.load(path)
    combo = Atoms(numbers=a["z"], positions=a["xyz"])
    combo.set_initial_charges(a["charges"])
    return combo, combo[n:], combo[:n]


class Model:
    def __init__(self, stack):
        from mace.calculators import mace_omol

        self.stack = stack
        self.header = read("out/w12_mace_meta.json")
        model = os.environ["MACE_MODEL"]
        assert digest(P(model).read_bytes()) == self.header["checkpoint_sha256"]
        assert digest(P("raw/tip3p.pdb").read_bytes()) == self.header["tip3p_sha256"]
        self.calc = mace_omol(
            model=model,
            device="cuda",
            default_dtype="float64" if stack == "B" else "float32",
            enable_cueq=stack != "B",
            compute_stress=False,
        )
        [m] = self.calc.models
        self.cueq = sorted(
            {type(t).__module__ for t in m.modules() if type(t).__module__.startswith("cuequivariance")}
        )
        assert bool(self.cueq) == (stack != "B") and list(m.heads) == ["omol"]
        self.table = np.full(128, np.nan)
        for k, v in self.header["e0"].items():
            self.table[int(k)] = v
        self.obs = {}

        def actual_input(module, args):
            data = args[0]
            self.obs["charge"] = int(data["total_charge"].item())
            self.obs["spin"] = int(data["total_spin"].item())
            self.obs["coordinates"] = data["positions"].detach().cpu().numpy().copy()
            self.obs["edges"] = int(data["edge_index"].shape[1])
            if self.stack != "A":
                assert self.obs["spin"] == 1 and self.obs["charge"] == self.obs["expected"]

        m.register_forward_pre_hook(actual_input)

        def capture(name):
            def hook(module, args, out):
                self.obs[name] = out.detach().reshape(-1)

            return hook

        def dtype(module, args, out):
            self.obs["dtype"] = str(out["energy"].dtype)

        m.embedding_readout.register_forward_hook(capture("embedding"))
        m.scale_shift.register_forward_hook(capture("interaction"))
        m.register_forward_hook(dtype)

    def component(self, a, q, save_path):
        self.obs.clear()
        a.info = {} if self.stack == "A" else {"charge": q, "spin": 1}
        ne = int(a.numbers.sum()) - q
        assert ne % 2 == 0 and int(round(a.get_initial_charges().sum())) == q
        self.obs["expected"] = q
        self.calc.calculate(a, ["energy", "forces"])
        effective, spin = self.obs["charge"], self.obs["spin"]
        assert spin == 1 and effective == (0 if self.stack == "A" else q)
        observed = self.obs["coordinates"]
        err = float(np.max(np.abs(observed - a.positions)))
        assert err < 3.0e-6 and observed.shape == a.positions.shape
        assert np.isfinite(self.calc.results["forces"]).all()
        raw = float(self.calc.results["energy"])
        E0 = float(self.table[a.numbers].sum(dtype=np.float64))
        emb = self.obs["embedding"].cpu().numpy()
        inter = self.obs["interaction"].cpu().numpy()
        assert len(emb) == len(a) == len(inter)
        sums = [E0, float(emb.sum(dtype=np.float64)), float(inter.sum(dtype=np.float64))]
        corrected = sum(sums)
        assert np.isfinite([corrected, raw]).all()
        if self.stack == "B":
            assert self.obs["dtype"] == "torch.float64" and abs(corrected - raw) < 1.0e-7
        else:
            assert self.obs["dtype"] == "torch.float32"
        np.savez_compressed(save_path, embedding=emb, interaction=inter)
        return dict(
            input_max_abs_A=err,
            input_positions_sha256=digest(observed.tobytes()),
            edges=self.obs["edges"],
            node_sha256=digest(save_path.read_bytes()),
            accumulation_setting=str(self.calc.energy_accumulation_dtype),
            n_atoms=len(a),
            geometry_sha256=geometry(a),
            q_expected=q,
            q_effective=effective,
            spin_effective=spin,
            parity_ok=(int(a.numbers.sum()) - effective) % 2 == 0,
            dtype=self.obs["dtype"],
            reference_eV=sums[0],
            embedding_eV=sums[1],
            interaction_eV=sums[2],
            raw_eV=raw,
            fp64_readout_eV=corrected,
            used_eV=corrected if self.stack == "C" else raw,
        )


def calc(stack, origin, job):
    panel = {r["id"]: r for r in csv.DictReader(open("out/w12_cohort_120.csv"))}
    s3 = read("out/w12_s3_" + origin + ".json")
    ids = s3["next_ids"]
    assert len(ids) == len(set(ids)) == 12
    assert (
        stack in "ABC"
        and origin in "ABC"
        and job == (stack if stack == origin else stack + "_on_" + origin)
    )
    model = Model(stack)
    values = []
    folder = P("work/s4") / job
    folder.mkdir(exist_ok=False, parents=True)
    for k in ids:
        tick = time.monotonic()
        cycle = s3["chosen_cycle"][k]
        source = P("work/s3") / origin / f"round{cycle}" / "traces" / k
        a = read(source / "audit.json")
        assert a["eligible"] and a["id"] == k
        src = source / "lig.sdf"
        assert digest(src.read_bytes()) == a["ligand_sha256"]
        if stack == origin:
            lig = Chem.MolFromMolFile(str(src), removeHs=False)
            parts, meta = solvate(lig)
            save(folder / (k + ".npz"), parts[0])
        else:
            base = P("work/s4") / origin
            meta = read(base / (k + ".json"))["shell"]
            parts = load(base / (k + ".npz"), meta["n_ligand"])
            assert geometry(parts[0]) == meta["geometry_sha256"]
        q = int(panel[k]["charge_pH74"])
        terms = [
            model.component(v, charge, folder / (k + "_" + name + ".npz"))
            for v, charge, name in zip(parts, [q, 0, q], ["combo", "water", "drug"], strict=True)
        ]

        def interaction(field):
            return (terms[0][field] - terms[1][field] - terms[2][field]) * K

        value = dict(
            id=k,
            source_cycle=cycle,
            source_protein_sha256=a["protein_sha256"],
            source_ligand_sha256=a["ligand_sha256"],
            source_structure_sha256=a["structure"]["draw_sha256"][0],
            charge=q,
            shell=meta,
            terms=terms,
            score=interaction("used_eV"),
            raw=interaction("raw_eV"),
            corrected=interaction("fp64_readout_eV"),
            elapsed_s=time.monotonic() - tick,
        )
        print("W12", job, k, value["score"], value["elapsed_s"], flush=True)
        write(folder / (k + ".json"), value)
        values.append(value)
    queue = sorted(values, key=lambda v: (v["score"], v["id"]))
    for i, v in enumerate(queue, 1):
        v["rank"] = i
    write(
        f"out/w12_s4_{job}.json",
        dict(
            stack=stack,
            origin=origin,
            job=job,
            cueq=model.cueq,
            input_ids=ids,
            rows=values,
            kcal_per_eV=K,
            next_ids=[v["id"] for v in queue[:6]],
        ),
    )


if __name__ == "__main__":
    calc(*sys.argv[1:])
