"""Coordinate witnesses independent of the labels assigned to each prediction.

Use the signed volume (tetrahedron) or projected substituent angle (double bond)
relative to the same selected compound in S1. The rank decisions never use this table.
"""

from pathlib import Path as P
import argparse, csv, json, io
from zipfile import ZipFile
import numpy as np
from rdkit import Chem
from chemistry import probe, recover, aligned, labels


def sites(ref):
    for label, expected in labels(ref).items():
        i = int(label[1:])
        if label.startswith("a"):
            neighbours = [a.GetIdx() for a in ref.GetAtomWithIdx(i).GetNeighbors()]
            assert len(neighbours) in (3, 4)
            if len(neighbours) == 3:
                neighbours.append(i)
            yield label, expected, neighbours, "signed_six_volume_A3"
        else:
            b = ref.GetBondWithIdx(i)
            left, right = b.GetStereoAtoms()
            yield label, expected, [left, b.GetBeginAtomIdx(), b.GetEndAtomIdx(), right], "angle_degrees"


def metric(points, kind):
    a, b, c, d = points.astype(np.float64)
    if kind == "signed_six_volume_A3":
        v = (a - d) @ np.cross(b - d, c - d)
        return v, v > 0
    x = c - b
    x /= np.linalg.norm(x)
    u = (a - b) - ((a - b) @ x) * x
    v = (d - c) - ((d - c) @ x) * x
    cosine = (u @ v) / (np.linalg.norm(u) * np.linalg.norm(v))
    assert np.isfinite(cosine)
    return np.degrees(np.arccos(np.clip(cosine, -1, 1))), cosine > 0


def rows_for(t, raw, positions, sm, sid, active):
    ref = Chem.MolFromSmiles(sm)
    base = aligned(ref, recover(raw.decode()))
    assert not probe(ref, base)[1]["stereo_error"]
    for phase, xyz in positions.items():
        info = t["structure" if phase == "initial" else phase]
        for index, coords in enumerate(xyz):
            points = coords[info["ligand_indices"]]
            audit = info["initial_probe"] if phase == "initial" else info["probes"][index]
            for label, parent, ix, kind in sites(ref):
                before, orient = metric(base[ix], kind)
                after, new = metric(points[ix], kind)
                start = audit["expected"].get(label)
                end = audit["observed"].get(label)
                changed = orient != new
                yield dict(
                    job=t["job"],
                    id=t["id"],
                    sid=sid,
                    active=active,
                    cycle=t["cycle"],
                    phase=phase,
                    draw=index,
                    selected_in_phase=phase != "initial" and index == info["selected"],
                    PB_dock=t["initial_PB"] if phase == "initial" else info["pb"][index]["dock_pass"],
                    used_for_score=index == info["selected"]
                    and phase == ("affinity" if t["stack"] == "A" else "structure"),
                    site=label,
                    parent_label=parent,
                    model_label=start,
                    observed_label=end,
                    mapped_atoms_zero_based=" ".join(map(str, ix)),
                    metric=kind,
                    S1_value=f"{before:.5f}",
                    prediction_value=f"{after:.5f}",
                    orientation_reversed=bool(changed),
                    label_inverted=bool({start, end} in ({"R", "S"}, {"E", "Z"})),
                    label_lost=start is not None and end is None,
                )


def transferred_sites(root, rows, jobs=("A", "B", "C", "A_on_B", "C_on_B")):
    """Follow only requested, explicitly assigned sites. A diagnostic, independent of ranking."""
    with (
        ZipFile(root / "w12_observations.zip") as raw,
        ZipFile(root / "w12_shells.zip") as shells,
        ZipFile(root / "w12_pockets.zip") as pockets,
    ):
        for job in jobs:
            origin = job[-1]
            water = json.loads(raw.read("w12_s4_" + origin + ".json"))
            md = json.loads(raw.read("w12_s5_" + job + ".json"))
            records = {v["id"]: v for v in md["rows"]}
            assert list(records) == water["next_ids"]
            keys = water["input_ids"] if origin == job else list(records)
            cycles = {t["id"]: t["source_cycle"] for t in water["rows"]}
            for row in rows:
                k = row["id"]
                if (
                    row["job"] != origin
                    or k not in keys
                    or row["phase"] != "structure"
                    or int(row["cycle"]) != cycles[k]
                    or str(row["selected_in_phase"]) != "True"
                ):
                    continue
                kind = row["metric"]
                ix = list(map(int, row["mapped_atoms_zero_based"].split()))
                before = float(row["S1_value"])
                direction = before > 0 if kind == "signed_six_volume_A3" else before < 90
                with np.load(io.BytesIO(shells.read(f"{origin}/{k}.npz")), allow_pickle=False) as f:
                    model = f["xyz"].astype(np.float64 if origin == "B" else np.float32)
                    value, side = metric(model[ix], kind)
                info = dict(
                    job=job,
                    origin=origin,
                    id=k,
                    sid=row["sid"],
                    active=row["active"],
                    site=row["site"],
                    parent_label=row["parent_label"],
                    S3_label=row["observed_label"],
                    mapped_atoms_zero_based=row["mapped_atoms_zero_based"],
                    metric=kind,
                    S1_value=row["S1_value"],
                    S3_value=row["prediction_value"],
                    S4_value=f"{value:.5f}",
                    S4_reversed=int(direction != side),
                    advanced=int(k in records),
                )
                if k in records:
                    tr = records[k]["trajectory"]
                    with np.load(
                        io.BytesIO(pockets.read(f"{job}/{k}/md_pocket.npz")), allow_pickle=False
                    ) as f:
                        coords = f["imaged"][:, f["heavy_ligand"][ix], :]
                    t0, _ = metric(coords[0], kind)
                    production = [
                        metric(x, kind)
                        for frame, x in zip(tr["frames"], coords, strict=True)
                        if frame["production"]
                    ]
                    values, orient = zip(*production)
                    assert len(orient) == 100
                    info.update(
                        S5_t0=f"{t0:.5f}",
                        S5_min=f"{min(values):.5f}",
                        S5_median=f"{np.median(values):.5f}",
                        S5_max=f"{max(values):.5f}",
                        S5_n=len(values),
                        S5_reversed_frames=sum(int(d != direction) for d in orient),
                        S5_stable_frames=tr[tr["decision"]]["stable_frames"],
                    )
                yield info


def write_transfers(root, rows, save):
    records = list(transferred_sites(root, rows))
    s = io.StringIO()
    names = list(dict.fromkeys(k for v in records for k in v))
    writer = csv.DictWriter(s, fieldnames=names, lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    output = root / "w12_stereo_transfers.csv"
    if save:
        output.write_text(s.getvalue())
    else:
        assert output.read_text() == s.getvalue()
    print(len(records), "assigned site paths through explicit water and, if selected, MD")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=P, default=P(__file__).resolve().parents[1])
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    root = args.directory
    if not __debug__:
        parser.error("Keep assertions enabled.")
    panel = {r["id"]: r for r in csv.DictReader((root / "w12_cohort_120.csv").open())}
    rows = []
    with (
        ZipFile(root / "w12_observations.zip") as raw,
        ZipFile(root / "w12_screen.zip") as screen,
        ZipFile(root / "w12_folds.zip") as folds,
    ):
        checks = {
            (v["id"], v["cycle"]): v["pb"]["dock_pass"]
            for v in json.loads(raw.read("w12_initial_dock.json"))
        }
        for job in ["A", "B", "C", "A_common"]:
            data = json.loads(raw.read("w12_s3_" + job + ".json"))
            for t in data["attempts"]:
                k = t["id"]
                r = panel[k]
                if job == "C":
                    t["initial_PB"] = checks[k, t["cycle"]]
                first = screen.read("s1/" + data["S2"] + "1/poses/" + k + ".pdbqt")
                phases = ["initial"] if t["structure"]["retry"] else []
                path = f"{job}/round{t['cycle']}/{k}/"
                co = {
                    key: np.load(io.BytesIO(folds.read(path + key + ".npy")), allow_pickle=False)
                    for key in phases + ["structure", "affinity"]
                }
                if "initial" in co:
                    co["initial"] = co["initial"][None]
                rows.extend(rows_for(t, first, co, r["smiles_pH74"], r["sid"], r["active"]))
    write_transfers(root, rows, args.save)
    s = io.StringIO()
    w = csv.DictWriter(s, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    out = root / "w12_stereo_witnesses.csv"
    if args.save:
        out.write_text(s.getvalue())
    else:
        assert out.read_text() == s.getvalue()
    print(
        len(rows),
        "witnesses,",
        sum(r["orientation_reversed"] for r in rows),
        "orientation changes,",
        sum(r["orientation_reversed"] != r["label_inverted"] for r in rows),
        "geometric vs CIP disagreements",
    )


if __name__ == "__main__":
    main()
