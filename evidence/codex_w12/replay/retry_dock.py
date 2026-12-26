"""Score the discarded initial C structures with the same dock panel, outside the decision pipeline."""

import json
from pathlib import Path as P
import numpy as np
import pandas as pd
from rdkit import Chem
from posebusters import PoseBusters
from inspect_fold import protein_block
from chemistry import digest, probe


def main():
    panel = PoseBusters(config="dock")
    result = []
    for record in json.loads(P("out/w12_s3_C.json").read_text())["attempts"]:
        k = record["id"]
        stage = record["structure"]
        if stage["retry"]:
            folder = P("work/s3/C") / ("round" + str(record["cycle"]))
            raw = folder / "batch/boltz_results_inputs/predictions" / k / f"pre_affinity_{k}.npz"
            with np.load(raw, allow_pickle=False) as data:
                rec = {field: data[field] for field in ("atoms", "residues")}
            x = np.load(folder / "traces" / k / "initial.npy", allow_pickle=False)
            assert digest(x.tobytes()) == stage["initial_xyz_sha256"]
            graph = Chem.MolFromMolBlock(record["ligand"]["ordered_molblock"], removeHs=False)
            mol, checks = probe(graph, x[stage["ligand_indices"]])
            assert checks["changes"] == stage["initial_probe"]["changes"]
            text, ca = protein_block(rec, x, list(range(len(x))))
            assert len(ca) == 1036
            protein = Chem.MolFromPDBBlock(text, sanitize=False, removeHs=False, proximityBonding=False)
            table = panel.bust(mol_pred=Chem.Mol(mol), mol_cond=protein)
            assert len(table) == 1 and table.shape[1] > 0
            tests = {str(a): None if pd.isna(b) else bool(b) for a, b in table.iloc[0].items()}
            pb = dict(tests=tests, dock_pass=all(v is True for v in tests.values()))
        else:
            pb = stage["pb"][0]
        result.append(
            dict(
                id=k,
                cycle=record["cycle"],
                retry=stage["retry"],
                draw=stage["initial_xyz_sha256"],
                pb=pb,
            )
        )
    P("out/w12_initial_dock.json").write_text(json.dumps(result, indent=2))
    print(
        "initial PB passed",
        sum(t["pb"]["dock_pass"] for t in result),
        "of",
        len(result),
        "retried and passed",
        sum(t["retry"] and t["pb"]["dock_pass"] for t in result),
    )


if __name__ == "__main__":
    main()
