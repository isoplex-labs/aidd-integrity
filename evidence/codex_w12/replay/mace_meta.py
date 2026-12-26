"""Pin the OMOL checkpoint, FP64 element references and solvent data."""

import numpy as np, json, os, hashlib
from pathlib import Path as P
from mace.calculators import mace_omol
from importlib.metadata import version

path = P(os.environ["MACE_MODEL"])
sha = hashlib.sha256(path.read_bytes()).hexdigest()
assert sha == "9b64b4fd5153ca578c694abc57806d8111050de6ff652e695c9b525bc4d36469"
m = mace_omol(model=str(path), device="cpu", return_raw_model=True)
z = m.atomic_numbers.cpu().numpy()
v = m.atomic_energies_fn.atomic_energies.detach().cpu().numpy()
assert (
    v.dtype == np.float64 and v.shape == (1, len(z)) and np.array_equal(v, v.astype("f4").astype("f8"))
)
header = dict(
    checkpoint_sha256=sha,
    n_atoms=len(z),
    e0={str(int(i)): float(t) for i, t in zip(z, v[0])},
    versions={
        k: version(k) for k in ("mace-torch", "ase", "torch", "cuequivariance", "cuequivariance-torch")
    },
    tip3p_sha256=hashlib.sha256(P("raw/tip3p.pdb").read_bytes()).hexdigest(),
)
P("out/w12_mace_meta.json").write_text(json.dumps(header, indent=2))
print("reference", len(z), header["versions"])
