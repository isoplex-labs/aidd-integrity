# Disclosure Packet 14 — MLIP Ecosystems: MatterSim, Orb-models & NequIP

- **Repositories & Revisions**:
  - **MatterSim** (`https://github.com/microsoft/mattersim`): `1.3.1.dev3` (`65aab86a76f60bce5802f749ca99d5b0dab81a0c`) — `NC-496`, `NC-497` (`ISS-61`/`ISS-62` cross-ref `PR #200`/`#182`)
  - **Orb-models** (`https://github.com/orbital-materials/orb-models`): `0.3.2.dev` (`441d7686`) — `NC-484`, `NC-485`, `NC-486`
  - **NequIP** (`https://github.com/mir-group/nequip`): `0.19.3` (`d0175bde`) — `NC-477`, `NC-478`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests for `NC-496`, `NC-497`, `NC-484`, `NC-485`, `NC-486`, `NC-477`, `NC-478`.

## Summary & Quantitative Verification

1. **MatterSim threaded in-place mutation of caller `ASE Atoms` (`NC-496`) & single-worker path divergence (`NC-497`)**:
   - `src/mattersim/datasets/utils/build.py:90-107` copies structures on the serial path but passes original caller objects to `multithreading=1` workers, where `converter.py:181-218` mutates `pbc`, assigns a `26.2 Å` cell, and wraps coordinates in-place (stretching direct water `O–H` from `0.9576 Å` to **`25.9738 Å`**). On `128` conformers of `16` clinical amine drugs, exporting mutated coordinates to `MMFF94` flips lowest-energy conformer selection on **`15/16` drugs** (median intra-drug Spearman $\rho = -0.048$, mean selection penalty **`3.79 kcal/mol`**).
   - `build.py:117-159` under `multiprocessing=1` drops custom explicit targets and cutoffs (`-28.2 → -28.0 eV`, `16 → 30` edges).
   - **Minimal Fix**: Deep-copy caller `Atoms` in threaded `build_dataloader` and pass identical converter/target slices to worker processes.

2. **Orb-models SciPy skewed-cell missing periodic edges (`NC-484`) & calculator cache check (`NC-486`)**:
   - `orb_models/common/atoms/graph_featurization.py:125-155`: `knn_scipy` omits periodic lattice images under unimodular skewed bases (`208/2,496` edges lost on fcc Cu; `604/5,348` edges lost at shear `k = 4` on solvated peptide boxes, energy MAE `0.02425 eV`; note: default `knn_alchemi` passes cleanly with `0` missing edges, and official `OrbMol-v2` weights refresh state properly on `NC-486` while unconditioned/custom networks do not).
   - **Minimal Fix**: Compute image search bounds from reciprocal-lattice column norms $\lceil r_c \|(H^{-1})_{:,k}\|_2 \rceil$ or Niggli-reduce the basis; include `atoms.info` `charge`/`spin` keys in calculator state checks.

3. **NequIP Bohr `length_units_to_A` stress mismatch (`NC-477`) & stale `ASE` label ingestion (`NC-478`)**:
   - `nequip/integrations/ase.py:102-153`: Scales output forces by `1/L` and stress by `1/L^3` without rescaling input positions/cell by `1/L`, causing **`6.7×`** stress mismatch (`0.2861` vs `0.0424 eV/Å³`) under Bohr units.
   - `nequip/data/ase.py:81-89`: Reads `atoms.calc.results` without checking `atoms.calc.check_state(atoms)`; after `0.025 Å` coordinate perturbations across `128` drug conformers (`OrbMol-v2`), stale labels flip lowest-energy selection on **`8/16` drugs** (`MAE 0.938 eV`, `0.818 eV/Å`).
   - **Minimal Fix**: Rescale input positions/cell by `1/L` before neighbor construction and reject or recompute stale `atoms.calc` states via `check_state(atoms)`.
