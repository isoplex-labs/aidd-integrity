# W3 numerical evidence

Read the [dossier](../../dossiers/W3_mlip_qm_compiler_precision.md) for the conclusions, assumptions and controls. The scripts use public structures, a pre-existing trusted checkpoint and the archived [public tables](../tier1_public/). They do not download models.

| Evidence | Coverage |
|---|---|
| [Inductor carry test](w3_inductor_modular_noncancel.json) | Six operator and destination variants, exact input gradients, 20 host–guest pairs, calibration, generated Triton excerpts, shape controls and archived MACE comparisons |
| [OFF23 precision](w3_mace_off23_fp32_exhaustion_and_fix.json) | Loading matrix, original reference table, panel geometries by seed and digest, CPU controls, CUDA sweep, repeated readouts, NVE state, timing blocks and summary statistics |
| [NVE trace](w3_mace_off23_nve_trace.csv) | One starting row and 480 timed steps per variant, at 0.5 fs. Energies are eV per cluster. Time is fs and wall time is ms |
| [UMA and QM](w3_fairchem_uma_50drugs_and_qm.json) | All input microstates and validation outcomes, four archived public QM cases, and an independent aspirin geometry with both FP64 gradients |

## Reproduction

Run from the repository root. Set `ORG`, `MACE` and `QM` to Python executables in the matching environments, `MODEL` to the trusted MACE-OFF23 small checkpoint and `OUT` to a fresh output directory. For the crossover tests, `ORG_SITE` and `MACE_SITE` are their respective site-packages directories. The reference environments use Python 3.12.13. The outputs carry exact package versions. Do not apply full-object deserialization to an untrusted file.

| Executable | Key packages |
|---|---|
| `ORG` | PyTorch 2.11.0+cu128, Triton 3.6.0, e3nn 0.6.0, mace-torch 0.3.18, FairChem 881a9a2, ASE 3.30.0, RDKit 2026.9.3 |
| `MACE` | Same PyTorch, ASE and RDKit, e3nn 0.4.4, mace-torch 0.3.17, cuEquivariance 0.14.1 |
| `QM` | PySCF 2.15.1, GPU4PySCF 1.9.4, matching CuPy and CUDA libraries |

The first stage is CPU-only. Fresh processes matter because importing MACE can change the load environment.

```bash
set -eu
mkdir -p "$OUT"
I=upstream_disclosures/MRE-W3_inductor_modular_carry.py
M=upstream_disclosures/MRE-W3_mace_off23_fp64e0_fix.py
Q=upstream_disclosures/MRE-W3_uma_qm.py
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
(
  export CUDA_VISIBLE_DEVICES=""
  unset TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD TORCH_FORCE_WEIGHTS_ONLY_LOAD
  "$ORG" "$Q" uma --folder "$OUT"
  "$QM" "$Q" cpu --folder "$OUT"
  "$ORG" "$Q" tables
  "$ORG" "$M" load --model "$MODEL" --folder "$OUT"
  "$MACE" "$M" load --model "$MODEL" --folder "$OUT"
  "$ORG" "$M" cross --model "$MODEL" --folder "$OUT" --e3nn-site "$MACE_SITE"
  "$MACE" "$M" cross --model "$MODEL" --folder "$OUT" --e3nn-site "$ORG_SITE"
  TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 "$MACE" "$M" cpu --model "$MODEL" --folder "$OUT"
)
```

For the second stage expose only one authorized, idle CUDA device to each process. Set scratch and compiler caches to writable directories. The Inductor script creates an isolated cache under the Python temporary directory and reads generated Python Triton source only. The precision calculation requires its CPU artifacts.

```bash
export TORCHINDUCTOR_COMPILE_THREADS=1
"$ORG" "$I" --out "$OUT/w3_inductor_modular_noncancel.json"
TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 "$MACE" "$M" gpu --model "$MODEL" --folder "$OUT"
"$QM" "$Q" gpu --folder "$OUT"
```

Release the device when these processes finish. Complete the data joins on CPU.

```bash
"$ORG" "$I" --out "$OUT/w3_inductor_modular_noncancel.json" --attach-public evidence/tier1_public
"$ORG" "$Q" merge --folder "$OUT" --tier evidence/tier1_public
```

Pass `--restart evidence/codex_w3/w3_mace_off23_fp32_exhaustion_and_fix.json` to the MACE GPU stage to reuse the exact NVE initial positions and momenta. GPU reductions can vary between calls. Geometry digests use little-endian int32 atomic numbers followed by row-major little-endian float64 coordinates in Å. The trace digest is over the CSV bytes, including line endings.

## Reading the measurements

- In the compiler file, `extra` is compiled minus eager in units of a shift of one. `delta_phantom` is the residual after the two fragment terms are subtracted. The full integer grid is a mathematical count, separate from the 20 measured pairs.
- In the sweep, `error_kcal_mol` is the signed difference from eager FP64 for a frozen drug–water interaction. `hydrated` excludes the ten empty-solvent controls. `same_forward` compares two scalar readouts of one calculation, which avoids attributing independent reduction-order noise to the repair.
- In the trace, `same_frame_raw_eV` records the uncorrected scalar of the same forward pass. `same_frame_fp64_readout_eV` is the reconstruction from original atomic references and per-atom interactions. Neither alternate column changes the forces or trajectory. Step zero is untimed. A matched block contains ten consecutive steps for each method. Every six blocks cover all six execution orders. The resident-graph timing excludes neighbor generation, result transfers and integration.
- For OMol the tested spin field denotes multiplicity. PySCF uses twice the total spin. The aspirin check is a neutral singlet on its own geometry. Its cold timings are excluded from the archived paired speedups.

