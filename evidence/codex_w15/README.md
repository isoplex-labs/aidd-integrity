# W15 — Multi-Architecture Cross-Hardware Verification (Phase 1: Turing `sm_75` × CPU × Blackwell `sm_120`)

[Dossier](../../dossiers/W15_cross_hardware_verification.md) · [Embargoed MRE](../../upstream_disclosures/MRE-W15_cross_hardware_replay.py) · [Table 15](../tables/TABLE_15_W15_CROSS_HARDWARE.md)

W15 extends the frozen Blackwell (`RTX PRO 5000 72GB Blackwell`, `sm_120`) reference base (`W3`, `W4`, `W6`, `W11`, `W13`) with matched-version, architecture-agnostic verification scripts executed on a second NVIDIA generation (`Tesla T4`, Turing `sm_75`, `15,360 MiB`, driver `580.82.07`, CUDA `13.0`, NVML power readable) plus local CPU references and a PyTorch version-delta arm (`torch 2.14.1+cu130` / `triton 3.8.0` alongside version-matched `torch 2.11.0+cu128` / `triton 3.6.0`).

| Path | Contents |
|---|---|
| `w15_summary_cross_hardware.json` | Unified cross-architecture comparator output (`w15a_inductor`, `w15a_mlip`, `w15b_boltz`, `w15c_openmm`, `w15c_qm`) comparing `t4_sm75` directly against frozen Blackwell (`sm_120`) artifacts; schema accepts Phase 2 (`l4_sm89`, `a100_sm80`, `h100_sm90`) drop-in directories |
| `t4_sm75/fp_t4_*.json` | Full hardware, driver, CUDA, package, and NVML fingerprints across system Python `3.13.18` and five isolated Python `3.12.16` environments (`mlip`, `omol`, `qm`, `md`, `boltz`) |
| `t4_sm75/w15a_inductor_t4_torch211.json` | W3 20-pair single- vs dual-slot Inductor modular non-cancellation replay on `T4 sm_75` with version-matched `torch 2.11.0+cu128` / `triton 3.6.0` |
| `t4_sm75/w15a_inductor_t4_torch214.json` | Same 20-pair Inductor test on `T4 sm_75` with newer `torch 2.14.1+cu130` / `triton 3.8.0` (confirms masked `tl.atomic_add(..., xmask)` fix) |
| `t4_sm75/w15a_mace_off_t4.json` | 48 W13 unseen ladder geometries (`47–2,199` atoms) × `fp64`, `fp32_raw`, `fp16_raw`, `bf16_raw` on `MACE-OFF23 small` |
| `t4_sm75/w15a_aimnet2_t4.json` | Same 48 geometries × `fp64`, `fp32_native`, `fp16_autocast`, `bf16_autocast` on `AIMNet2 0.2.6` |
| `t4_sm75/w15a_mace_omol_t4.json` | Same 48 geometries × `fp64`, `fp32_raw`, `fp32_default`, `fp16_raw`, `bf16_raw` on `MACE-OMOL-0 XL` (`0.3.18@79e484a`) |
| `t4_sm75/w15b_boltz/boltz_fp32_12011/*.json` | All `15/15` W11 multi-chain complexes (`242–521` residues, `seed=12011`, `200` steps, `3` cycles, `3` samples) with float32 coordinates (base64), SHA-256 digests, RNG hashes, peak memory, and NVML energy |
| `t4_sm75/w15c_openmm_1ubq_t4.json` & `*_trace.csv` | Byte-identical W4 `1UBQ` system XML (`5f52bf0a25ea...`) & post-equilibration starts × `single`/`mixed` (`50k` steps) and `double` (`10k` steps) × `3` replicates |
| `t4_sm75/w15c_gpu4pyscf_t4.json` | 10-pair `B3LYP/6-31G*` DF4 GPU timing (plus 3 local 2-vCPU CPU pairs) and 24 isolated-process CuPy stream safety tests (`Fluorouracil`, `Aspirin`) |
| `replay/*.py` | Reusable, architecture-agnostic Phase 1 / Phase 2 runner and offline comparator scripts |
| `SHA256SUMS` | SHA-256 integrity manifest covering every file under `evidence/codex_w15/` |

## Scope & Phase 2 Status

- **Completed (Phase 1)**: Turing `sm_75` (`Tesla T4`, `15 GB`, software-version parity across all 5 core venvs) × local CPU × frozen Blackwell `sm_120` (`W3`, `W4`, `W6`, `W11`, `W13`).
- **Deferred (Phase 2)**: Cloud high-tier GPUs (`L4 sm_89`, `A100 sm_80`, `H100 sm_90`) returned persistent HTTP `503 Service Unavailable` backend allocation errors during both initial and follow-up single low-frequency probes (without retry loops). Native `BF16` Tensor Core sweeps, native `FP8` tail-collapse cross-GPU comparison (`H100` vs `L4` vs `Blackwell`), and `sm_80+` `cuEquivariance` `L=100->101` checks remain reserved for Phase 2 once those tiers allocate cleanly.
- **Note on `feature_sha256` & `E0` extraction**: In Phase 1, `Boltz-2` `atom_keys_sha256` matches W11 `15/15` byte-for-byte; `feature_sha256` differed purely because the Phase 1 serializer used a list rather than W11's dict representation (aligned in `replay/w15_b_boltz2_crosshw.py` for Phase 2). In `MACE-OFF23` `fp32_raw`, reading `E0` after `default_dtype="float32"` casts `atomic_energies_fn` introduced `0.372 kcal/mol` drift at `2,147` atoms; reconstructing with the true un-narrowed FP64 checkpoint `E0` (stored in the `fp64` pass and now read pre-cast in `replay/w15_a_mlip_and_inductor.py`) restores `0.00944 kcal/mol` max error (`0/48` breaches).
