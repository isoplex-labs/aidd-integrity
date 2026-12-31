# Disclosure Packet 03 — LAMMPS (`FEP` Soft-Core `r-RESPA`, Ewald Split & Class II `PairIJ` Restart)

- **Repository**: `https://github.com/lammps/lammps`
- **Verified Revision**: `2026-12` (`5cf3a5fda1a389d8aa91bad5f6abd753a84c89e1`)
- **Atlas IDs**: `NC-461` (`CRITICAL`, `C2/M07`), `NC-462` (`CRITICAL`, `C2/M07`), `NC-463` (`HIGH`, `C1/M03`)
- **Source Locations**: `src/FEP/pair_lj_cut_coul_long_soft.cpp:174-175, 484`; `src/FEP/pair_lj_class2_coul_cut_soft.cpp:484-485`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

Three silent alchemical free-energy defects in the `FEP` package exit cleanly (`exit 0`):

1. **`r-RESPA` 1–4 force doubling (`NC-461`)**: In `PairLJCutCoulLongSoft::compute_outer()`, `fpair = forcecoul + forcelj` omits multiplying `forcelj` by `factor_lj` (unlike Verlet line `161`, energy lines `505-507`, and virial line `528`), doubling 1–4 soft-core Lennard-Jones forces when `special_bonds lj 0 0 0.5`.
2. **Ewald splitting non-invariance at intermediate $\lambda$ (`NC-462`)**: `pair_lj_cut_coul_long_soft` evaluates real-space soft-core Coulomb as $Q\lambda^2\operatorname{erfc}(gr)/d$ while `kspace_style ewald/pppm` supplies unsoftened reciprocal charges, breaking real/reciprocal cancellation whenever $0 < \lambda < 1$.
3. **Class II `write_data pair ij` drops `cut_coul` (`NC-463`)**: `PairLJClass2CoulCutSoft::write_data_all()` writes only `cut_lj[i][j]`; on `read_data`, the single optional cutoff overwrites both `cut_lj` and `cut_coul`, silently zeroing all electrostatic interactions in $(r_{\text{LJ}}, r_{\text{coul}})$.

## Quantitative Verification

- **`NC-461`**: On a 4-site OPLS butane-like chain (`special_bonds lj/coul 0 0 0.5`, `r = 3.9 Å`, `λ = 0.8`), `r-RESPA` reports force `0.01028900` vs exact Verlet/finite-difference `0.00514450 kcal/mol/Å` (exact `2.000×`); across `16` seeds (`500 ps` Langevin at `300 K`), `λ = 1` *gauche* population shifts `-5.238 pp` (`95% CI [-5.615, -4.860]`) and TI `0→1` shifts `-0.06938 kcal/mol` (`[-0.07268, -0.06609]`) vs patched `r-RESPA`/Verlet agreement (`+0.00216 [-0.00031, 0.00463]`).
- **`NC-462`**: Switching `gewald` `0.36 → 0.48 Å^-1` at `λ = 0.5` shifts BAR free energy by **`-6.9017 kcal/mol`** (`[-6.9670, -6.8365]`; patched `+0.0026 kcal/mol`), while full `0 → 1` charging TI difference (`-0.258 [-1.895, 1.379]`) spans zero because both physical endpoints cancel.
- **`NC-463`**: Reloading `lj/class2/coul/cut/soft 2 0.5 10 8 12` via `write_data ... pair ij` drops Coulomb energy at `9–10 Å` from `-8.3421` to `0.0000 kcal/mol` (`TI 0→1` shift **`+8.31948 kcal/mol`**, `95% CI [8.31833, 8.32062]`).

## Minimal Verified Patch

```cpp
// 1) src/FEP/pair_lj_cut_coul_long_soft.cpp (compute_outer, line 484):
- fpair = (forcecoul + forcelj) * r2inv;
+ fpair = (forcecoul + factor_lj * forcelj) * r2inv;

// 2) src/FEP/pair_lj_class2_coul_cut_soft.cpp (write_data_all, lines 484-485):
- fprintf(fp, "%d %d %g %g %g %g\n", i, j, epsilon[i][j], sigma[i][j], lambda[i][j], cut_lj[i][j]);
+ fprintf(fp, "%d %d %g %g %g %g %g\n", i, j, epsilon[i][j], sigma[i][j], lambda[i][j], cut_lj[i][j], cut_coul[i][j]);
```

For `NC-462`, anchor the softened short-range envelope to a split-independent parameter $g_0$ (or evaluate $Q[\lambda^2/d - \operatorname{erf}(gr)/r]$ with consistent derivatives) so intermediate $\lambda$ states do not shift with `gewald`. **Offline pre-flight guard**: `aidd_integrity.audit_lammps_softcore_deck` (`aidd-integrity audit-lammps`).
