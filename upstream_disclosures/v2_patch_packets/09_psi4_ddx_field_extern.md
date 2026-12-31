# Disclosure Packet 09 — Psi4 (DDX/COSMO Derivatives, Static-Field Hessian & Legacy `QMMMbohr/EXTERN`)

- **Repository**: `https://github.com/psi4/psi4`
- **Verified Revision**: `1.11` (`8c6431ac2436b03d8b22ca1b525e3799d021ed2b`)
- **Atlas IDs**: `NC-516` (`CRITICAL`, `C2/M06`), `NC-517` (`HIGH`, `C2/M06`), `NC-518` (`HIGH`, `C2/M06`), plus open-issue cross-reference `ISS-63` (`psi4/psi4#3589`)
- **Source Locations**: `psi4/driver/driver_util.py:489-512`; `psi4/driver/task_planner.py:130-131, 255-268`; `psi4/driver/procrouting/proc.py:1502-1511, 2020-2028, 2852-2904`; `psi4/driver/qmmm.py:133-193`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` open issues/PRs for `NC-516`, `NC-517`, `NC-518`; `ISS-63` (`external_potentials` analytic Hessian) is tracked in open issue `psi4/psi4#3589`.

## Summary

1. **DDX/COSMO solvation silently returns vacuum analytic derivatives (`NC-516`, `CRITICAL`)**: `driver_util.py` routes analytic gradients/Hessians to finite differences when `PCM` is enabled, but omits checking `core.get_option('SCF', 'DDX')`. Calling `psi4.gradient()` or `psi4.hessian()` with `ddx=True` executes vacuum SCF analytic derivatives without solvent-response terms.
2. **Static electric field (`perturb_h`) analytic Hessian omits field response (`NC-517`)**: While the analytic gradient under `perturb_h=True, perturb_with='dipole'` matches energy finite differences to `1.15e-11 Ha/bohr`, default `psi4.hessian()` omits dipole-field second-derivative response terms.
3. **Legacy `QMMMbohr` / global `EXTERN` silently computes vacuum energies (`NC-518`)**: Populating `QMMMbohr` and setting global `EXTERN` leaves `wfn.external_pot()` empty while returning vacuum energies and gradients (`exit 0`).

## Quantitative Verification (HF/STO-3G Water, 2nd center $x$-component)

| Case | Returned Default (`exit 0`) | Richardson FD Reference | Error | Verified Local Workaround |
| :--- | :---: | :---: | :---: | :--- |
| `NC-516` DDX/COSMO `G[1,0]` | `-0.00942929` Ha/a₀ | `-0.01134711` Ha/a₀ | **`+0.001918` Ha/a₀ (`+2.27 kcal/mol/Å`)** | Energy FD (`dertype='energy'`): `-1.75e-11` err |
| `NC-516` DDX/COSMO `H[3,3]` | `0.52241819` Ha/a₀² | `0.52138338` Ha/a₀² | **`+0.001035` Ha/a₀²** | 5-pt energy FD: `-1.58e-7` err |
| `NC-517` `perturb_h` `H[3,3]` | `0.52166090` Ha/a₀² | `0.51899118` Ha/a₀² | **`+0.002670` Ha/a₀²** | Analytic-gradient FD: `-2.29e-8` err |
| `NC-518` `QMMMbohr/EXTERN` `E` | `-74.9622007` Ha (vacuum) | `-74.9505415` Ha | **`+7.32 kcal/mol`** | Explicit `external_potentials=` kwarg: `0.0` err |
| `ISS-63` (`#3589`) `external_potentials` `H[3,3]` | `0.46435507` Ha/a₀² | `0.52527946` Ha/a₀² | **`-0.060924` Ha/a₀²** | Analytic-gradient FD: `+7.11e-8` err |

## Minimal Verified Patch Direction

1. In `psi4/driver/driver_util.py:489-512` and `task_planner.py`, treat `core.get_option('SCF', 'DDX')` symmetrically with `PCM` (falling back to finite differences unless analytic DDX derivatives are implemented), and route `hessian()` under `perturb_h=True` or `external_potentials` to finite differences of analytic gradients (`dertype='gradient'`).
2. Raise an explicit `RuntimeError`/`DeprecationError` when global `EXTERN` is set without `external_potentials=` rather than silently computing vacuum SCF.
3. **Offline pre-flight guard**: `aidd_integrity.audit_psi4_derivative_and_extern_deck` (`aidd-integrity audit-psi4`).
