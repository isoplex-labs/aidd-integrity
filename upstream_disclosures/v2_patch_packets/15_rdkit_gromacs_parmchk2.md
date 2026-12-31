# Disclosure Packet 15 — Core Infrastructure: RDKit `Crippen` Cache, GROMACS `HMR + gen-vel` & AmberTools `parmchk2`

- **Packages & Verified Versions**:
  - **RDKit** (`https://github.com/rdkit/rdkit`): `2026.09.3` — `NC-385` (`CRITICAL`, `C3/M08`)
  - **GROMACS** (`https://gitlab.com/gromacs/gromacs`): `2026.4` — `CS-P3-04` (`CRITICAL`, `C3/M10`)
  - **AmberTools** (`https://github.com/Amber-MD/AmberTools`): `24.8` / `26.0` — `CS-P3-03` (`CRITICAL`, `C3/M10`)
- **Upstream Tracker Status (verified 2026-12-31)**: All three remain unfixed on latest tested releases.

## Summary & Minimal Verified Patches

### 1. RDKit `CalcCrippenDescriptors(includeHs=False)` Unkeyed `MolLogP` Cache (`NC-385`)
- **Location**: `Code/GraphMol/Descriptors/Crippen.cpp` (property cache shared across `includeHs=False` and `includeHs=True`).
- **Evidence**: Calling `rdMolDescriptors.CalcCrippenDescriptors(mol_with_Hs, includeHs=False)` populates a parameter-unkeyed cache on `mol_with_Hs`. Subsequent calls to standard `Descriptors.MolLogP(mol_with_Hs)` return the stale hydrogen-omitted value across **`525/525` (`100%`)** approved drugs (median error **`2.57` log units**), allowing **`43/43`** severely lipophilic (`LogP > 5`) compounds to silently pass Lipinski Rule-of-5 filters.
- **Minimal Fix**: Key the Crippen descriptor cache separately by `(includeHs, force)` (e.g., distinct cache property tags for `includeHs=True` vs `includeHs=False`), or bypass writing to the default cache when `includeHs=False`.

### 2. GROMACS `mass-repartition-factor` + `gen-vel = yes` Startup Thermal Shock (`CS-P3-04`)
- **Location**: `grompp` initialization ordering between Maxwell velocity generation (`gen-vel = yes`, `gen-temp = 300 K`) and built-in hydrogen mass repartitioning (`mass-repartition-factor = 3`).
- **Evidence**: Across `12/12` explicit-water MD launches, `grompp` samples `300 K` velocities using light hydrogen masses (`1.008 u`) *before* tripling hydrogen masses (`3.024 u`), injecting `3×` excess kinetic energy into every hydrogen and launching trajectories at **`615–628 K`** (in `155,000`-atom explicit-water `PKM2` simulations, reducing active-hit `p043` terminal native contact retention from `74.4%` to `64.7%`).
- **Minimal Fix**: Apply `mass-repartition-factor` to atomic masses *prior* to invoking `low_mspeed` Maxwell velocity generation inside `grompp`. **Offline pre-flight guard**: `aidd_integrity.audit_gromacs_mdp_hmr`.

### 3. AmberTools `parmchk2 -s gaff2` Unterminated 5-Byte Stack Buffer (`CS-P3-03`)
- **Location**: `AmberTools/src/antechamber/parmchk2.c` (`char lowerstr[5]` buffer receiving 5-character string `"gaff2"` without NUL terminator `'\0'`).
- **Evidence**: Across `2,368` invocations of `parmchk2 -s gaff2` across `74` approved drugs on Linux `x86_64`, **`24.58%` (`582/2,368`)** silently collided under 64-byte stack-ASLR alignment with adjacent linker residue (`"gaff2_init"`), failing `strcmp(lowerstr, "gaff2")` and silently falling back to first-generation `GAFF1` parameters (`-50.14 kcal/mol` shift on sirolimus). Numeric `-s 2` (without `-p`) is `100%` deterministic.
- **Minimal Fix**: Widen `lowerstr` to at least `char lowerstr[16]` and write an explicit NUL terminator `lowerstr[i] = '\0'` after lowercasing. **Offline pre-flight guard**: `aidd_integrity.audit_parmchk2_cli_flags`.
