# Disclosure Packet 05 — cinnabar (Paired Bootstrap Ties & Order-Dependent Replicate Cycle Closure)

- **Repository**: `https://github.com/OpenFreeEnergy/cinnabar`
- **Verified Revision**: `HEAD` (`fdd8a78d1f0a32f71f9da987ccb55ecfa51b836b`)
- **Atlas IDs**: `NC-464` (`CRITICAL`, `C5/M15`), `NC-465` (`HIGH`, `C3/M09`)
- **Source Locations**: `cinnabar/compare.py:191-201`; `cinnabar/femap.py:991-996`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

1. **Zero-difference paired bootstrap ties reported as `p = 0.0` (`NC-464`)**: `cinnabar/compare.py` computes strict inequality counts against zero in paired bootstrap replicates without handling exact ties; comparing two identical prediction vectors (`ΔMUE = 0` on every replicate) returns `p = 0.0` and declares a statistically significant difference.
2. **Order-dependent overwrite of replicate edges in cycle closure (`NC-465`)**: `FEMap` stores multi-edge cycle-closure measurements in a keyed dictionary that overwrites earlier replicate rows with the last row seen rather than pooling replicates, making thermodynamic cycle-closure pass/fail decisions depend on input CSV row ordering.

## Quantitative Verification

- **`NC-464`**: Across `12/12` `16`-node subgraphs of cinnabar's bundled CAT benchmark (`1,000` paired resamples each), comparing identical predictions returns `p = 0.0` (`12/12` false significant vs `0/12` exact `p = 1.0` under tie-inclusive two-sided bootstrap and exact permutation test); a single-node `+0.25 kcal/mol` perturbation likewise flips from `12/12` false significant (`p = 0.0`) to `0/12` (`p = 0.660–0.754`).
- **`NC-465`**: Across `113` subgraph cycle instances (`45` unique simple cycles `<= 5` edges) with paired equal-precision edge replicates, reversing row order flips **`60/113` (`53.10%`)** cycle-closure pass/fail decisions (`<= 1.0 kcal/mol` threshold); single-replicate graphs remain invariant (`0.0 kcal/mol` delta).

## Minimal Standalone Reproducer

```python
import numpy as np
# NC-464: paired bootstrap difference array for identical models is all zeros
diffs = np.zeros(1000)
# Strict tail counting without tie inclusion yields min(mean(diffs > 0), mean(diffs < 0)) * 2 == 0.0
p_buggy = 2.0 * min(np.mean(diffs > 0), np.mean(diffs < 0))
p_fixed = min(1.0, 2.0 * min(np.mean(diffs >= 0), np.mean(diffs <= 0)))
print("buggy p:", p_buggy, "fixed p:", p_fixed)
```

## Minimal Verified Patch Direction

1. In `cinnabar/compare.py:191-201`, include ties (`>= 0` and `<= 0`) in the two-sided paired bootstrap tail probability and clamp to `1.0` (so identical models return `p = 1.0`).
2. In `cinnabar/femap.py:991-996`, aggregate duplicate directed/undirected replicate edges deterministically (mean or inverse-variance weighted mean) before evaluating cycle-closure errors.
3. **Offline pre-flight guard**: `aidd_integrity.audit_fep_benchmark_replicates_and_ties`.
