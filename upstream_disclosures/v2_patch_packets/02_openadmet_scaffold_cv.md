# Disclosure Packet 02 — OpenADMET-Models (`ScaffoldSplitter` Validation Leakage & Negated CV RAE)

- **Repository**: `https://github.com/OpenADMET/openadmet-models`
- **Verified Revision**: `0.3.1+` (`82d02c53ad550094014746cc64e5573f76e69a18`)
- **Atlas IDs**: `NC-500` (`CRITICAL`, `C5/M17`), `NC-501` (`HIGH`, `C5/M15`)
- **Source Locations**: `openadmet/models/split/scaffold.py:91-100`; `openadmet/models/eval/cross_validation.py:141-152, 297-332`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

1. **Train/validation scaffold leakage (`NC-500`)**: After isolating the test partition via `splito.ScaffoldSplit`, `ScaffoldSplitter.split()` invokes row-level `sklearn.model_selection.train_test_split` to separate training and validation molecules without grouping by Bemis–Murcko scaffold.
2. **Negated CV relative absolute error (`NC-501`)**: `cross_validation.py` wraps `relative_absolute_error` with `make_scorer(..., greater_is_better=False)` (causing scikit-learn to negate fold losses), strips the `neg_` prefix, and reports negative values directly as RAE—reversing minimization direction relative to the non-CV regression evaluator.

## Quantitative Verification

- **Scaffold leakage (`NC-500`)**: On `MoleculeNet Lipophilicity` (`n = 4,200`, `10` seeds, `70/10/20`), **`2,205 / 4,200` (`52.50%`)** validation molecules share scaffolds with the training set (`0/4,200` under grouped splitting), inflating validation-vs-test optimism by `+0.0665` RMSE (`95% t-CI [+0.0317, +0.1014]`) and `+0.1083` $R^2$ (`[+0.0698, +0.1469]`) and changing model selection on `4/10` seeds (note: common-refit control shows the selected upstream model did not underperform after full train+val refit, so the primary demonstrated effect is validation optimism and hyperparameter selection bias).
- **CV RAE polarity (`NC-501`)**: On `5`-fold CV over Lipophilicity, `Dummy` receives `-1.000239` and `RF_leaf1` receives `-0.549349` (vs exact `+1.000239` and `+0.549349`). Minimizing reported RAE selects the constant `Dummy` mean baseline over `RF_leaf1` (`RMSE 1.2030` vs `0.7164`).

## Minimal Standalone Reproducer

```python
from openadmet.models.split.scaffold import ScaffoldSplitter
from splito._scaffold import get_scaffold

# Pass any dataframe of >=100 drug SMILES with duplicate scaffolds
splitter = ScaffoldSplitter(train_size=0.7, val_size=0.1, test_size=0.2, random_state=42)
X_tr, X_va, X_te, *_ = splitter.split(smiles_list, y_values)
shared_tr_va = {get_scaffold(s) for s in X_tr} & {get_scaffold(s) for s in X_va}
print("Shared train/val scaffolds (expected 0):", len(shared_tr_va))
```

## Minimal Verified Patch Direction

1. In `openadmet/models/split/scaffold.py`, apply `splito.ScaffoldSplit` (or `GroupShuffleSplit` on precomputed Murcko scaffolds) to the train/validation sub-split as well, and assert disjointness across all three pairwise scaffold sets (`train & val == val & test == train & test == empty`).
2. In `openadmet/models/eval/cross_validation.py`, multiply extracted `greater_is_better=False` scorer fold arrays by `-1.0` before computing mean, standard deviation, and confidence intervals so CV RAE matches the non-negative regression evaluator.
3. **Offline pre-flight guard**: `aidd_integrity.audit_scaffold_split_and_cv_polarity`.
