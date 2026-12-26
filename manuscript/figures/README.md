# Figure sources and interpretation

Run `python manuscript/figures/build_all_figures.py` from the repository root. Each script also runs independently. The scripts read the local evidence, use bundled sans-serif fonts, and write selectable text and vector marks to PDF. The companion PNGs are 600 dpi. [The source index](out/figure_sources.json) records input files, field selections and SHA-256 hashes.

| Figure | Reading the panels |
|---|---|
| [1 · Taxonomy](out/fig1_taxonomy.pdf) | Counts are ledger entries. The non-exclusive stage crosswalk uses tool names in each entry. C and H indicate critical and high severity. A dash means no entry mapped to that cell. |
| [2 · Precision](out/fig2_compiler_precision.pdf) | The shift-and-sum tests are operator analogues. The spacing plot uses absolute ULP values and the absolute conformer energy-difference errors. The binding comparisons are distinct runs. Boltz-2 graph displacements use eager as the reference, and FP8 uses BF16 diffusion. |
| [3 · Stereo](out/fig3_stereo_blindspots.pdf) | Each symbol denotes an archived output slot. Stereo identity and PoseBusters are separate binary endpoints. The AF3 breakdown uses the complete cross-tool panel. The focused phosphorus controls are not added to that denominator. |
| [4 · Pipeline and MD](out/fig4_pipeline_md_data.pdf) | The table uses fixed-reference replays. Where available, the separate run-bootstrap interval describes all unordered pairs of the same library. Grid sizes are paired with observed cutoffs. The dataset rows have separate denominators. |
| [5 · Frontier](out/fig5_pareto_frontier.pdf) | Median and quartiles are the archived certificate statistics, including single-ratio certificates. The frontier compares speedup, energy saving and recorded pass rate. All current pass rates coincide. Missing energy prevents a point from entering the two-axis comparison. The retry curve consumes failing output slots in file order and reports both identity and joint geometry outcomes. |
| [6 · Campaign](out/fig6_campaign_unified.pdf) | The [campaign methods](../../evidence/codex_w5/README.md) define each stack and its measurements. Bars sum screening and MD only. The serial cost is projected. The fixtures do not track the same molecules across stages. |

## Refresh rules

The core archive is sufficient to render every figure. Rebuild after new peer files arrive. Only compatible records enter the corresponding panels.

- Boltz-2 uses paired default and potentials records keyed by drug and CIF basename. A separate ranked batch control can contribute a stereo-change count. A timing axis requires `elapsed_s` for both modes and matched `n_predictions` in `summary_by_mode`. With those inputs, projected seconds equal the measured default panel time plus the retry fraction times the measured potentials panel time. Otherwise the axis shows actual retry counts.
- The expanded Uni-Dock analysis supplies the all-pair interval alongside the original fixed-reference estimate. The independent Inductor sweep can supply dynamic-shape control counts. The expanded UMA panel can report parity failures separately from the original ion panel.
- CycPeptMPDB-4D uses entry-level graph and formula counts. An optional GROMACS launch table adds the number of runs ending with mixed settings.

The builder checks for non-finite or off-page marks, clipped or overlapping labels, PNG dimensions and resolution, and raster content in the PDF. These checks complement visual inspection of the final PDF renders.
