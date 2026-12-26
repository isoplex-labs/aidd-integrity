# Public campaign replay

[Machine-readable comparison](public_campaign_comparison.json) · [Figure 6](../../manuscript/figures/out/fig6_campaign_unified.pdf) · [Implementation](../../src/aidd_integrity/campaign.py)

The comparison joins **four independent public fixtures**. Each stage has its own denominator and decision rule. The data do not follow individual ligands through the four stages. No joint survival probability, clinical efficacy estimate or complete campaign speedup can be inferred.

| Endpoint | A · Official defaults | B · Conservative reference | C · Selective replay |
|---|---:|---:|---:|
| Screening, mean Top-10 Jaccard | 0.7425 | 1.0000 | 1.0000 |
| Screening, fraction of poses displaced by >2 Å | 47.66% | 0% | 0% |
| Co-folding, stereo identity preserved | 7/18 | 18/18 | 18/18 |
| Both stereo and PoseBusters pass | 4/18 | 13/18 | 11/18 |
| Outputs with bond-length alerts | 0/18 | 3/18 | 2/18 |
| Rescoring, binding estimate (kcal/mol) | 116.29362 | 106.05750 | FP64 reference reused |
| MD, initial grid and cutoff retained | 7/20 | 5/5 | 20/20 |
| **Screening + MD subtotal (s)** | **62.78** | **78.32** | **49.10** |
| **Screening + MD subtotal (Wh)** | **5.37** | **5.02** | **4.52** |

## How to reproduce the comparison

From the repository root in the [recorded environment](../../repro/environment_lock.json), use the following commands.

```sh
python repro/scripts/run_public_campaign_eval.py --check
PYTHONPATH=src python -m aidd_integrity.cli campaign
python manuscript/figures/build_all_figures.py
```

The first command compares a fresh in-memory replay with the stored file. The second refreshes the file. Each numeric metric in the JSON carries a value, a method and field-level references. A reference such as `evidence/tier1_public/summary.csv#/32/seconds` uses a zero-based data-row index, excluding the header. JSON segments identify keys or array positions. A wildcard selects rows carrying that field. The source table records SHA-256 digests. [Integration tests](../../tests/integration/test_public_campaign.py) resolve the pointers, check directly observed values and reproduce the derived results.

## Stage definitions and evidence limits

1. **Virtual screening.** All stacks keep the same 256-ligand 3HTB fixture and batch size of 64. A uses default parsing with one worker. B uses serial parsing and one worker. C uses serial parsing and four workers. [Ranking and displacement](../tier2_probes/wave2_unidock_vs_decision_impact.json) are means against a fixed run over four replays per configuration. They quantify repeatability within each setting. Activity labels are unavailable. The [resource table](../tier1_public/summary.csv) reports five timing runs per setting.
2. **Co-folding.** [Boltz-2 records](../tier2_probes/gpu_g2_cofold_fda_audit.json) cover six drugs with three output slots per drug. A uses default outputs and B always uses potentials. C runs the identity guard on every default prediction. For failed slots it substitutes archived potentials outputs paired by drug, CIF basename and template identity. Slot matching does not establish an identical random trajectory. Seven fast outputs pass and eleven trigger a retry. All eleven retries satisfy the identity check. The joint geometry endpoint remains separate. Three potentials outputs used direct atom order for extraction and have bond-length alerts. Two enter C. The corresponding structures still require review. The archived rows do not measure the rate of a fresh adaptive run.
3. **Solvated MLIP.** [CUDA binding comparison](../tier2_probes/gpu_g1b_mace_off23_cuda.json) covers remdesivir plus 150 waters. Its FP32 deviation is +10.23612 kcal/mol. A [separate eager evaluation](../tier2_probes/gpu_g1b_mace_off23_cueq_compile.json) gives +11.04685 kcal/mol. These values are kept separate. The [spacing series](../tier2_probes/wave3_mace_off23_fp32_mantissa_exhaustion.json) makes FP32 fail the ULP budget. C routes to the archived FP64 result, so its difference from B is zero by construction. The runtime FP64 atomic-reference routine has no measured speed claim here. The [FairChem charge controls](../tier2_probes/wave1_fairchem_charge_parity.json) have their own denominator and do not enter the binding comparison.
4. **Explicit-solvent MD.** [1UBQ worker records](../tier1_public/md_workers.csv) cover four replicas of 0.2 ns per ensemble. A and C use concurrent auto-PME and fixed-PME runs respectively. B scales the fixed-grid single-worker median by four for both time and energy. Grid retention for B uses the five observed single-worker runs. For A and C it uses 20 worker trajectories per setting. An unchanged terminal mesh and cutoff checks settings only. It does not establish trajectory identity. [Pooled auto-PME counts](../decision_impact/tier1_quantitative_summary.json) cover all worker counts and are reported separately.

The time and Wh subtotals add the available stage medians. No matching resource records cover the FDA panel or OFF23 binding calculation in the pinned inputs. Those fields and full totals remain `null`. The engine certificates cover different workloads. Applying their speed ratios or power figures to missing stages would change the comparison.
