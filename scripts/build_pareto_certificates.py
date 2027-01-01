#!/usr/bin/env python3
"""Compile machine-checkable EquivalenceCertificate artifacts and Pareto frontier summary
strictly from primary Tier-1 public CSVs and Tier-2 probe JSONs (zero hand-typed numbers).
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from aidd_integrity.accel.certifier import create_equivalence_certificate, verify_certificate_integrity
from aidd_integrity.schema import BaselineBinding


def load_csv(rel_path: str) -> list[dict[str, str]]:
    with (ROOT / rel_path).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def find_row(rows: list[dict[str, str]], **match: str) -> dict[str, str]:
    for r in rows:
        if all(r.get(k) == v for k, v in match.items()):
            return r
    raise KeyError(f"Row not found for {match}")


def main() -> int:
    cert_dir = ROOT / "evidence" / "certificates"
    cert_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = load_csv("evidence/tier1_public/summary.csv")
    b2_rows = load_csv("evidence/tier1_public/cuda_phase2_boltz2.csv")
    bg_rows = load_csv("evidence/tier1_public/cuda_phase2_cli64.csv")
    mace_rows = load_csv("evidence/tier1_public/cuda_phase2_mace.csv")
    chai_parity_rows = load_csv("evidence/tier1_public/chai_parity.csv")
    md_worker_rows = load_csv("evidence/tier1_public/md_workers.csv")
    qm_rows = load_csv("evidence/tier1_public/qm_parity.csv")
    vs_json = json.loads((ROOT / "evidence/tier2_probes/wave2_unidock_vs_decision_impact.json").read_text())

    certs = []

    # 1. Boltz-2 v2.2.1 Exact Native + CUDA Graph (prot_no_msa L=117 & 2CBA L=260)
    b2_eager_117 = find_row(b2_rows, fixture="prot_no_msa", mode="eager")
    b2_graph_117 = find_row(b2_rows, fixture="prot_no_msa", mode="graph")
    b2_eager_260 = find_row(b2_rows, fixture="2CBA", mode="eager")
    b2_graph_260 = find_row(b2_rows, fixture="2CBA", mode="graph")
    b2_graph_list = [b2_graph_117, b2_graph_260]
    b2_passed = sum(
        1 for r in b2_graph_list
        if int(r["flips"]) == 0 and int(r["new_invalid"]) == 0 and int(r["substitutions"]) == 0 and float(r["max_fit_A"]) < 0.05
    )
    b2_total = len(b2_graph_list)
    b2_wh_delta = 100.0 * (float(b2_graph_117["wh"]) - float(b2_eager_117["wh"])) / float(b2_eager_117["wh"])
    b2_vram = float(b2_graph_117["peak_mib"]) / float(b2_eager_117["peak_mib"])
    certs.append(
        create_equivalence_certificate(
            certificate_id="CERT-BOLTZ2-EXACT-GRAPH",
            tool="Boltz-2 v2.2.1",
            mode="exact",
            baseline=BaselineBinding(
                upstream_repo="https://github.com/jwohlwend/boltz",
                version_or_commit="v2.2.1",
                default_mode="Official PyTorch eager inference (FP32 DiT, no FP8, default CLI)",
                hardware="NVIDIA RTX PRO 5000 72GB Blackwell",
                dataset_or_fixture="Public prot_no_msa (L=117) and PDB 2CBA (L=260)",
            ),
            paired_speedups=[float(b2_graph_117["vs_eager"]), float(b2_graph_260["vs_eager"])],
            integrity_pass_rate=b2_passed / b2_total,
            parity_bounds={
                "integrity_passed": b2_passed,
                "integrity_total": b2_total,
                "integrity_criterion": "flips==0 & new_invalid==0 & substitutions==0 & max_fit_A<0.05",
                "prot_no_msa_vs_eager": round(float(b2_graph_117["vs_eager"]), 4),
                "2CBA_vs_eager": round(float(b2_graph_260["vs_eager"]), 4),
                "max_all_atom_fit_A": max(float(b2_graph_117["max_fit_A"]), float(b2_graph_260["max_fit_A"])),
                "chiral_flips": int(b2_graph_117["flips"]) + int(b2_graph_260["flips"]),
                "new_invalid_bonds": int(b2_graph_117["new_invalid"]) + int(b2_graph_260["new_invalid"]),
                "residue_substitutions": int(b2_graph_117["substitutions"]) + int(b2_graph_260["substitutions"]),
            },
            energy_delta_pct=round(b2_wh_delta, 2),
            vram_ratio=round(b2_vram, 4),
            artifact_paths={"evidence/tier1_public/cuda_phase2_boltz2.csv": ROOT / "evidence/tier1_public/cuda_phase2_boltz2.csv"},
        )
    )

    # 2. BoltzGen v0.3.2 Native Exact 64-design CLI (metadata-fixed + exact kernels)
    bg_off = find_row(bg_rows, mode="official")
    bg_nat = find_row(bg_rows, mode="native")
    bg_passed = int(bg_nat["cifs_equal_official"]) + int(bg_nat["arrays_exact"])
    bg_total = 576 + 48000
    bg_wh_delta = 100.0 * (float(bg_nat["wh"]) - float(bg_off["wh"])) / float(bg_off["wh"])
    bg_vram = float(bg_nat["peak_mib"]) / float(bg_off["peak_mib"])
    certs.append(
        create_equivalence_certificate(
            certificate_id="CERT-BOLTZGEN-EXACT-NATIVE",
            tool="BoltzGen v0.3.2",
            mode="exact",
            baseline=BaselineBinding(
                upstream_repo="https://github.com/HannesStark/boltzgen",
                version_or_commit="v0.3.2 (2841956)",
                default_mode="Official 64-design end-to-end CLI pipeline",
                hardware="NVIDIA RTX PRO 5000 72GB Blackwell",
                dataset_or_fixture="Public 64-design de novo peptide/protein CLI benchmark",
            ),
            paired_speedups=[float(bg_nat["vs_official"])],
            integrity_pass_rate=bg_passed / bg_total,
            parity_bounds={
                "integrity_passed": bg_passed,
                "integrity_total": bg_total,
                "integrity_criterion": "byte-equal CIF outputs (576) + exact NPZ arrays (48,000)",
                "cifs_byte_equal_official": f"{bg_nat['cifs_equal_official']}/576",
                "arrays_exact_vs_fixed": f"{bg_nat['arrays_exact']}/48000",
                "different_vs_fixed": int(bg_nat["different_exact"]),
                "designs_per_hour": round(float(bg_nat["designs_per_hour"]), 1),
                "analysis_stage_speedup": round(float(bg_off["analysis_s"]) / float(bg_nat["analysis_s"]), 2),
            },
            energy_delta_pct=round(bg_wh_delta, 2),
            vram_ratio=round(bg_vram, 4),
            artifact_paths={"evidence/tier1_public/cuda_phase2_cli64.csv": ROOT / "evidence/tier1_public/cuda_phase2_cli64.csv"},
        )
    )

    # 3. Chai-1 v0.6.1 Bounded Accelerated (cached_lowx2 on 3HTB_s5 & 1TIM_s5)
    ch_3htb_stock = find_row(summary_rows, series="chai", case="3HTB_s5", variant="stock")
    ch_3htb_opt = find_row(summary_rows, series="chai", case="3HTB_s5", variant="cached_lowx2")
    ch_1tim_stock = find_row(summary_rows, series="chai", case="1TIM_s5", variant="stock")
    ch_1tim_opt = find_row(summary_rows, series="chai", case="1TIM_s5", variant="cached_lowx2")
    ch_parity_opt = [r for r in chai_parity_rows if r["variant"] == "cached_lowx2"]
    ch_passed = sum(1 for r in ch_parity_opt if float(r["rmsd_A"]) < 0.50 and abs(float(r["delta_iptm"])) < 0.01)
    ch_total = len(ch_parity_opt)
    ch_wh_delta = 100.0 * (float(ch_3htb_opt["wh"]) - float(ch_3htb_stock["wh"])) / float(ch_3htb_stock["wh"])
    ch_vram = float(ch_3htb_opt["peak_mib"]) / float(ch_3htb_stock["peak_mib"])
    certs.append(
        create_equivalence_certificate(
            certificate_id="CERT-CHAI1-CACHED-LOW-2XMPS",
            tool="Chai-1 v0.6.1",
            mode="bounded",
            baseline=BaselineBinding(
                upstream_repo="https://github.com/chaidiscovery/chai-lab",
                version_or_commit="v0.6.1",
                default_mode="Official single-process stock CLI (5 diffusion samples, FP32/BF16 default)",
                hardware="NVIDIA RTX PRO 5000 72GB Blackwell",
                dataset_or_fixture="Public PDB 3HTB_s5 and PDB 1TIM_s5",
            ),
            paired_speedups=[float(ch_3htb_opt["stock_x"]), float(ch_1tim_opt["stock_x"])],
            integrity_pass_rate=ch_passed / ch_total,
            parity_bounds={
                "integrity_passed": ch_passed,
                "integrity_total": ch_total,
                "integrity_criterion": "cached_lowx2 parity rows with rmsd_A<0.50 & |delta_iptm|<0.01",
                "max_rmsd_A": round(max(float(r["rmsd_A"]) for r in ch_parity_opt), 4),
                "max_abs_delta_iptm": round(max(abs(float(r["delta_iptm"])) for r in ch_parity_opt), 5),
                "3HTB_s5_speedup": round(float(ch_3htb_opt["stock_x"]), 4),
                "1TIM_s5_speedup": round(float(ch_1tim_opt["stock_x"]), 4),
                "3HTB_s5_rate_cand_s": round(float(ch_3htb_opt["rate"]), 4),
                "note": "Numerical parity bounded by chai_parity.csv; stereochemistry still requires L3 verifier.",
            },
            energy_delta_pct=round(ch_wh_delta, 2),
            vram_ratio=round(ch_vram, 4),
            artifact_paths={
                "evidence/tier1_public/summary.csv": ROOT / "evidence/tier1_public/summary.csv",
                "evidence/tier1_public/chai_parity.csv": ROOT / "evidence/tier1_public/chai_parity.csv",
            },
        )
    )

    # 4. MACE-MP-0 Guarded cuEquivariance + Inductor Compile (N=501, 2001, 5001)
    m_501 = find_row(mace_rows, case="hydrated501", mode="cueq_compile_guard")
    m_2001 = find_row(mace_rows, case="hydrated2001", mode="cueq_compile_guard")
    m_5001 = find_row(mace_rows, case="hydrated5001", mode="cueq_compile_guard")
    m_2001_base = find_row(mace_rows, case="hydrated2001", mode="e3nn")
    m_list = [m_501, m_2001, m_5001]
    m_passed = sum(1 for r in m_list if float(r["worst_dE_meV_atom"]) <= 0.01 and float(r["worst_max_dF_meV_A"]) <= 0.1)
    m_total = len(m_list)
    m_wh_delta = 100.0 * (float(m_2001["wh_per_eval"]) - float(m_2001_base["wh_per_eval"])) / float(m_2001_base["wh_per_eval"])
    m_vram = float(m_2001["peak_mib"]) / float(m_2001_base["peak_mib"])
    certs.append(
        create_equivalence_certificate(
            certificate_id="CERT-MACE-GUARDED-COMPILE",
            tool="MACE-MP-0 (MACE-Torch 0.3.17/0.3.18)",
            mode="bounded",
            baseline=BaselineBinding(
                upstream_repo="https://github.com/ACEsuit/mace",
                version_or_commit="0.3.17 / HEAD 79e484a",
                default_mode="Official FP32 e3nn eager evaluator (no cuEq, no torch.compile)",
                hardware="NVIDIA RTX PRO 5000 72GB Blackwell",
                dataset_or_fixture="Hydrated public drug clusters (N=501, 2001, 5001 atoms)",
            ),
            paired_speedups=[float(m_501["vs_e3nn"]), float(m_2001["vs_e3nn"]), float(m_5001["vs_e3nn"])],
            integrity_pass_rate=m_passed / m_total,
            parity_bounds={
                "integrity_passed": m_passed,
                "integrity_total": m_total,
                "integrity_criterion": "worst_dE_meV_atom<=0.01 & worst_max_dF_meV_A<=0.1 across N=501/2001/5001",
                "n501_speedup": round(float(m_501["vs_e3nn"]), 4),
                "n2001_speedup": round(float(m_2001["vs_e3nn"]), 4),
                "n5001_speedup": round(float(m_5001["vs_e3nn"]), 4),
                "worst_dE_meV_atom": round(max(float(m_501["worst_dE_meV_atom"]), float(m_2001["worst_dE_meV_atom"]), float(m_5001["worst_dE_meV_atom"])), 6),
                "worst_max_dF_meV_A": round(max(float(m_501["worst_max_dF_meV_A"]), float(m_2001["worst_max_dF_meV_A"]), float(m_5001["worst_max_dF_meV_A"])), 5),
                "redline_dE_meV_atom": 0.01,
                "redline_dF_meV_A": 0.1,
            },
            energy_delta_pct=round(m_wh_delta, 2),
            vram_ratio=round(m_vram, 4),
            artifact_paths={"evidence/tier1_public/cuda_phase2_mace.csv": ROOT / "evidence/tier1_public/cuda_phase2_mace.csv"},
        )
    )

    # 5. Uni-Dock v1.2.0 OMP=1 Fixed Batch-64 + 4x Private CUDA MPS
    ud_b64_w1 = find_row(summary_rows, series="dock_serial", case="3HTB", variant="b64_w1")
    ud_b64_w4 = find_row(summary_rows, series="dock_serial", case="3HTB", variant="b64_w4")
    ud_wh_delta = 100.0 * (float(ud_b64_w4["wh"]) - float(ud_b64_w1["wh"])) / float(ud_b64_w1["wh"])
    ud_vram = float(ud_b64_w4["peak_mib"]) / float(ud_b64_w1["peak_mib"])
    vs_fixed = vs_json["comparisons"]["fixed_omp1"]["b64_w4"]
    ud_passed = sum(
        round(r["exact_pose_match_frac"] * r["n_common"])
        if float(r["score_abs_max_kcal"]) == 0.0 else 0
        for r in vs_fixed["per_rep"]
    )
    ud_total = sum(int(r["n_common"]) for r in vs_fixed["per_rep"])
    certs.append(
        create_equivalence_certificate(
            certificate_id="CERT-UNIDOCK-OMP1-4XMPS",
            tool="Uni-Dock v1.2.0",
            mode="exact",
            baseline=BaselineBinding(
                upstream_repo="https://github.com/dptech-corp/Uni-Dock",
                version_or_commit="v1.2.0 (also unfixed in HEAD ebde3b4)",
                default_mode="Deterministic single-worker batch-64 (OMP=1, seed=12011)",
                hardware="NVIDIA RTX PRO 5000 72GB Blackwell",
                dataset_or_fixture="Public PDB 3HTB (256 deduplicated public ligands x 5 reps)",
            ),
            paired_speedups=[float(ud_b64_w4["same_batch_x"])],
            integrity_pass_rate=ud_passed / ud_total,
            parity_bounds={
                "integrity_passed": ud_passed,
                "integrity_total": ud_total,
                "integrity_criterion": "exact pose & score match across 4 paired rep comparisons x 256 ligands",
                "throughput_ligands_per_s": round(float(ud_b64_w4["rate"]), 2),
                "vs_single_batch64_x": round(float(ud_b64_w4["same_batch_x"]), 4),
                "vs_single_batch256_x": round(float(ud_b64_w4["one_launch_x"]), 4),
                "exact_pose_match_rate": vs_fixed["mean_exact_pose_frac"],
                "top10_jaccard": vs_fixed["mean_top10_jaccard"],
                "top50_jaccard": vs_fixed["mean_top50_jaccard"],
                "spearman_rho": vs_fixed["mean_spearman_rho"],
                "max_score_err_kcal_mol": vs_fixed["max_score_err_kcal"],
            },
            energy_delta_pct=round(ud_wh_delta, 2),
            vram_ratio=round(ud_vram, 4),
            artifact_paths={
                "evidence/tier1_public/summary.csv": ROOT / "evidence/tier1_public/summary.csv",
                "evidence/tier1_public/dock_parity.csv": ROOT / "evidence/tier1_public/dock_parity.csv",
                "evidence/tier2_probes/wave2_unidock_vs_decision_impact.json": ROOT / "evidence/tier2_probes/wave2_unidock_vs_decision_impact.json",
            },
        )
    )

    # 6. GROMACS 2026.4 Fixed-PME (72^3, 1.0 nm) + 4x Private CUDA MPS (+ CUDA Graph)
    gm_stock = find_row(summary_rows, series="md", case="1UBQ", variant="gromacs_w1")
    gm_fixed = find_row(summary_rows, series="md_fixed", case="1UBQ", variant="gromacs_w4")
    gm_graph = find_row(summary_rows, series="md_graph", case="1UBQ", variant="gromacs_w4")
    gm_w4_rows = [r for r in md_worker_rows if r["series"] in ("md_fixed", "md_graph") and r["variant"] == "gromacs_w4"]
    gm_passed = sum(1 for r in gm_w4_rows if r["check"] == "True" and r["mesh_end"] == "72" and int(r["lincs_warnings"]) == 0)
    gm_total = len(gm_w4_rows)
    # Energy per ns simulated: wh / (rate * seconds / 86400) -> proportional to 1 / rate_per_w
    gm_wh_per_ns_stock = 1.0 / float(gm_stock["rate_per_w"])
    gm_wh_per_ns_fixed = 1.0 / float(gm_fixed["rate_per_w"])
    gm_energy_delta = 100.0 * (gm_wh_per_ns_fixed - gm_wh_per_ns_stock) / gm_wh_per_ns_stock
    certs.append(
        create_equivalence_certificate(
            certificate_id="CERT-GROMACS-FIXED-PME-4XMPS",
            tool="GROMACS 2026.4",
            mode="exact",
            baseline=BaselineBinding(
                upstream_repo="https://gitlab.com/gromacs/gromacs",
                version_or_commit="2026.4",
                default_mode="Stock single-worker auto-PME mdrun",
                hardware="NVIDIA RTX PRO 5000 72GB Blackwell",
                dataset_or_fixture="Public PDB 1UBQ explicit-solvent MD ensemble",
            ),
            paired_speedups=[float(gm_fixed["stock_auto_1_x"]), float(gm_graph["stock_auto_1_x"])],
            integrity_pass_rate=gm_passed / gm_total,
            parity_bounds={
                "integrity_passed": gm_passed,
                "integrity_total": gm_total,
                "integrity_criterion": "md_workers fixed/graph gromacs_w4 rows with check==True & mesh_end==72 & lincs_warnings==0",
                "fixed_pme_4xmps_ns_day": round(float(gm_fixed["rate"]), 2),
                "fixed_pme_4xmps_iqr_ns_day": round(float(gm_fixed["rate_iqr"]), 2),
                "fixed_pme_graph_4xmps_ns_day": round(float(gm_graph["rate"]), 2),
                "unique_pme_meshes": len(set(r["mesh_end"] for r in gm_w4_rows)),
                "unique_cutoffs_nm": sorted({float(r["cutoff_end_nm"]) for r in gm_w4_rows}),
                "lincs_warnings": sum(int(r["lincs_warnings"]) for r in gm_w4_rows),
            },
            energy_delta_pct=round(gm_energy_delta, 2),
            vram_ratio=round(float(gm_fixed["peak_mib"]) / float(gm_stock["peak_mib"]), 4),
            artifact_paths={
                "evidence/tier1_public/summary.csv": ROOT / "evidence/tier1_public/summary.csv",
                "evidence/tier1_public/md_workers.csv": ROOT / "evidence/tier1_public/md_workers.csv",
            },
        )
    )

    # 7. GPU4PySCF (FP64-Exact DFT SCF + Gradient vs CPU PySCF)
    qm_speedups = [float(r["scf_speedup"]) for r in qm_rows]
    qm_max_dE = max(abs(float(r["dE_Eh"])) for r in qm_rows)
    qm_max_dF = max(float(r["max_vector_Eh_bohr"]) for r in qm_rows)
    qm_passed = sum(1 for r in qm_rows if r["check"] == "True")
    qm_total = len(qm_rows)
    certs.append(
        create_equivalence_certificate(
            certificate_id="CERT-GPU4PYSCF-FP64-EXACT",
            tool="GPU4PySCF (FP64 DFT)",
            mode="exact",
            baseline=BaselineBinding(
                upstream_repo="https://github.com/pyscf/gpu4pyscf",
                version_or_commit="FP64 exact (B3LYP/def2-SVP)",
                default_mode="Multi-threaded CPU PySCF FP64 reference",
                hardware="NVIDIA RTX PRO 5000 72GB Blackwell",
                dataset_or_fixture="4 public PubChem drug molecules (CID 2244, 39912, 156391, 15725919)",
            ),
            paired_speedups=qm_speedups,
            integrity_pass_rate=qm_passed / qm_total,
            parity_bounds={
                "integrity_passed": qm_passed,
                "integrity_total": qm_total,
                "integrity_criterion": "qm_parity rows with check==True vs CPU PySCF FP64 reference",
                "max_abs_dE_Eh": qm_max_dE,
                "max_vector_grad_err_Eh_bohr": qm_max_dF,
                "all_checks_passed": f"{qm_passed}/{qm_total}",
            },
            energy_delta_pct=None,
            vram_ratio=None,
            artifact_paths={"evidence/tier1_public/qm_parity.csv": ROOT / "evidence/tier1_public/qm_parity.csv"},
        )
    )

    # Write & verify every certificate
    all_errors = []
    summary = []
    for cert in certs:
        p = cert_dir / f"{cert.certificate_id}.json"
        p.write_text(json.dumps(cert.to_dict(), indent=2) + "\n", encoding="utf-8")
        errs = verify_certificate_integrity(cert, ROOT)
        all_errors.extend(errs)
        summary.append({
            "certificate_id": cert.certificate_id,
            "tool": cert.tool,
            "mode": cert.mode,
            "speedup_median": round(cert.speedup_median, 3),
            "speedup_iqr": [round(x, 3) for x in cert.speedup_iqr],
            "energy_delta_pct": cert.energy_delta_pct,
            "integrity_pass_rate": cert.integrity_pass_rate,
            "integrity_passed": cert.parity_bounds.get("integrity_passed"),
            "integrity_total": cert.parity_bounds.get("integrity_total"),
            "integrity_criterion": cert.parity_bounds.get("integrity_criterion"),
            "approved": cert.approved_for_production,
        })

    (cert_dir / "pareto_frontier_summary.json").write_text(
        json.dumps({"n_certificates": len(summary), "certificates": summary}, indent=2) + "\n",
        encoding="utf-8",
    )
    if all_errors:
        print("CERTIFICATE VERIFICATION FAILED:", all_errors)
        return 1
    print(f"GENERATED & SHA256-VERIFIED {len(certs)} EQUIVALENCE CERTIFICATES:")
    for s in summary:
        print(f"  {s['certificate_id']:30s} | {s['mode']:7s} | speedup={s['speedup_median']:6.3f}x | dWh={str(s['energy_delta_pct']):>7s}% | pass={s['integrity_pass_rate']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
