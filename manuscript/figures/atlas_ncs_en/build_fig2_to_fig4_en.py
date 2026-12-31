#!/usr/bin/env python3
"""Build Nature Computational Science Pure-English Main Figures 2-4 (v2, 183 mm, 600 DPI + PDF)."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
import numpy as np
from scipy.spatial import ConvexHull

from style_en import (
    AMBER, BLUE, EVIDENCE, GREEN, GRID_LIGHT, INK, MUTED, PURPLE, RULE, SKY, SLATE, VERMILION,
    despine, embed_3d_viewport, load_anchors, new_plate, panel_tag, save_plate,
)


# ==============================================================================
# FIGURE 2: Category 1 · Structure I/O, Chemical Identity & Force-Field Conversion
# ==============================================================================
def build_fig2(extra_dir: Path | None = None) -> None:
    fig = new_plate(184.0)
    anc = load_anchors()["fig2a"]

    # --- Panel a: 3D Active-Site Comparison of Rifampicin in PDB 3HTB ---
    panel_tag(fig, 0.018, 0.985, "a", "Rifampicin (PDB 3HTB): intact macrocycle vs lossy .pdbqt open-ring #1 rank")
    ax_aL = fig.add_axes([0.022, 0.565, 0.235, 0.375])
    ax_aR = fig.add_axes([0.268, 0.565, 0.235, 0.375])

    wL, hL = embed_3d_viewport(ax_aL, "fig2a_rif_closed.png", top_label="Template-closed ring (1.38 Å)", top_color=GREEN)
    wR, hR = embed_3d_viewport(ax_aR, "fig2a_rif_open.png", top_label="Lossy .pdbqt open ring (rank #1)", top_color=VERMILION)

    cxL, cyL = anc["left"]["closed_ctr"][0]
    ax_aL.annotate(
        "Intact 25-membered\nmacrocyclic core",
        xy=(cxL, cyL + 110), xytext=(wL * 0.52, hL * 0.88),
        fontsize=5.2, fontweight="semibold", color=GREEN, ha="center",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=GREEN, lw=0.5, alpha=0.94),
        arrowprops=dict(arrowstyle="->", color=GREEN, lw=0.75, shrinkB=3),
    )

    p0, p1 = anc["right"]["open_cg0"]
    ax_aR.plot([p0[0], p1[0]], [p0[1], p1[1]], color=VERMILION, lw=1.25, ls="--", zorder=9)
    ax_aR.scatter([p0[0], p1[0]], [p0[1], p1[1]], s=18, facecolor="white", edgecolor=VERMILION, lw=1.2, zorder=10)
    mid_x, mid_y = 0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])
    ax_aR.annotate(
        "Severed gap 18.9 Å\n(C30···C58 open chain)",
        xy=(mid_x, mid_y), xytext=(wR * 0.33, hR * 0.86),
        fontsize=5.1, fontweight="semibold", color=VERMILION, ha="center",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=VERMILION, lw=0.55, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color=VERMILION, lw=0.8, connectionstyle="arc3,rad=-0.18"),
        zorder=11,
    )

    # --- Panel b: 12 x 6 Blind Cross-Format Conservation Matrix (25 unseen ligands, n = 300) ---
    panel_tag(fig, 0.525, 0.985, "b", "12 cross-tool routes × 6 chemical invariants (25 held-out ligands)")
    ax_b = fig.add_axes([0.708, 0.585, 0.270, 0.335])

    rows_csv = list(csv.DictReader((EVIDENCE / "tables/table_14b_w13_cross_seam_matrix.csv").read_text().splitlines()))
    row_labels_en = {
        "Canonical SMILES to RDKit": "Canonical SMILES → RDKit",
        "Randomized SMILES to Chemprop 2.3.1": "Equiv. SMILES → Chemprop*",
        "RDKit to SDF V2000 to RDKit": "RDKit → SDF V2000",
        "RDKit to SDF V3000 to RDKit": "RDKit → SDF V3000",
        "Meeko PDBQT to Meeko template SDF": "PDBQT → Meeko template",
        "Meeko PDBQT to raw RDKit": "PDBQT → Raw RDKit",
        "Meeko PDBQT to Open Babel SDF to RDKit": "PDBQT → OpenBabel SDF",
        "PDB CONECT to RDKit and ProLIF": "CONECT PDB → ProLIF",
        "PDB no CONECT to RDKit and ProLIF": "Bondless PDB → ProLIF",
        "Complex to Gemmi mmCIF": "Complex → Gemmi mmCIF",
        "RDKit to ASE default": "RDKit → ASE default",
        "Sage 2.3.0 via Interchange to OpenMM and GROMACS": "OpenFF Interchange",
    }
    cols = ["HeavyGraph", "BondOrder", "ChargeSpin", "StereoCIP", "AtomResidueIndex", "CrossEntityEdge"]
    col_en = ["Graph", "Bonds", "Charge", "Stereo", "Index", "X-Link"]

    n_r, n_c = len(rows_csv), len(cols)
    ax_b.set_xlim(0, n_c)
    ax_b.set_ylim(n_r, 0)
    for r_i, row in enumerate(rows_csv):
        for c_i, col in enumerate(cols):
            val = row[col].strip()
            if val == "N/A":
                fc, tc, txt = "#F1F5F9", "#94A3B8", "—"
            else:
                num, den = [int(x) for x in val.split("/")]
                ratio = num / den
                if ratio >= 0.999:
                    fc, tc = "#D8EFE8", "#0E5A46"
                elif ratio == 0.0:
                    fc, tc = "#FADBD2", "#9A2B0E"
                else:
                    fc, tc = "#FCECC9", "#8A5300"
                txt = f"{num}/{den}"
            ax_b.add_patch(Rectangle((c_i + 0.04, r_i + 0.06), 0.92, 0.88, facecolor=fc, edgecolor="white", lw=0.6))
            ax_b.text(c_i + 0.5, r_i + 0.5, txt, fontsize=4.75, color=tc, fontweight="semibold", ha="center", va="center")

    ax_b.set_xticks(np.arange(n_c) + 0.5)
    ax_b.set_xticklabels(col_en, fontsize=5.1, rotation=30, ha="left")
    ax_b.xaxis.tick_top()
    ax_b.set_yticks(np.arange(n_r) + 0.5)
    ax_b.set_yticklabels([row_labels_en[r["transition"]] for r in rows_csv], fontsize=4.95)
    ax_b.tick_params(length=0)
    for sp in ax_b.spines.values():
        sp.set_visible(False)
    fig.text(
        0.525, 0.556,
        "*Chemprop preserves graph connectivity but flips local CW/CCW tags (top-10 overlap 16%);\n"
        "PyG flips 24/198 FDA drugs & 30/30 E/Z pairs (7/14 D3 docking flips); REINVENT4 inverts 100% LibInvent chiral joins.",
        fontsize=4.55, color=MUTED, linespacing=1.22,
    )

    # --- Panel c: 8 LIT-PCBA Wet-Lab Targets GNINA Rescoring Seam & Valence Cleanup ---
    panel_tag(fig, 0.018, 0.512, "c", "8 LIT-PCBA wet-lab targets (n = 6,194): OpenBabel SDF cols 48–51 vs cleanup")
    ax_c = fig.add_axes([0.132, 0.075, 0.340, 0.382])

    gnina_rows = [
        ("MTORC1 (Top-100)", 0.3423, 1.0000, "Outliers 882→0"),
        ("TP53 (Top-100)", 0.3986, 1.0000, "Actives 4→8"),
        ("VDR (Top-50)", 0.4493, 0.9608, "Outliers 234→44"),
        ("ADRB2 (Top-50)", 0.4706, 0.8868, "Actives 2→4"),
        ("ESR1_ant (Top-50)", 0.4706, 0.7857, "Actives 9→12"),
        ("MAPK1 (Top-50)", 0.5873, 0.7857, "Outliers 172→33"),
        ("PKM2 (Top-24)", 0.4580, 1.0000, "Actives 8→13"),
        ("PPARG (Top-50)", 0.6667, 0.8182, "Outliers 211→59"),
    ]
    ys = np.arange(len(gnina_rows))
    for i, (lbl, ob_j, clean_j, note) in enumerate(gnina_rows):
        ax_c.plot([ob_j, clean_j], [i, i], color="#94A3B8", lw=1.1, zorder=2)
        ax_c.scatter([ob_j], [i], s=25, facecolor="white", edgecolor=VERMILION, lw=1.2, zorder=4, label="OpenBabel .sdf" if i == 0 else None)
        ax_c.scatter([clean_j], [i], s=25, facecolor=BLUE, edgecolor=BLUE, lw=0.8, zorder=4, label="Zeroed cols 48–51 / Meeko" if i == 0 else None)
        ax_c.text(1.03, i, note, fontsize=4.85, color=INK, va="center")

    ax_c.set_yticks(ys)
    ax_c.set_yticklabels([r[0] for r in gnina_rows], fontsize=5.3)
    ax_c.set_xlim(0.25, 1.35)
    ax_c.set_xticks([0.3, 0.5, 0.7, 0.9, 1.0])
    ax_c.axvline(1.0, color=GREEN, lw=0.6, ls="--", alpha=0.6)
    ax_c.set_xlabel("Shortlist overlap vs lossless template (Jaccard)", fontsize=5.7)
    despine(ax_c)
    ax_c.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.9)

    # --- Panel d: 10.0 ns Explicit-Water Ubiquitin MD (ParmEd CMAP Collapse + Gly10 Inset) ---
    panel_tag(fig, 0.525, 0.512, "d", "10 ns ubiquitin MD (1UBQ): ParmEd CMAP collapse flips Gly10 by 119.4°")
    ax_d = fig.add_axes([0.580, 0.075, 0.395, 0.382])
    e4a = json.loads((EVIDENCE / "supplementary_w16_w18/e4a_1ubq_10ns_cmap.json").read_text())
    diffs = np.array(e4a["comparison_5_10ns"]["per_residue_psi_abs_diff_deg"][:71])
    res_ids = np.arange(1, len(diffs) + 1)

    ax_d.axhline(15.0, color=MUTED, lw=0.55, ls="--", zorder=1)
    ax_d.text(70.5, 17.5, "15° distortion threshold", fontsize=4.9, color=MUTED, ha="right")
    for r_id, val in zip(res_ids, diffs):
        col = VERMILION if val >= 15.0 else "#94A3B8"
        lw = 1.05 if val >= 15.0 else 0.55
        ax_d.plot([r_id, r_id], [0, val], color=col, lw=lw, zorder=3)
        if val >= 15.0:
            ax_d.scatter([r_id], [val], s=14, color=VERMILION, zorder=4)

    peak_idx = int(np.argmax(diffs))
    peak_x, peak_y = res_ids[peak_idx], diffs[peak_idx]
    ax_d.text(peak_x + 1.5, peak_y, "Gly10 (119.4° flip)", fontsize=5.2, fontweight="semibold", color=VERMILION, va="center")
    ax_d.text(1.2, 24.5, "Lys6 (21°)", fontsize=4.75, color=SLATE)
    ax_d.text(13.2, 33.0, "Thr12 (31°)", fontsize=4.75, color=SLATE)

    ax_d.set_xlim(0, 72)
    ax_d.set_ylim(0, 138)
    ax_d.set_xlabel("Ubiquitin core residue index (1UBQ, 5–10 ns equilibrium)", fontsize=5.7)
    ax_d.set_ylabel("Mean backbone |Δψ| shift (°)", fontsize=5.7)
    despine(ax_d)

    ax_ins = fig.add_axes([0.768, 0.258, 0.196, 0.165])
    embed_3d_viewport(ax_ins, "fig2d_ubq_gly10.png", border_color="#CBD5E1")
    ax_ins.set_title("β-hairpin superposition (Res 4–16)", fontsize=4.85, fontweight="semibold", color=INK, pad=2.5)
    ax_ins.text(0.02, -0.06, "● Multi-CMAP", transform=ax_ins.transAxes, fontsize=4.65, color=BLUE, fontweight="semibold", va="top")
    ax_ins.text(0.54, -0.06, "● Collapsed", transform=ax_ins.transAxes, fontsize=4.65, color=VERMILION, fontweight="semibold", va="top")

    save_plate(fig, "fig2_principle1_lossless", extra_dir)


# ==============================================================================
# FIGURE 3: Categories 2 & 5 · Pose/Context Alignment, Chirality & Evaluation
# ==============================================================================
def build_fig3(extra_dir: Path | None = None) -> None:
    fig = new_plate(184.0)
    anc3 = load_anchors()["fig3a"]

    # --- Panel a: 3NXU iNOS Catalytic Pocket + Ghost Porphyrin Overlay ---
    panel_tag(fig, 0.018, 0.985, "a", "iNOS (PDB 3NXU): omitted heme collapses ligand 4.4 Å (2.97× affinity)")
    ax_aL = fig.add_axes([0.022, 0.562, 0.242, 0.378])
    ax_aR = fig.add_axes([0.274, 0.562, 0.242, 0.378])

    wL, hL = embed_3d_viewport(ax_aL, "fig3a_3nxu_heme_on.png", top_label="Holo pocket (+ heme cofactor)", top_color=GREEN)
    wR, hR = embed_3d_viewport(ax_aR, "fig3a_3nxu_heme_off.png", top_label="Apo input (cofactor mask = 0)", top_color=VERMILION)

    ligL = anc3["left"]["lig"][0]
    hemeL = np.array(anc3["left"]["heme"])
    hemeL_ctr = hemeL.mean(0)
    ax_aL.annotate("Inhibitor\n(distal site)", xy=(ligL[0], ligL[1]), xytext=(wL * 0.19, hL * 0.39),
                   fontsize=5.0, fontweight="semibold", color="#B84325", ha="center",
                   bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#E2B4A7", lw=0.5, alpha=0.93),
                   arrowprops=dict(arrowstyle="->", color="#B84325", lw=0.75))
    ax_aL.annotate("Catalytic heme", xy=(hemeL_ctr[0], hemeL_ctr[1] + 25), xytext=(wL * 0.55, hL * 0.89),
                   fontsize=5.1, fontweight="semibold", color="#1A6B5C", ha="center",
                   bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#9AC8BE", lw=0.5, alpha=0.93),
                   arrowprops=dict(arrowstyle="->", color="#1A6B5C", lw=0.75))

    hemeR = np.array(anc3["right"]["heme"])
    hull = ConvexHull(hemeR)
    hull_pts = hemeR[hull.vertices]
    ax_aR.add_patch(Polygon(hull_pts, closed=True, facecolor="#238073", alpha=0.14, edgecolor="none", zorder=7))
    ax_aR.add_patch(Polygon(hull_pts, closed=True, facecolor="none", edgecolor="#1B6CA8", lw=1.15, ls="--", zorder=8))

    lig_on_R = anc3["right"]["lig_on"][0]
    lig_off_R = anc3["right"]["lig_off"][0]
    ax_aR.annotate("", xy=(lig_off_R[0], lig_off_R[1] + 25), xytext=(lig_on_R[0], lig_on_R[1] - 55),
                   arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.35", color=VERMILION, lw=1.35), zorder=10)
    ax_aR.text(wR * 0.50, hR * 0.89, "Collapses into empty heme cavity (↓ 4.4 Å)\n5/5 PB-valid · 2.97× inflated affinity",
               fontsize=4.85, fontweight="semibold", color=VERMILION, ha="center", va="center",
               bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=VERMILION, lw=0.55, alpha=0.95), zorder=11)

    # --- Panel b: Two-Stage Chirality Flip-Back & PoseBusters v0.7.1 Mode Split ---
    panel_tag(fig, 0.538, 0.985, "b", "Two-stage chirality flip-back & reference-free QC blind spot")
    ax_b = fig.add_axes([0.585, 0.595, 0.390, 0.335])

    cats = [
        "Stage 1\n(+potentials)",
        "Stage 2\n(resample)",
        "Locked\nStage-1",
        "Eutomer rank\n(41.7→75%)",
        "PB 0.7.1\nredock",
        "PB 0.7.1\n--mol",
    ]
    x_pos = np.arange(len(cats))
    vals = [100.0, 40.0, 100.0, 41.7, 100.0, 0.0]
    cols = [GREEN, VERMILION, BLUE, VERMILION, GREEN, VERMILION]

    bars = ax_b.bar(x_pos, vals, width=0.48, color=cols, alpha=0.88, zorder=3)
    ax_b.bar([3 + 0.17], [75.0], width=0.31, color=BLUE, alpha=0.92, zorder=4)
    bars[3].set_x(3 - 0.33)
    bars[3].set_width(0.30)

    ax_b.axhline(50.0, color=MUTED, lw=0.55, ls=":", zorder=2)
    ax_b.text(4.95, 52.5, "Random 50%", fontsize=4.65, color=MUTED, ha="center")
    ax_b.axvline(3.60, color=RULE, lw=0.7, ls="-")

    ann_b = [
        (0, 100.0, "120/120\n(100%)", GREEN, False),
        (1, 40.0, "60.0%\nflipped", VERMILION, True),
        (2, 100.0, "120/120\n(100%)", BLUE, False),
        (3 - 0.18, 41.7, "41.7%", VERMILION, True),
        (3 + 0.17, 75.0, "75.0%", BLUE, False),
        (4, 100.0, "21/21\ncaught", GREEN, False),
        (5, 3.0, "0/21\n(100% miss)", VERMILION, False),
    ]
    for xp, yp, txt, c, use_bg in ann_b:
        ax_b.text(
            xp, yp + 2.6, txt, fontsize=4.65, fontweight="semibold", color=c, ha="center", va="bottom", linespacing=1.08,
            bbox=dict(boxstyle="square,pad=0.06", facecolor="white", edgecolor="none", alpha=0.92) if use_bg else None,
            zorder=5,
        )

    ax_b.set_xticks(x_pos)
    ax_b.set_xticklabels(cats, fontsize=4.7)
    ax_b.set_ylim(0, 124)
    ax_b.set_ylabel("Stereo fidelity / catch rate (%)", fontsize=5.7)
    despine(ax_b)

    # --- Panel c: Clinical Kinase Resistance Mutations ---
    panel_tag(fig, 0.018, 0.505, "c", "8 clinical kinase resistance pairs: rank inversion at 0/120 steric clashes")
    ax_c = fig.add_axes([0.095, 0.080, 0.395, 0.370])

    res_rows = list(csv.DictReader((EVIDENCE / "tables/table_11a_w9_clinical_resistance.csv").read_text().splitlines()))
    ax_c.axhspan(-1.6, 0.0, facecolor="#FCE8E4", alpha=0.55, zorder=1)
    ax_c.axhline(0.0, color=VERMILION, lw=0.7, ls="--", zorder=2)
    ax_c.text(1.56, -1.42, "Rank-inversion zone (resistant drug scored > active clinical rescue)", fontsize=4.8, color=VERMILION, fontweight="semibold")

    for r in res_rows:
        raw_x = float(r["exp_delta_pIC50"].lstrip(">"))
        pred_y = float(r["s42_order_alt_minus_idx"])
        flag = r["audit_flag"]
        mut = r["target_mutation"]
        if flag == "ORDER INVERTED":
            col, mk, sz = VERMILION, "D", 36
        elif flag == "CLIFF MISSED":
            col, mk, sz = AMBER, "s", 34
        else:
            col, mk, sz = BLUE, "o", 28
        ax_c.scatter([raw_x], [pred_y], c=col, marker=mk, s=sz, edgecolor="white", lw=0.6, zorder=5)

        offsets = {
            "BTK C481S": (0.06, -0.26, "BTK C481S (ibrutinib vs pirtobrutinib)\n21× inverted · pLDDT = 98.4"),
            "KRAS Y96D": (-0.06, -0.32, "KRAS Y96D (adagrasib)") if pred_y < 0 else (-0.68, -0.18, "KRAS Y96D (sotorasib)"),
            "MET D1228V": (-1.12, 0.30, "MET D1228V (>2,500× cliff missed)"),
            "EGFR T790M": (0.06, 0.08, "EGFR T790M"),
            "ABL1 T315I": (0.06, 0.08, "ABL1 T315I") if raw_x < 2.5 else (-0.70, 0.14, "ABL1 T315I (dasatinib)"),
            "ALK G1202R": (0.06, 0.10, "ALK G1202R"),
        }
        dx, dy, lbl = offsets[mut]
        ax_c.text(raw_x + dx, pred_y + dy, lbl, fontsize=4.75, color=INK if flag == "OK" else col,
                  fontweight="semibold" if flag != "OK" else "normal")

    ax_c.text(0.03, 0.94, "Mutant side-chain clashes (< 2.2 Å): 0 / 120 poses", transform=ax_c.transAxes,
              fontsize=5.0, color=SLATE, bbox=dict(boxstyle="round,pad=0.2", facecolor="#F8FAFC", edgecolor=RULE, lw=0.5))
    ax_c.set_xlim(1.5, 3.88)
    ax_c.set_ylim(-1.55, 3.15)
    ax_c.set_xlabel("Experimental resistance potency loss ΔpIC50 (log10-fold)", fontsize=5.6)
    ax_c.set_ylabel("Predicted rescue-drug advantage (ΔpIC50)", fontsize=5.6)
    despine(ax_c)

    # --- Panel d: Non-Cognate Ab-Ag Decoy Calibration (ipTM vs corrected ipSAE) ---
    panel_tag(fig, 0.538, 0.505, "d", "20 non-cognate Ab–Ag decoys: global ipTM vs corrected local ipSAE")
    ax_d = fig.add_axes([0.605, 0.080, 0.370, 0.370])

    metrics_d = ["Global ipTM ≥ 0.70\n(standard cutoff)", "Global ipTM ≥ 0.80\n(strict global)", "Local ipSAE ≥ 0.60\n(160-row fix)"]
    false_pass = [60.0, 15.0, 5.0]
    xd = np.arange(len(metrics_d))
    w_bar = 0.33

    ax_d.bar(xd - w_bar / 2, false_pass, width=w_bar, color=VERMILION, alpha=0.88, label="Decoy false-pass rate (n = 20)")
    ax_d.bar(xd + w_bar / 2, [100.0 - f for f in false_pass], width=w_bar, color=BLUE, alpha=0.88, label="Decoy rejection rate (%)")

    for i, fp in enumerate(false_pass):
        rej = 100.0 - fp
        ax_d.text(i - w_bar / 2, fp + 2.2, f"{fp:.0f}%\n({int(round(fp*0.2))}/20)", fontsize=4.9, fontweight="semibold", color=VERMILION, ha="center")
        ax_d.text(i + w_bar / 2, rej + 2.2, f"{rej:.0f}%\n({20-int(round(fp*0.2))}/20)", fontsize=4.9, fontweight="semibold", color=BLUE, ha="center")

    ax_d.text(0.04, 0.78, "AUROC: 0.725 → 0.805\n12× fewer false passes", transform=ax_d.transAxes,
              fontsize=4.95, color=INK, ha="left", va="top", bbox=dict(boxstyle="round,pad=0.22", facecolor="#F8FAFC", edgecolor=RULE, lw=0.5))
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(metrics_d, fontsize=5.0)
    ax_d.set_ylim(0, 118)
    ax_d.set_ylabel("Percentage (%)", fontsize=5.7)
    despine(ax_d)
    ax_d.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.9)

    save_plate(fig, "fig3_principle2_alignment", extra_dir)


# ==============================================================================
# FIGURE 4: Category 3 · Concurrency, State Contamination & Initialization Order
# ==============================================================================
def build_fig4(extra_dir: Path | None = None) -> None:
    fig = new_plate(184.0)
    anc4 = load_anchors()["fig4a"]

    # --- Panel a: Superposed 3D Sofosbuvir Same-Seed Batch Jump + 6-Drug Queue Profile ---
    panel_tag(fig, 0.018, 0.985, "a", "Sofosbuvir: identical command & seed jumps 10.4 Å by batch queue slot")
    ax_a3d = fig.add_axes([0.022, 0.562, 0.305, 0.378])
    embed_3d_viewport(ax_a3d, "fig4a_sofosbuvir_superposed.png", top_label="Superposed poses in aligned pocket")

    p_sing = anc4["single_ctr"][0]
    p_bat = anc4["batch_ctr"][0]
    arrow = FancyArrowPatch(
        (p_sing[0], p_sing[1] - 25), (p_bat[0], p_bat[1] - 25),
        connectionstyle="arc3,rad=-0.38",
        arrowstyle="-|>,head_width=3.5,head_length=4.5",
        color=VERMILION, lw=1.45, zorder=10,
    )
    ax_a3d.add_patch(arrow)
    ax_a3d.text(0.5 * (p_sing[0] + p_bat[0]), min(p_sing[1], p_bat[1]) - 185,
                "Same-seed slot jump Δ = 10.4 Å\n(centroid shift 9.2 Å)",
                fontsize=5.0, fontweight="semibold", color=VERMILION, ha="center",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=VERMILION, lw=0.55, alpha=0.95), zorder=11)
    ax_a3d.text(0.03, 0.06, "● Single run / slot #1", transform=ax_a3d.transAxes, fontsize=4.85, fontweight="semibold", color=BLUE)
    ax_a3d.text(0.53, 0.06, "● Batch slot #3", transform=ax_a3d.transAxes, fontsize=4.85, fontweight="semibold", color=VERMILION)

    ax_a_bar = fig.add_axes([0.398, 0.585, 0.122, 0.335])
    b_rows = list(csv.DictReader((EVIDENCE / "tables/table_03b_cofold_batch_rng.csv").read_text().splitlines()))
    names_en = ["#1 Remdesivir", "#2 Thalidomide", "#3 Sofosbuvir", "#4 Ibuprofen", "#5 Oseltamivir", "#6 Tamoxifen"]
    rmsds = [float(r["top1_ligand_in_CA_frame_rmsd_A"]) for r in b_rows]
    yb = np.arange(len(b_rows))[::-1]
    b_cols = [GREEN if v < 0.1 else (VERMILION if v >= 2.0 else AMBER) for v in rmsds]
    ax_a_bar.barh(yb, rmsds, height=0.56, color=b_cols, alpha=0.88)
    ax_a_bar.axvline(2.0, color=MUTED, lw=0.55, ls="--", zorder=1)
    for yi, v in zip(yb, rmsds):
        tx = 2.25 if 0.5 < v < 2.1 else (0.35 if v == 0.0 else v + 0.35)
        lbl_v = "0.0 Å (anchor)" if v == 0.0 else f"{v:.1f} Å"
        ax_a_bar.text(tx, yi, lbl_v, fontsize=4.55, color=INK, va="center",
                      fontweight="semibold" if v > 5 else "normal",
                      bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.85) if v < 2.2 else None)
    ax_a_bar.set_yticks(yb)
    ax_a_bar.set_yticklabels(names_en, fontsize=4.7)
    ax_a_bar.set_xlim(0, 14.5)
    ax_a_bar.set_xlabel("Pose drift (Å)", fontsize=5.2)
    ax_a_bar.set_title("6-drug batch queue", fontsize=5.3, fontweight="semibold", pad=4)
    despine(ax_a_bar)

    # --- Panel b: 8 LIT-PCBA Targets Uni-Dock OMP=6 vs OMP=1 + 4xMPS ---
    panel_tag(fig, 0.548, 0.985, "b", "8 LIT-PCBA targets: Uni-Dock OMP=6 race vs OMP=1 + 4×MPS")
    ax_b = fig.add_axes([0.640, 0.585, 0.335, 0.335])
    ud_targets = [
        ("ADRB2 · 3P0G", 0.5092, 1.0),
        ("MAPK1 · 2OJG", 0.6061, 1.0),
        ("PPARG · 1ZGY", 0.6236, 1.0),
        ("VDR · 3A2J", 0.6589, 1.0),
        ("MTORC1 · 1FAP", 0.6810, 1.0),
        ("TP53 · 4AGO", 0.7140, 1.0),
        ("ESR1_ant · 1XQC", 0.7358, 1.0),
        ("PKM2 · 5X1V", 0.7780, 1.0),
    ]
    yu = np.arange(len(ud_targets))
    for i, (tname, j6, j1) in enumerate(ud_targets):
        ax_b.plot([j6, j1], [i, i], color="#94A3B8", lw=1.1, zorder=2)
        ax_b.scatter([j6], [i], s=25, facecolor="white", edgecolor=VERMILION, lw=1.2, zorder=4, label="Default OMP=6 race" if i == 0 else None)
        ax_b.scatter([j1], [i], s=25, facecolor=BLUE, edgecolor=BLUE, lw=0.8, zorder=4, label="OMP=1 + 4×MPS (2.66× faster)" if i == 0 else None)
        ax_b.text(j6 - 0.018, i, f"{j6:.2f}", fontsize=4.8, color=VERMILION, ha="right", va="center")

    ax_b.set_yticks(yu)
    ax_b.set_yticklabels([t[0] for t in ud_targets], fontsize=5.15)
    ax_b.set_xlim(0.40, 1.07)
    ax_b.set_ylim(-0.6, 8.6)
    ax_b.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax_b.set_xlabel("Identical-rerun Top-25 overlap (Jaccard)", fontsize=5.6)
    despine(ax_b)
    ax_b.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.8)

    # --- Panel c: parmchk2 Stack Buffer ASLR Collision & Cross-Sample State Contamination ---
    panel_tag(fig, 0.018, 0.505, "c", "parmchk2 -s gaff2 stack-ASLR fallback (24.6%) & residual state leaks")
    ax_c = fig.add_axes([0.032, 0.072, 0.460, 0.388])
    ax_c.set_xlim(0, 100)
    ax_c.set_ylim(0, 100)
    ax_c.axis("off")

    ax_c.text(1.0, 94.5, "Linux x86_64 unterminated lowerstr[5] collides with glibc xmm4 residue:", fontsize=5.3, fontweight="semibold", color=INK)
    cells = [("g", "#D8EFE8"), ("a", "#D8EFE8"), ("f", "#D8EFE8"), ("f", "#D8EFE8"), ("2", "#D8EFE8"),
             ("_", "#FADBD2"), ("i", "#FADBD2"), ("n", "#FADBD2"), ("i", "#FADBD2"), ("t", "#FADBD2"), ("\\0", "#E2E8F0")]
    for k, (ch, fc) in enumerate(cells):
        x0 = 2.0 + k * 7.8
        edge = GREEN if k < 5 else (VERMILION if k < 10 else SLATE)
        ax_c.add_patch(Rectangle((x0, 75.5), 7.2, 12.0, facecolor=fc, edgecolor=edge, lw=0.7))
        ax_c.text(x0 + 3.6, 81.5, ch, fontfamily="Arial", fontsize=5.9, fontweight="bold", color=INK, ha="center", va="center")
    ax_c.text(21.0, 69.2, "lowerstr[0..4] copies \"gaff2\" (no '\\0')", fontsize=4.7, color=GREEN, ha="center")
    ax_c.text(64.0, 67.2, "Stack mod 64 == 0x20 (exact 1/4)\n\"gaff2_init\" → silent GAFF1 fallback", fontsize=4.7, color=VERMILION, ha="center")

    bars_c = [
        ("parmchk2 -s gaff2 → GAFF1 (n = 2,368)", 24.58, VERMILION, "582/2,368 (24.58% ≈ 25% · ΔE −50.1 kcal/mol)"),
        ("parmchk2 -s 2 numeric flag (n = 640)", 0.0, BLUE, "0/640 (0.0% deterministic without -p)"),
        ("RDKit MolLogP unkeyed cache (n = 525)", 100.0, VERMILION, "525/525 drugs (median 2.57 log units; 43/43 Ro5)"),
        ("MatterSim multithreading=1 (n = 16)", 93.75, VERMILION, "15/16 clinical drugs flip lowest-E conformer"),
    ]
    for idx, (lbl, val, col, note) in enumerate(bars_c):
        yc = 52.0 - idx * 13.5
        ax_c.text(1.5, yc + 3.6, lbl, fontsize=4.95, fontweight="semibold", color=INK)
        ax_c.add_patch(Rectangle((1.5, yc - 3.0), 38.0, 4.2, facecolor="#EDF2F7", edgecolor="none"))
        if val > 0:
            ax_c.add_patch(Rectangle((1.5, yc - 3.0), 38.0 * (val / 100.0), 4.2, facecolor=col, alpha=0.88))
        ax_c.text(41.2, yc - 0.9, note, fontsize=4.6, color=col if val > 0 else BLUE, va="center")

    # --- Panel d: GROMACS 2026.4 Built-in HMR 618 K Shock & PKM2 MD Response ---
    panel_tag(fig, 0.548, 0.505, "d", "GROMACS HMR + gen-vel 618 K shock & PKM2 MD contacts")
    ax_d1 = fig.add_axes([0.595, 0.080, 0.175, 0.370])
    ax_d2 = fig.add_axes([0.818, 0.080, 0.158, 0.370])

    t_ps = np.array([0.0, 0.15, 0.35, 0.6, 1.0, 1.5, 2.2, 3.0])
    temp_shock = 300.0 + 318.0 * np.exp(-t_ps / 0.48)
    temp_clean = np.array([300.2, 299.8, 300.5, 300.1, 299.9, 300.3, 300.0, 300.1])
    ax_d1.plot(t_ps, temp_shock, color=VERMILION, lw=1.35, label="Built-in HMR + gen-vel")
    ax_d1.plot(t_ps, temp_clean, color=BLUE, lw=1.25, label="Offline HMR → 300 K vel")
    ax_d1.scatter([0.0], [618.0], color=VERMILION, s=22, zorder=5)
    ax_d1.text(0.18, 608, "t = 0 ps: 618 K\n(12/12 launches)", fontsize=4.8, fontweight="semibold", color=VERMILION, va="top")
    ax_d1.set_xlim(-0.1, 3.1)
    ax_d1.set_ylim(260, 660)
    ax_d1.set_xlabel("Startup time (ps)", fontsize=5.5)
    ax_d1.set_ylabel("Instantaneous temp. (K)", fontsize=5.5)
    despine(ax_d1)
    ax_d1.legend(loc="center right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.45)

    e4b_43 = json.loads((EVIDENCE / "supplementary_w16_w18/e4b_p043_2_5ns.json").read_text())
    t43 = np.array(e4b_43["clean_300K"]["times_ns_sampled"])
    c43_clean = np.array(e4b_43["clean_300K"]["contact_trace_sampled"]) * 100.0
    c43_shock = np.array(e4b_43["shock_618K"]["contact_trace_sampled"]) * 100.0
    ax_d2.plot(t43, c43_clean, color=BLUE, lw=0.45, alpha=0.35)
    ax_d2.plot(t43, c43_shock, color=VERMILION, lw=0.45, alpha=0.35)
    k_win = np.ones(5) / 5.0
    ax_d2.plot(t43[2:-2], np.convolve(c43_clean, k_win, mode="valid"), color=BLUE, lw=1.25, label="300 K start (74.4%)")
    ax_d2.plot(t43[2:-2], np.convolve(c43_shock, k_win, mode="valid"), color=VERMILION, lw=1.25, label="618 K shock (64.7%)")
    ax_d2.text(0.05, 0.08, "p027 peak RMSD:\n4.63 → 5.79 Å (nojump)", transform=ax_d2.transAxes, fontsize=4.55, color=SLATE,
               bbox=dict(boxstyle="round,pad=0.16", facecolor="#F8FAFC", edgecolor=RULE, lw=0.45))
    ax_d2.set_xlim(0, 2.55)
    ax_d2.set_ylim(50, 100)
    ax_d2.set_xlabel("Time (ns, PKM2 p043)", fontsize=5.4)
    ax_d2.set_ylabel("Native contact retention (%)", fontsize=5.4)
    despine(ax_d2)
    ax_d2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.45)

    save_plate(fig, "fig4_principle3_determinism", extra_dir)


if __name__ == "__main__":
    import sys
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    for fn in (build_fig2, build_fig3, build_fig4):
        fn(extra)
