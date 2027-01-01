#!/usr/bin/env python3
"""Build Nature Computational Science Figure 1 (v2: 116 tools, 647 root causes, 170 controls).

Reproduces the 4-panel OncoPrint + Sankey + Bubble architecture of v1 Fig 1,
updated 100% programmatically from registry/master_silent_failures_registry.json:
  a, Four representative failure scenes (cropped at full resolution from v1 illustrated header)
  b, 19 failure patterns x 116 evaluated tools panorama matrix with top failure bars,
     downward passed-control bars, left category proportions, and right site/tool bars
  c, Three-column Sankey tracing 647 root causes from implementation layer -> 6 categories -> 4 output classes
  d, 5 x 6 affected-tools-per-layer bubble matrix + layer-attributed fix-status bars
"""
from __future__ import annotations

import csv
import glob
import json
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MplPath
import numpy as np
from PIL import Image

from style_en import (
    CAT_COLORS, EVIDENCE, INK, MUTED, REPO_ROOT, RULE, SLATE, V1_FIG1_JPG,
    despine, new_plate, panel_tag, record_provenance, save_plate, write_provenance_manifest,
)

PATTERN_SHORT = {
    "M01": "Fixed-column & non-standard field I/O",
    "M02": "Unphysical isomers from auto-cleaning",
    "M03": "Force-field & unit conversion loss",
    "M04": "Order-sensitive graph/SMILES chirality",
    "M05": "Decoupled generation & scoring poses",
    "M06": "Dropped charge, cofactor or PBC context",
    "M07": "Alchemical force overwrite & solver flip",
    "M08": "Cross-sample cache leak & input mutation",
    "M09": "Thread race, shared RNG & batch bleed",
    "M10": "Uninitialized memory, async or init order",
    "M11": "Geometric, PBC & statistical singularities",
    "M12": "Solvated energy exceeds FP32 mantissa",
    "M13": "Unmasked compiler sum (zero force error)",
    "M14": "FP8 interface collapse hidden by medians",
    "M15": "Flawed metric formula or rotation/mirror",
    "M16": "Reference-free blindspot or zero-fill",
    "M17": "Confidence miscalibration & split leakage",
    "M18": "Downstream version pin or release lag",
    "M19": "Upgrade regression & unmerged open bugs",
}

CAT_SHORT = {
    "C1": "Structure I/O &\nforce-field conv.",
    "C2": "Cross-stage pose\n& context mismatch",
    "C3": "Concurrency &\nresidual state",
    "C4": "Low precision &\ngraph compilation",
    "C5": "Evaluation metrics\n& benchmarks",
    "C6": "Dependency pins\n& release lag",
}

CAT_SANKEY = {
    "C1": "Structure I/O & FFs",
    "C2": "Cross-stage context",
    "C3": "Concurrency & state",
    "C4": "Low precision & JIT",
    "C5": "Metrics & benchmarks",
    "C6": "Version lag & pins",
}

LAYER_HEADERS = [
    ("L1", "JIT &\ngraphs"),
    ("L2", "Quantum & ML\npotentials"),
    ("L3", "Co-folding, design\n& structure search"),
    ("L4", "Docking &\ncheminformatics"),
    ("L5", "MD, force fields &\nfree energy"),
]

LAYER_SHORT_D = {
    "L1": "Graphs & JIT base",
    "L2": "QM & ML potentials",
    "L3": "Co-folding & search",
    "L4": "Docking & cheminfo",
    "L5": "MD, FFs & free energy",
}

PATTERN_ORDER = [
    ("C1", ["M01", "M02", "M03", "M04"]),
    ("C2", ["M05", "M06", "M07"]),
    ("C3", ["M08", "M09", "M10"]),
    ("C4", ["M11", "M12", "M13", "M14"]),
    ("C5", ["M15", "M16", "M17"]),
    ("C6", ["M18", "M19"]),
]


def _short_tool_name(name: str) -> str:
    rep = {
        "PyTorch (torch.compile / Inductor)": "PyTorch Inductor",
        "PyTorch Geometric (PyG)": "PyTorch Geometric",
        "NVIDIA cuEquivariance": "cuEquivariance",
        "MACE (MACE-MP-0 / MACE-OFF23 / MACE-OMOL-0)": "MACE",
        "ASE (Atomic Simulation Environment)": "ASE",
        "tblite (GFN2-xTB)": "tblite",
        "RoseTTAFold-3 (RF3 / Foundry)": "RoseTTAFold-3",
        "RFdiffusion3 (Foundry)": "RFdiffusion3",
        "ESM (ESM2 / ESM3)": "ESM2 / ESM3",
        "US-align / TM-score": "US-align",
        "PyMOL Open-Source": "PyMOL",
        "ChEMBL Structure Pipeline": "ChEMBL Pipeline",
        "AmberTools (antechamber / parmchk2 / cpptraj / tleap / pdb4amber / MMPBSA.py)": "AmberTools",
        "OpenFF Toolkit & Interchange (Sage)": "OpenFF Interchange",
        "openmmforcefields": "openmmforcefields",
        "PDB2PQR & PROPKA": "PDB2PQR / PROPKA",
        "Packmol & pdb-tools": "Packmol / pdb-tools",
        "FreeSASA & Gemmi": "FreeSASA / Gemmi",
        "MDAnalysis & MDTraj (Biotraj)": "MDAnalysis / MDTraj",
        "BioPython, Biotite & ProDy": "Biopython / Biotite",
        "OpenFE Ecosystem (OpenFE / gufe / Kartograf / Lomap / OpenMMTools / IndustryBenchmarks2024)": "OpenFE Suite",
        "pymbar & alchemlyb": "pymbar / alchemlyb",
        "Public Bioactivity & Permeability Benchmarks (LIT-PCBA / CycPeptMPDB-4D / PyTDC / Polaris)": "LIT-PCBA / TDC",
        "scikit-fingerprints (skfp)": "scikit-fingerprints",
        "NVIDIA BioNeMo Framework": "NVIDIA BioNeMo",
        "OpenADMET-Models": "OpenADMET",
        "DeePMD-kit v3": "DeePMD-kit",
    }
    return rep.get(name, name)


def _draw_checkmark(ax, cx: float, cy: float, sx: float = 0.22, sy: float = 0.22, lw: float = 0.55) -> None:
    """Draw a crisp vector checkmark (zero font-glyph dependency in PDF/PNG)."""
    xs = [cx - sx, cx - 0.18 * sx, cx + sx]
    ys = [cy + 0.05 * sy, cy + sy, cy - sy]
    ax.plot(xs, ys, color="#334155", lw=lw, solid_capstyle="round", solid_joinstyle="round", zorder=5)


def _sankey_ribbon(ax, x0, y0_lo, y0_hi, x1, y1_lo, y1_hi, color, alpha=0.28):
    xm = 0.5 * (x0 + x1)
    verts = [
        (x0, y0_hi),
        (xm, y0_hi), (xm, y1_hi), (x1, y1_hi),
        (x1, y1_lo),
        (xm, y1_lo), (xm, y0_lo), (x0, y0_lo),
        (x0, y0_hi),
    ]
    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=color, edgecolor="none", alpha=alpha, zorder=2))


def _load_language_map() -> tuple[dict[str, str], list[str]]:
    lang_map: dict[str, str] = {}
    lang_sources: list[str] = []
    for p in sorted(glob.glob(str(EVIDENCE / "native_core_hunt" / "native_core_candidates*.csv"))):
        lang_sources.append(Path(p).resolve().relative_to(REPO_ROOT.resolve()).as_posix())
        with open(p, encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                lang_map[row["id"]] = row.get("language", "")
    return lang_map, lang_sources


def _classify_sankey_nodes(recs: list[dict], lang_map: dict[str, str]):
    """Deterministic implementation-layer and output-class assignment across all 647 records."""
    r9_ids = {f"NC-{i}" for i in range(502, 538)} | {"ISS-63"}
    impl_by_rec: dict[str, str] = {}
    out_by_rec: dict[str, str] = {}

    for r in recs:
        oid = r["origin_id"]
        cat = r["macro_category"]
        pat = r["pattern_id"]
        sids = set(r["software_ids"])

        # Implementation layer: Python modeling/eval vs Compiled C/C++/Fortran/CUDA/Rust vs File formats & datasets
        if oid in r9_ids:
            lang = lang_map.get(oid, "Python")
            impl = "Compiled" if "C++" in lang else "Python"
        elif "SW-83" in sids or "SW-103" in sids or r["location"].startswith(("PDBQT", "Docked", "CONECT")):
            impl = "Format"
        elif oid in lang_map:
            lang = lang_map[oid]
            if lang == "ForceField" or (cat == "C1" and pat == "M01" and any(k in r["location"].lower() for k in (".sdf", ".mol2", ".pdb", ".gro", ".cif", "v2000", "v3000")) and "Python" not in lang and "C++" not in lang):
                impl = "Format"
            elif any(k in lang for k in ("C++", "C", "Fortran", "CUDA", "Cython", "Rust")):
                impl = "Compiled"
            else:
                impl = "Python"
        else:
            loc = (r["location"] + " " + r["tool"]).lower()
            if any(k in loc for k in ("pdbqt", "v2000", "conect", "mmcif", "lit-pcba", "cycpept", "thrombin", "tdc", "benchmark", "smarts")):
                impl = "Format"
            elif any(k in loc for k in ("gromacs", "openmm", "parmchk", "uni-dock", "gpu4pyscf", "inductor", "fp8", "fp32", "cueq", "triton", "cuda")):
                impl = "Compiled"
            else:
                impl = "Python"

        # Dataset/file-format native records (e.g. benchmark structures, force-field files, PDB/SDF format specs)
        if impl == "Python" and oid not in r9_ids and ("SW-83" in sids or "thrombin" in r["location"].lower() or "lit-pcba" in r["tool"].lower() or "cycpept" in r["tool"].lower()):
            impl = "Format"
        impl_by_rec[r["atlas_id"]] = impl

        # Corrupted output class
        mech = (r["mechanism_summary"] + " " + r["quantitative_impact"]).lower()
        if oid in r9_ids:
            if cat == "C1" or oid == "NC-531":
                out_cls = "Structure"
            elif cat == "C3":
                out_cls = "Irrepro"
            elif oid in ("NC-516", "NC-517", "NC-518", "ISS-63", "NC-519", "NC-520", "NC-521", "NC-530"):
                out_cls = "Energy"
            else:
                out_cls = "Ranking"
        elif cat == "C1":
            out_cls = "Energy" if pat == "M03" else "Structure"
        elif cat == "C2":
            if pat == "M05" or any(k in mech for k in ("eutomer", "ranking", "affinity", "score", "contact", "recall", "filter")):
                out_cls = "Ranking"
            else:
                out_cls = "Energy"
        elif cat == "C3":
            out_cls = "Irrepro"
        elif cat == "C4":
            if pat == "M14":
                out_cls = "Structure"
            elif any(k in mech for k in ("clash", "rmsd", "rank", "score", "auc")):
                out_cls = "Ranking"
            else:
                out_cls = "Energy"
        elif cat == "C5":
            out_cls = "Ranking"
        else:  # C6
            if any(k in mech for k in ("sequence", "chain", "residue", "stereo", "chiral", "atom", "smiles", "cif")):
                out_cls = "Structure"
            elif any(k in mech for k in ("seed", "thread", "cache", "race", "order")):
                out_cls = "Irrepro"
            elif any(k in mech for k in ("rank", "score", "metric", "split", "calibrat", "p=", "benchmark", "auc")):
                out_cls = "Ranking"
            else:
                out_cls = "Energy"
        out_by_rec[r["atlas_id"]] = out_cls

    return impl_by_rec, out_by_rec


def build_fig1(extra_dir: Path | None = None) -> None:
    reg = json.loads((REPO_ROOT / "registry" / "master_silent_failures_registry.json").read_text(encoding="utf-8"))
    sw_list = reg["software_inventory"]
    recs = reg["records"]
    ctls = reg["controls"]
    s = reg["summary"]
    n_sw = s["audited_components_total"]
    n_s1 = s["all_s1_rows_total"]

    fig = new_plate(234.0)

    # ==========================================================================
    # Panel a: Full-res crop of the illustrated 4-scene header from v1 Fig 1,
    # with v2 sample-1 pLDDT correction read directly from w11 CSV (v1 untouched)
    # ==========================================================================
    w11_s1 = next(
        r for r in csv.DictReader((EVIDENCE / "codex_w11" / "w11_multichain_precision_samples.csv").open(encoding="utf-8"))
        if r["engine"] == "boltz" and r["mode"] == "fp8" and r["seed"] == "12011"
        and r["name"] == "1AHW" and r["choice"] == "1" and r["reference"] == "fp32"
    )
    plddt_s1 = float(w11_s1["plddt"])

    im_v1 = Image.open(V1_FIG1_JPG).convert("RGB")
    w_v1, _h_v1 = im_v1.size
    im_a = im_v1.crop((0, 0, w_v1, 428))
    ax_a = fig.add_axes([0.008, 0.788, 0.984, 0.207])
    ax_a.imshow(im_a)
    # Replace only the scene-2 bottom subtitle so 64.3 Å (sample 1) pairs with sample-1 pLDDT 85.4
    ax_a.add_patch(Rectangle((470, 391), 258, 22, facecolor="white", edgecolor="none", zorder=4))
    ax_a.text(
        598.0, 402.0,
        f"Zero native contacts; sample-1 pLDDT = {plddt_s1:.1f}",
        ha="center", va="center", fontsize=3.85, color="#7A5B85",
        fontfamily="DejaVu Sans", zorder=5,
    )
    ax_a.axis("off")

    # ==========================================================================
    # Panel b: 19 failure patterns x 116 evaluated tools OncoPrint panorama matrix
    # ==========================================================================
    panel_tag(fig, 0.012, 0.783, "b", "")

    cell_sev: dict[tuple[str, str], str] = {}
    tool_bar = defaultdict(lambda: [0, 0, 0])
    for r in recs:
        m = r["pattern_id"]
        is_lag = r["category"] == "historical_or_open_issue"
        is_sev = r["severity"] in ("CRITICAL", "CATASTROPHIC")
        for sid in r["software_ids"]:
            if is_lag:
                tool_bar[sid][2] += 1
                if (sid, m) not in cell_sev:
                    cell_sev[(sid, m)] = "lag"
            elif is_sev:
                tool_bar[sid][0] += 1
                cell_sev[(sid, m)] = "severe"
            else:
                tool_bar[sid][1] += 1
                if cell_sev.get((sid, m)) != "severe":
                    cell_sev[(sid, m)] = "moderate"

    ctl_count = Counter()
    for c in ctls:
        for sid in c["software_ids"]:
            ctl_count[sid] += 1

    layer_groups: list[tuple[str, str, list[dict]]] = []
    for ly, ltitle in LAYER_HEADERS:
        grp = [sw for sw in sw_list if sw["layer"] == ly]
        grp.sort(key=lambda sw: (
            -(tool_bar[sw["software_id"]][0] + tool_bar[sw["software_id"]][1] + tool_bar[sw["software_id"]][2]),
            -tool_bar[sw["software_id"]][0],
            -ctl_count[sw["software_id"]],
            sw["name"].lower(),
        ))
        layer_groups.append((ly, ltitle, grp))

    col_x: list[float] = []
    col_sw: list[dict] = []
    layer_spans: list[tuple[str, str, float, float, int]] = []
    x_cur = 0.0
    gap_ly = 2.6
    for ly, ltitle, grp in layer_groups:
        x_start = x_cur
        for sw in grp:
            col_x.append(x_cur)
            col_sw.append(sw)
            x_cur += 1.0
        layer_spans.append((ly, ltitle, x_start, x_cur - 1.0, len(grp)))
        x_cur += gap_ly
    total_x = x_cur - gap_ly

    row_y: list[float] = []
    row_info: list[tuple[str, str]] = []
    cat_spans: list[tuple[str, float, float]] = []
    y_cur = 0.0
    gap_cat = 0.72
    for c_code, m_list in PATTERN_ORDER:
        y_top = y_cur
        for m_code in m_list:
            row_y.append(y_cur)
            row_info.append((c_code, m_code))
            y_cur += 1.0
        cat_spans.append((c_code, y_top, y_cur - 1.0))
        y_cur += gap_cat
    total_y = y_cur - gap_cat

    # Wider left gutter so category labels and pattern labels never touch
    mat_left = 0.285
    mat_width = 0.575
    top_bot = 0.706
    top_h = 0.052
    mat_bot = 0.365
    mat_h = 0.330

    # 1) Top stacked failure bars + downward tool-level S2 passed-control bars (exact unclipped heights)
    max_ctl = max(ctl_count.values()) if ctl_count else 1
    ax_top = fig.add_axes([mat_left, top_bot, mat_width, top_h])
    ax_top.set_xlim(-0.8, total_x + 0.4)
    ax_top.set_ylim(-(max_ctl + 1.5), 31.0)
    ax_top.axhline(0, color=INK, lw=0.55, zorder=5)

    for x, sw in zip(col_x, col_sw):
        sid = sw["software_id"]
        y0 = 0.0
        cat_c = Counter()
        for r in recs:
            if sid in r["software_ids"]:
                cat_c[r["macro_category"]] += 1
        for cc in ("C1", "C2", "C3", "C4", "C5", "C6"):
            v = cat_c[cc]
            if v > 0:
                ax_top.add_patch(Rectangle((x - 0.36, y0), 0.72, v, facecolor=CAT_COLORS[cc][0], edgecolor="none", alpha=0.88, zorder=3))
                y0 += v
        nc = ctl_count[sid]
        if nc > 0:
            ax_top.add_patch(Rectangle((x - 0.36, -nc), 0.72, nc, facecolor="#009E73", edgecolor="none", alpha=0.82, zorder=3))

    for ly, ltitle, xs, xe, cnt in layer_spans:
        ax_top.plot([xs - 0.35, xe + 0.35], [30.2, 30.2], color=INK, lw=0.85, clip_on=False)
        lbl_h = f"{ltitle} ({cnt})"
        ax_top.text(0.5 * (xs + xe), 31.6, lbl_h, fontsize=4.45, fontweight="bold", color=INK, ha="center", va="bottom", linespacing=1.08, clip_on=False)

    ax_top.set_yticks([0, 10, 20, 30])
    ax_top.set_yticklabels(["0", "10", "20", "30"], fontsize=4.4)
    ax_top.set_xticks([])
    ax_top.spines["top"].set_visible(False)
    ax_top.spines["right"].set_visible(False)
    ax_top.spines["bottom"].set_visible(False)
    ax_top.spines["left"].set_linewidth(0.5)
    ax_top.text(-6.0, 16.0, "Detected\nfailures", fontsize=4.65, fontweight="semibold", color=INK, ha="right", va="center")
    ax_top.text(-6.0, -0.5 * max_ctl, f"S2 controls\n(n={len(ctls)})", fontsize=4.15, fontweight="semibold", color="#009E73", ha="right", va="center")

    # 2) Main 19 x 116 OncoPrint Matrix
    ax_m = fig.add_axes([mat_left, mat_bot, mat_width, mat_h])
    ax_m.set_xlim(-0.8, total_x + 0.4)
    ax_m.set_ylim(total_y + 0.35, -0.55)
    ax_m.axis("off")

    for r_idx, (c_code, m_code) in enumerate(row_info):
        ry = row_y[r_idx]
        for _ly, _lt, xs, xe, _cnt in layer_spans:
            ax_m.add_patch(Rectangle((xs - 0.45, ry - 0.42), (xe - xs) + 0.90, 0.84, facecolor="#F5F7FA", edgecolor="none", zorder=1))

    r9_sw_ids = {"SW-111", "SW-112", "SW-113", "SW-114", "SW-115", "SW-116"}
    for r_idx, (c_code, m_code) in enumerate(row_info):
        ry = row_y[r_idx]
        dark_c, light_c = CAT_COLORS[c_code]
        for x, sw in zip(col_x, col_sw):
            sid = sw["software_id"]
            st = cell_sev.get((sid, m_code))
            if st == "severe":
                ax_m.add_patch(Rectangle((x - 0.37, ry - 0.38), 0.74, 0.76, facecolor=dark_c, edgecolor="none", zorder=3))
            elif st == "moderate":
                ax_m.add_patch(Rectangle((x - 0.37, ry - 0.38), 0.74, 0.76, facecolor=light_c, edgecolor="none", zorder=3))
            elif st == "lag":
                ax_m.add_patch(Rectangle((x - 0.37, ry - 0.38), 0.74, 0.76, facecolor="#788496", edgecolor="none", zorder=3))
                ax_m.plot([x - 0.33, x + 0.33], [ry + 0.33, ry - 0.33], color="white", lw=0.45, zorder=4)

    # Note: Verified S2 clean controls (n=170) are recorded at tool level (downward green bars
    # in ax_top) without heuristic empty-cell checkmark placement inside the 19x116 pattern grid.

    # Concise bottom rotated tool labels (<= 18 chars so they stay cleanly above y=0.295!)
    for x, sw in zip(col_x, col_sw):
        sid = sw["software_id"]
        tot = sum(tool_bar[sid])
        is_r9 = sid in r9_sw_ids
        lbl = _short_tool_name(sw["name"])
        ax_m.text(
            x, total_y + 0.72, lbl,
            fontsize=3.35, rotation=90, ha="center", va="top",
            fontweight="bold" if (tot >= 10 or is_r9) else "normal",
            color="#0F4C81" if is_r9 else INK,
            clip_on=False,
        )

    # 3) Left category brackets (x=0..42) & 19 pattern names (x=45..99) — zero overlap!
    ax_left = fig.add_axes([0.008, mat_bot, mat_left - 0.012, mat_h])
    ax_left.set_xlim(0, 100)
    ax_left.set_ylim(total_y + 0.35, -0.55)
    ax_left.axis("off")

    by_mac = s["by_macro_category"]
    for c_code, y_top, y_bot in cat_spans:
        dark_c, _ = CAT_COLORS[c_code]
        ym = 0.5 * (y_top + y_bot)
        ax_left.add_patch(Rectangle((0.8, y_top - 0.36), 1.4, (y_bot - y_top) + 0.72, facecolor=dark_c, edgecolor="none"))
        ax_left.text(3.4, ym - 0.25, CAT_SHORT[c_code], fontsize=4.35, fontweight="bold", color=dark_c, ha="left", va="center", linespacing=1.12)
        bm = by_mac[c_code]
        pct = round(bm["affected_components_pct"])
        ax_left.text(3.4, ym + (0.88 if (y_bot - y_top) >= 2 else 0.70), f"{bm['affected_components']}/{n_sw} tools ({pct}%)",
                     fontsize=3.85, color=MUTED, ha="left", va="center")

    for r_idx, (c_code, m_code) in enumerate(row_info):
        ry = row_y[r_idx]
        ax_left.text(99.0, ry, PATTERN_SHORT[m_code], fontsize=4.05, color=INK, ha="right", va="center")

    # 4) Right margin bars: Root causes & Affected tools
    ax_rt = fig.add_axes([mat_left + mat_width + 0.005, mat_bot, 0.130, mat_h])
    ax_rt.set_xlim(0, 100)
    ax_rt.set_ylim(total_y + 0.35, -0.55)
    ax_rt.axis("off")

    ax_rt.text(22, -1.15, "Root causes", fontsize=4.65, fontweight="bold", color=INK, ha="center", va="bottom", clip_on=False)
    ax_rt.text(74, -1.15, "Affected tools", fontsize=4.65, fontweight="bold", color=INK, ha="center", va="bottom", clip_on=False)

    max_sites = max(by_mac[c]["patterns"][m]["total"] for c, m in row_info)
    max_tools = max(by_mac[c]["patterns"][m]["affected_components"] for c, m in row_info)

    for r_idx, (c_code, m_code) in enumerate(row_info):
        ry = row_y[r_idx]
        pm = by_mac[c_code]["patterns"][m_code]
        dark_c, light_c = CAT_COLORS[c_code]
        tot_s = pm["total"]
        crit_s = pm["critical"]
        aff_t = pm["affected_components"]
        pct_t = round(100.0 * aff_t / n_sw)

        w_all = 30.0 * (tot_s / max_sites)
        w_cr = 30.0 * (crit_s / max_sites)
        if c_code == "C6":
            ax_rt.add_patch(Rectangle((2, ry - 0.32), max(w_all, 0.7), 0.64, facecolor="#788496", edgecolor="none"))
        else:
            ax_rt.add_patch(Rectangle((2, ry - 0.32), max(w_all, 0.7), 0.64, facecolor=light_c, edgecolor="none"))
            if crit_s > 0:
                ax_rt.add_patch(Rectangle((2, ry - 0.32), w_cr, 0.64, facecolor=dark_c, edgecolor="none"))
        ax_rt.text(34.0, ry, f"{tot_s}", fontsize=4.2, fontweight="semibold" if tot_s >= 50 else "normal", color=INK, ha="left", va="center")

        w_t = 21.0 * (aff_t / max_tools)
        ax_rt.add_patch(Rectangle((52, ry - 0.32), max(w_t, 0.7), 0.64, facecolor=dark_c if c_code != "C6" else "#788496", alpha=0.82, edgecolor="none"))
        ax_rt.text(74.8, ry, f"{aff_t} ({pct_t}%)", fontsize=4.05, color=SLATE, ha="left", va="center")

    # Legend strip cleanly placed below tool labels
    ax_leg = fig.add_axes([0.14, 0.270, 0.74, 0.020])
    ax_leg.set_xlim(0, 100)
    ax_leg.set_ylim(0, 10)
    ax_leg.axis("off")
    leg_items = [
        (0, "#2D3A4B", "Severe silent failure", False, False),
        (19, "#9BA8B8", "Moderate silent failure", False, False),
        (39, "#788496", "Version lag / open issue", True, False),
        (61, "#009E73", "S2 controls (tool track)", False, False),
        (82, "#0F4C81", "Blue label: Round-9 added", False, False),
    ]
    for lx, col, lbl, hatch, chk in leg_items:
        ax_leg.add_patch(Rectangle((lx, 2.2), 1.9, 5.4, facecolor=col, edgecolor="#64748B", lw=0.45))
        if hatch:
            ax_leg.plot([lx + 0.15, lx + 1.75], [2.4, 7.4], color="white", lw=0.6)
        if chk:
            ax_leg.plot([lx + 0.40, lx + 0.85, lx + 1.55], [4.9, 3.1, 6.7], color="#334155", lw=0.7)
        ax_leg.text(lx + 2.6, 4.9, lbl, fontsize=4.45, color="#0F4C81" if "Round-9" in lbl else INK, va="center")

    # ==========================================================================
    # Panel c: Three-Column Sankey (shifted right so left labels never clip!)
    # ==========================================================================
    panel_tag(fig, 0.012, 0.256, "c", "")
    ax_c = fig.add_axes([0.008, 0.020, 0.482, 0.222])
    ax_c.set_xlim(0, 100)
    ax_c.set_ylim(0, 108)
    ax_c.axis("off")

    lang_map, lang_sources = _load_language_map()
    impl_by_rec, out_by_rec = _classify_sankey_nodes(recs, lang_map)

    impl_order = [("Python", "Python modeling &\nevaluation", "#3F6D9E"),
                  ("Compiled", "Compiled\nC/C++/CUDA", "#2C3E50"),
                  ("Format", "File formats &\ndatasets", "#64748B")]
    cat_order = ["C1", "C2", "C3", "C4", "C5", "C6"]
    out_order = [("Structure", "Altered structure\n& chirality", "#1B6E5C"),
                 ("Energy", "Corrupted energy\n& forces", "#2C63A3"),
                 ("Irrepro", "Irreproducible\noutputs", "#B5651D"),
                 ("Ranking", "Inverted rankings\n& QC", "#B23A2B")]

    impl_cnt = Counter(impl_by_rec.values())
    cat_cnt = Counter(r["macro_category"] for r in recs)
    out_cnt = Counter(out_by_rec.values())
    flow_ic = Counter((impl_by_rec[r["atlas_id"]], r["macro_category"]) for r in recs)
    flow_co = Counter((r["macro_category"], out_by_rec[r["atlas_id"]]) for r in recs)

    x_i0, x_i1 = 23.0, 25.0
    x_c0, x_c1 = 41.5, 60.5
    x_o0, x_o1 = 76.5, 78.5

    ax_c.text(24.0, 104.5, "Implementation layer", fontsize=4.85, fontweight="bold", color=INK, ha="center")
    ax_c.text(51.0, 104.5, "Silent failure category", fontsize=4.85, fontweight="bold", color=INK, ha="center")
    ax_c.text(77.5, 104.5, "Corrupted output", fontsize=4.85, fontweight="bold", color=INK, ha="center")

    def _layout_col(keys, counts, gap):
        tot = sum(counts[k] for k in keys)
        usable = 95.0 - gap * (len(keys) - 1)
        pos = {}
        y = 98.5
        for k in keys:
            h = max(2.2, usable * (counts[k] / tot))
            pos[k] = (y - h, y)
            y -= h + gap
        return pos

    pos_i = _layout_col([k for k, _, _ in impl_order], impl_cnt, 3.0)
    pos_c = _layout_col(cat_order, cat_cnt, 2.2)
    pos_o = _layout_col([k for k, _, _ in out_order], out_cnt, 2.8)

    off_i_r = {k: pos_i[k][1] for k, _, _ in impl_order}
    off_c_l = {k: pos_c[k][1] for k in cat_order}
    off_c_r = {k: pos_c[k][1] for k in cat_order}
    off_o_l = {k: pos_o[k][1] for k, _, _ in out_order}

    for ik, _, _ in impl_order:
        for ck in cat_order:
            v = flow_ic[(ik, ck)]
            if v == 0:
                continue
            hi = (pos_i[ik][1] - pos_i[ik][0]) * (v / impl_cnt[ik])
            hc = (pos_c[ck][1] - pos_c[ck][0]) * (v / cat_cnt[ck])
            _sankey_ribbon(ax_c, x_i1, off_i_r[ik] - hi, off_i_r[ik], x_c0, off_c_l[ck] - hc, off_c_l[ck], CAT_COLORS[ck][0], alpha=0.28)
            off_i_r[ik] -= hi
            off_c_l[ck] -= hc

    for ck in cat_order:
        for ok, _, _ in out_order:
            v = flow_co[(ck, ok)]
            if v == 0:
                continue
            hc = (pos_c[ck][1] - pos_c[ck][0]) * (v / cat_cnt[ck])
            ho = (pos_o[ok][1] - pos_o[ok][0]) * (v / out_cnt[ok])
            _sankey_ribbon(ax_c, x_c1, off_c_r[ck] - hc, off_c_r[ck], x_o0, off_o_l[ok] - ho, off_o_l[ok], CAT_COLORS[ck][0], alpha=0.28)
            off_c_r[ck] -= hc
            off_o_l[ok] -= ho

    for ik, ilbl, icol in impl_order:
        y0, y1 = pos_i[ik]
        ax_c.add_patch(Rectangle((x_i0, y0), x_i1 - x_i0, y1 - y0, facecolor=icol, edgecolor="none", zorder=4))
        pct = round(100.0 * impl_cnt[ik] / n_s1)
        ax_c.text(x_i0 - 1.2, 0.5 * (y0 + y1), f"{ilbl}\n{impl_cnt[ik]} ({pct}%)", fontsize=4.15, color=INK, ha="right", va="center", linespacing=1.15)

    for ck in cat_order:
        y0, y1 = pos_c[ck]
        ax_c.add_patch(Rectangle((x_c0, y0), x_c1 - x_c0, y1 - y0, facecolor=CAT_COLORS[ck][0], edgecolor="none", alpha=0.90, zorder=4))
        ax_c.text(0.5 * (x_c0 + x_c1), 0.5 * (y0 + y1), f"{CAT_SANKEY[ck]} ({cat_cnt[ck]})", fontsize=4.1, fontweight="bold", color="white", ha="center", va="center", zorder=5)

    for ok, olbl, ocol in out_order:
        y0, y1 = pos_o[ok]
        ax_c.add_patch(Rectangle((x_o0, y0), x_o1 - x_o0, y1 - y0, facecolor=ocol, edgecolor="none", zorder=4))
        pct = round(100.0 * out_cnt[ok] / n_s1)
        ax_c.text(x_o1 + 1.2, 0.5 * (y0 + y1), f"{olbl}\n{out_cnt[ok]} ({pct}%)", fontsize=4.15, color=INK, ha="left", va="center", linespacing=1.15)

    # Print exact Sankey totals for manifest sync
    print(f"Fig 1 Sankey totals ({n_s1}): impl={dict(impl_cnt)} | cat={dict(cat_cnt)} | out={dict(out_cnt)}")

    # ==========================================================================
    # Panel d: 5 x 6 Affected Tools per Layer Bubble Matrix + Fix-Status Bars
    # ==========================================================================
    panel_tag(fig, 0.502, 0.256, "d", "")

    ax_d1 = fig.add_axes([0.618, 0.056, 0.210, 0.174])
    ax_d2 = fig.add_axes([0.842, 0.056, 0.140, 0.174])

    layers_d = ["L1", "L2", "L3", "L4", "L5"]
    cats_d = ["C1", "C2", "C3", "C4", "C5", "C6"]
    cat_short_x = ["I/O & FFs", "Cross-stage", "Concurrency", "Precision/JIT", "Metrics/data", "Version lag"]

    ax_d1.set_xlim(-0.6, 5.6)
    ax_d1.set_ylim(4.65, -0.65)
    ax_d1.set_title("Affected tools per layer (%)", fontsize=4.9, fontweight="bold", color=INK, pad=5)

    layer_labels_y = []
    bar_data = []

    for r_i, ly in enumerate(layers_d):
        ly_sw = [sw["software_id"] for sw in sw_list if sw["layer"] == ly]
        n_ly = len(ly_sw)
        ly_set = set(ly_sw)
        layer_labels_y.append(f"{LAYER_SHORT_D[ly]} ({n_ly})")

        ly_recs = [r for r in recs if any(sid in ly_set for sid in r["software_ids"])]
        act = sum(1 for r in ly_recs if r["category"] == "active_verified")
        sec = sum(1 for r in ly_recs if r["category"] == "secondary_boundary")
        lag = sum(1 for r in ly_recs if r["category"] == "historical_or_open_issue")
        bar_data.append((act, sec, lag))

        for c_i, c_code in enumerate(cats_d):
            aff = len({sid for r in recs if r["macro_category"] == c_code for sid in r["software_ids"] if sid in ly_set})
            pct = 100.0 * aff / n_ly
            if aff == 0:
                ax_d1.scatter([c_i], [r_i], s=5, color="#CBD5E1", zorder=3)
            else:
                sz = 18.0 + (pct / 100.0) * 180.0
                ax_d1.scatter([c_i], [r_i], s=sz, color=CAT_COLORS[c_code][0], alpha=0.88, edgecolor="none", zorder=4)
                ax_d1.text(c_i, r_i + 0.43, f"{round(pct)}%", fontsize=3.95, color=CAT_COLORS[c_code][0], fontweight="semibold", ha="center", va="top")

    ax_d1.set_yticks(np.arange(5))
    ax_d1.set_yticklabels(layer_labels_y, fontsize=4.55, fontweight="semibold", color=INK)
    ax_d1.set_xticks(np.arange(6))
    ax_d1.set_xticklabels(cat_short_x, fontsize=4.35, rotation=32, ha="right")
    for tick, c_code in zip(ax_d1.get_xticklabels(), cats_d):
        tick.set_color(CAT_COLORS[c_code][0])
        tick.set_fontweight("semibold")
    ax_d1.grid(axis="both", color="#F1F5F9", lw=0.45)
    ax_d1.set_axisbelow(True)
    despine(ax_d1, left=False, bottom=False)
    ax_d1.tick_params(length=0)

    ax_d2.set_ylim(4.65, -0.65)
    ax_d2.set_xlim(0, 368)
    ax_d2.set_title("Root causes & fix status", fontsize=4.9, fontweight="bold", color=INK, pad=5)
    for r_i, (act, sec, lag) in enumerate(bar_data):
        tot = act + sec + lag
        ax_d2.barh(r_i, act, height=0.52, color="#2D3A4B", edgecolor="none", zorder=3)
        if sec > 0:
            ax_d2.barh(r_i, sec, left=act, height=0.52, color="#D97706", edgecolor="none", zorder=3)
        ax_d2.barh(r_i, lag, left=act + sec, height=0.52, color="#9BA8B8", edgecolor="none", zorder=3)
        pct_u = round(100.0 * act / max(1, tot))
        lbl = f"{tot} ({pct_u}%)" if tot >= 20 else f"{tot}"
        ax_d2.text(tot + 6, r_i, lbl, fontsize=4.35, fontweight="semibold", color=INK, va="center")

    n_act_all = sum(1 for r in recs if r["category"] == "active_verified")
    n_sec_all = sum(1 for r in recs if r["category"] == "secondary_boundary")
    n_lag_all = sum(1 for r in recs if r["category"] == "historical_or_open_issue")
    pct_head_all = 100.0 * n_act_all / n_s1
    pct_sec_all = 100.0 * n_sec_all / n_s1
    pct_lag_all = 100.0 * n_lag_all / n_s1
    ax_d2.add_patch(Rectangle((98, -0.64), 15, 0.22, facecolor="#2D3A4B", edgecolor="none"))
    ax_d2.text(118, -0.53, f"Unfixed HEAD ({n_act_all}, {pct_head_all:.1f}%)", fontsize=3.7, color=INK, va="center")
    ax_d2.add_patch(Rectangle((98, -0.34), 15, 0.22, facecolor="#D97706", edgecolor="none"))
    ax_d2.text(118, -0.23, f"Boundary ({n_sec_all}, {pct_sec_all:.1f}%)", fontsize=3.7, color="#B45309", va="center")
    ax_d2.add_patch(Rectangle((98, -0.04), 15, 0.22, facecolor="#9BA8B8", edgecolor="none"))
    ax_d2.text(118, 0.07, f"Open issue/lag ({n_lag_all}, {pct_lag_all:.1f}%)", fontsize=3.7, color=SLATE, va="center")

    ax_d2.set_yticks([])
    ax_d2.set_xticks([0, 100, 200, 300])
    ax_d2.set_xticklabels(["0", "100", "200", "300"], fontsize=4.4)
    ax_d2.set_xlabel("Root-cause failure sites", fontsize=4.7)
    despine(ax_d2, left=True, bottom=True)

    record_provenance(
        "Fig. 1a",
        [
            "manuscript/figures/fig1_atlas_overview.jpg",
            "evidence/codex_w11/w11_multichain_precision_samples.csv",
        ],
        f"Top 428-px illustrated 4-scene overview cropped from fig1_atlas_overview.jpg (byte-identical to v1 archive, no Matplotlib Lanczos resampling), with v2 scene-2 subtitle patched to matched 1AHW FP8 sample-1 pLDDT = {plddt_s1:.1f} (pairing with 64.33 A antigen-aligned Fab C-alpha centroid shift).",
    )
    record_provenance(
        "Fig. 1b",
        ["registry/master_silent_failures_registry.json"],
        f"19x{n_sw} panorama matrix ({n_s1} S1 records, {len(ctls)} S2 controls shown strictly on tool-level downward track).",
    )
    record_provenance(
        "Fig. 1c",
        ["registry/master_silent_failures_registry.json", *lang_sources],
        f"Rule-based implementation-layer (447/181/19) -> 6-category -> output-class (222/211/117/97) Sankey across all {n_s1} S1 records (implementation languages mapped from all {len(lang_sources)} native_core_candidates*.csv files).",
    )
    record_provenance(
        "Fig. 1d",
        ["registry/master_silent_failures_registry.json"],
        f"5x6 affected-tools-per-layer bubbles + 3-status layer bars strictly separating active_verified ({n_act_all}), secondary_boundary ({n_sec_all}), and historical_or_open_issue ({n_lag_all}).",
    )
    write_provenance_manifest(extra_dir=extra_dir)
    save_plate(fig, "fig1_atlas_overview", extra_dir)


if __name__ == "__main__":
    import sys
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    build_fig1(extra)
