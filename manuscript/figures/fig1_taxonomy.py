"""Five-layer ledger, tool-to-stage crosswalk and observed trigger conditions."""

from collections import Counter
from pathlib import Path
import re

from plotting import BLUE, GREEN, INK, LIGHT, MUTED, ORANGE, Plate, shade

LAYERS = {
    "COMPILER_KERNEL": ("Compiler and kernels", "Reduction masks and kernel dispatch"),
    "PRECISION_DYNAMICS": ("Precision and dynamics", "Rounding, energy resolution and diffusion"),
    "STEREO_TOPOLOGY": ("Molecular identity", "Stereochemistry, topology and charge"),
    "PIPELINE_CONCURRENCY": ("Pipeline and concurrency", "Sample identity, parsing and scheduling"),
    "MD_FREE_ENERGY_DATA": ("Simulation and data", "Electrostatics, analysis and benchmark labels"),
}
# Non-exclusive descriptive classification, based only on tools named by each ledger row.
STAGES = {
    "Screening": r"Uni-Dock|Meeko|PDBQT",
    "Folding / design": r"Fold|Boltz|BindCraft|MPNN|Protenix|PoseBusters",
    "Rescoring": r"MACE|MLIP|UMA|FairChem",
    "MD / free energy": r"OpenFE|GROMACS|OpenMM",
}
COLORS = {"CRITICAL": ORANGE, "HIGH": BLUE, "MEDIUM": GREEN, "LOW": MUTED}


def build():
    p = Plate(370)
    ledger = p.data.read("findings_ledger.json", "findings/*/{layer,tool,severity,triggered_by_default}")
    rows = ledger["findings"]
    if ledger["n_findings"] != len(rows) or any(
        not any(re.search(pattern, row["tool"], re.I) for pattern in STAGES.values()) for row in rows
    ):
        raise ValueError("Review the stage crosswalk for new ledger entries")
    layers = sorted({r["layer"] for r in rows})
    sev = Counter(r["severity"] for r in rows)
    p.title("a", 10, 14, "Silent integrity failures by execution layer")
    p.text(508, 14, f"n = {len(rows)} ledger entries", 7.5, MUTED, ha="right")
    for x, title in [(11, "Layer"), (167, "Invariant at risk"), (380, "Findings"), (453, "Default")]:
        p.text(x, 36, title, 7, MUTED, True)
    p.line(10, 45, 508, 45)
    for i, layer in enumerate(layers):
        lbl, key = layer.split("_", 1)
        y = 56 + i * 17
        name, description = LAYERS[key]
        items = [r for r in rows if r["layer"] == layer]
        if i % 2:
            p.rect(9, y - 8.5, 500, 17, shade(LIGHT, 0.75))
        p.text(11, y, lbl, 7.6, BLUE, True)
        p.text(31, y, name, 7.5, bold=True)
        p.text(167, y, description, 7.2)
        p.text(395, y, len(items), ha="center", bold=True)
        p.text(470, y, f"{sum(r['triggered_by_default'] for r in items)}/{len(items)}", ha="center")
    p.line(10, 134, 508, 134)
    p.title("b", 10, 154, "Severity across workflow stages")
    for i, (stage, pattern) in enumerate(STAGES.items()):
        x = 146 + i * 90
        p.text(x + 44, 175, stage, 7.2, bold=True, ha="center")
        for j, layer in enumerate(layers):
            y = 192 + j * 18
            if i == 0:
                p.text(11, y, LAYERS[layer.split("_", 1)[1]][0], 7.3)
            subset = Counter(r["severity"] for r in rows if r["layer"] == layer and re.search(pattern, r["tool"], re.I))
            highest = next((s for s in COLORS if subset[s]), None)
            color = COLORS[highest] if highest else LIGHT
            p.rect(x, y - 8, 88, 16, shade(color, 0.19 if highest else 0.65))
            label = " + ".join(f"{subset[s]} {s[0]}" for s in COLORS if subset[s]) or "–"
            p.text(x + 44, y, label, 7.4, INK if highest else MUTED, bool(highest), ha="center")
    p.text(10, 285, "Counts by named tool. A finding can span stages. Shading marks the highest severity in each cell.", 7, MUTED)
    p.title("c", 10, 310, "Trigger conditions")
    x = 285
    for s in COLORS:
        if sev[s]:
            p.rect(x, 307, 6, 6, COLORS[s])
            p.text(x + 10, 310, f"{s[0]}   {s.title()} (n = {sev[s]})", 7)
            x += 110
    for i, (name, flag) in enumerate([("Default settings", True), ("Other settings", False)]):
        y = 332 + i * 18
        counts = Counter(r["severity"] for r in rows if r["triggered_by_default"] == flag)
        p.text(11, y, name)
        x = 146
        for s in COLORS:
            w = 320 * counts[s] / len(rows)
            if w:
                p.rect(x, y - 4, w, 8, COLORS[s])
                x += w
        p.text(x + 6, y, f"{sum(counts.values())}/{len(rows)}", 7.4, bold=True)
    return p


if __name__ == "__main__":
    build().save(Path(__file__).stem)
