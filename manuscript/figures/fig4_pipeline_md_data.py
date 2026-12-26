"""Docking replays, PME settings and distinct dataset hygiene endpoints."""

from collections import Counter
from pathlib import Path
import re

from plotting import BLUE, GREEN, INK, LIGHT, MUTED, ORANGE, Plate, only, shade


def docking(p):
    data = p.data.read("tier2_probes/wave2_unidock_vs_decision_impact.json",
                       "comparisons/*/b64_*, fixed_omp1_cross_batch_and_mps/*/{topk,pose_flip_gt2A_frac,n_common}")
    comp = data["comparisons"]
    cross = comp["fixed_omp1_cross_batch_and_mps"]
    reference, = {k.split("_vs_")[0] for k in cross}
    batch = reference.split("_")[0]
    groups = []
    for name in ("default_omp6", "fixed_omp1"):
        omp = name.split("omp")[-1]
        for key, row in comp[name].items():
            if key.startswith(batch + "_"):
                workers = key.split("_w")[-1]
                groups.append((f"OMP = {omp}   ·   {batch}, {workers} worker" + ("" if key == reference else "s"),
                               row["n_pairs"], row["per_rep"][0]["n_common"],
                               [row[f"mean_{k}_jaccard"] for k in row["per_rep"][0]["topk"]]
                               + [row["mean_pose_flip_gt2A_frac"]]))
    for key, row in cross.items():
        other = key.split("_vs_")[1].split("_")[0]
        if int(other[1:]) > int(batch[1:]):
            groups.append((f"Fixed OMP   ·   {batch} → {other}", len([row]), row["n_common"],
                           [v["jaccard"] for v in row["topk"].values()] + [row["pose_flip_gt2A_frac"]]))
    sample = next(iter(cross.values()))
    k_labels = [f"Top {key.removeprefix('top')}" for key in sample["topk"]]
    threshold = re.search(r"gt(\d+)A", next(k for k in sample if k.startswith("pose_flip")))[1]
    n, = {n for _, _, n, _ in groups}
    p.title("a", 10, 14, "Uni-Dock  ·  decision stability under replay")
    p.text(508, 14, f"3HTB, n = {n} ligands", 7.5, MUTED, ha="right")
    p.text(10, 37, "Replay or batch change", 7.2, MUTED, True)
    p.text(170, 37, "Pairs", 7.2, MUTED, True, "center")
    for x, name in zip([231, 305, 379, 465], k_labels + [f"Flip >{threshold} Å"], strict=True):
        p.text(x, 37, name, 7.2, MUTED, True, "center")
    for i, (label, pairs, _, values) in enumerate(groups):
        y = 55 + i * 17
        p.text(10, y, label, 7.4)
        p.text(170, y, pairs, ha="center")
        for j, (x, value) in enumerate(zip([231, 305, 379, 465], values, strict=True)):
            flip = j == len(k_labels)
            p.rect(x - 36, y - 7.5, 72, 15, shade(ORANGE if flip else BLUE, 0.05 + value * 0.32))
            p.text(x, y, f"{value:.1%}" if flip else f"{value:.4f}", 7.5, INK, True, "center")
    p.text(10, 154, "Fixed-reference means. Blue shows top-set Jaccard similarity. Orange shows the binding-mode flip fraction.", 7, MUTED)
    peer = p.data.worker("codex_w2", lambda d: reference in d.get("within", {}).get("omp6", {})
                         and d.get("manifest", {}).get("pdb") == "3HTB",
                         "within/omp6/b64_w1/summary/{n_pairs,estimates/top10_jaccard},input_checks/unique_inchi_keys")
    if peer:
        if peer["input_checks"]["unique_inchi_keys"] != n:
            raise ValueError("The all-pair library and fixed-reference library differ")
        report = peer["within"]["omp6"][reference]["summary"]
        estimate = report["estimates"]["top10_jaccard"]
        ci, = (key for key in estimate if key.startswith("ci"))
        a, b = estimate[ci]
        p.text(10, 166, f"All-pair check for the first row (n = {report['n_pairs']} pairs)    "
               f"{k_labels[0]} Jaccard {estimate['mean']:.4f}    {ci[2:]}% run-bootstrap CI [{a:.4f}, {b:.4f}].",
               7, MUTED)


def dynamics(p):
    workers = p.data.read("tier1_public/md_workers.csv", "series,variant,rep,mesh_end,cutoff_end_nm")
    stats = p.data.read("decision_impact/tier1_quantitative_summary.json",
                        "md_pme_grid_and_cutoff_drift/gromacs_auto_pme")["md_pme_grid_and_cutoff_drift"]["gromacs_auto_pme"]
    rows = p.data.read("tier1_public/summary.csv", "md and md_fixed, 1UBQ/gromacs_w4, n, rate, rate_q1, rate_q3")
    ledger = p.data.read("findings_ledger.json", "findings/*/tool (GROMACS version)")
    engine = next(r["tool"].split(" & ")[0] for r in ledger["findings"] if r["tool"].startswith("GROMACS"))
    settings = Counter((int(r["mesh_end"]), float(r["cutoff_end_nm"])) for r in workers if r["series"] == "md")
    if sum(settings.values()) != stats["n_trajectories"] or len(settings) != stats["n_unique_meshes"]:
        raise ValueError("Check auto-PME grid and cutoff pairings")
    p.title("b", 10, 184, f"{engine}  ·  electrostatic settings and throughput")
    p.text(10, 204, f"Auto-PME across loads (n = {sum(settings.values())})", 7.5, bold=True)
    p.text(10, 221, "Grid", 7, MUTED, True)
    p.text(54, 221, "Cutoff (nm)", 7, MUTED, True)
    p.text(126, 221, "Trajectories", 7, MUTED, True)
    for i, ((mesh, cutoff), count) in enumerate(sorted(settings.items())):
        y = 238 + i * 15
        p.text(10, y, f"{mesh}³")
        p.text(64, y, f"{cutoff:.3f}")
        p.rect(126, y - 3.2, 75 * count / max(settings.values()), 6.4, BLUE)
        p.text(126 + 75 * count / max(settings.values()) + 5, y, count, 7.2, bold=True)
    p.line(242, 198, 242, 293)
    variant = "gromacs_w4"
    series = [only(rows, series=s, case="1UBQ", variant=variant) for s in ("md", "md_fixed")]
    n, = {r["n"] for r in series}
    p.text(258, 204, f"1UBQ  ·  {variant.split('_w')[1]} workers (n = {n} runs per policy)", 7.5, bold=True)
    p.text(258, 221, "Aggregate ns/day, median with interquartile range", 7, MUTED)
    lo = min(float(r["rate_q1"]) for r in series)
    hi = max(float(r["rate_q3"]) for r in series)
    x = lambda v: 347 + 147 * (v - lo) / (hi - lo)
    for i, (r, label, color) in enumerate(zip(series, ("Auto-PME", "Fixed + MPS"), (ORANGE, GREEN), strict=True)):
        y = 241 + 31 * i
        low, mid, high = (float(r[k]) for k in ("rate_q1", "rate", "rate_q3"))
        p.text(258, y, label, 7.4, bold=True)
        p.interval(x(low), x(high), y, color)
        p.dot(x(mid), y, color, 5)
        p.text(347, y + 11, f"{mid:,.1f}   [{low:,.1f}, {high:,.1f}]", 7.1, MUTED)
    contrast = "Each grid is paired with its observed cutoff. The throughput comparison uses matched worker counts."
    if (p.data.root / "codex_w4/w4_gromacs_pme.csv").is_file():
        launches = p.data.read("codex_w4/w4_gromacs_pme.csv",
                               "series,variant,launches,launches_with_multiple_endpoints")
        auto, fixed = (only(launches, series=r["series"], variant=variant) for r in series)
        contrast = (f"Launches with mixed final settings at this worker count    Auto-PME "
                    f"{auto['launches_with_multiple_endpoints']}/{auto['launches']}    "
                    f"Fixed PME {fixed['launches_with_multiple_endpoints']}/{fixed['launches']}.")
    p.text(10, 304, contrast, 7, MUTED)


def hygiene(p):
    ledger = p.data.read("findings_ledger.json", "findings/*/{tool,quantitative_error} (version and BoltzGen desynchronization)")
    text = next(r["quantitative_error"] for r in ledger["findings"] if r["tool"].startswith("BoltzGen (De Novo"))
    counts = [(int(a), int(b)) for a, b in re.findall(r"(\d+)/(\d+)", text)]
    entries = [(label, *pair) for label, pair in zip(
        ("BoltzGen  ·  CIF/CSV sample mismatch", "BoltzGen  ·  B-factor desynchronization"), counts, strict=True)]
    cyc = p.data.worker("codex_w4", lambda d: d.get("dataset") == "CycPeptMPDB-4D" and
                        {"entries", "counts"} <= d.get("entry_results", {}).keys(),
                        "entry_results/{entries,counts/heavy_graph,counts/elemental_formula}")
    if cyc:
        result = cyc["entry_results"]
        for key, label in (("heavy_graph", "heavy-atom graph"), ("elemental_formula", "elemental formula")):
            entries.append((f"{cyc['dataset']}  ·  {label}", result["counts"][key], result["entries"]))
    p.title("c", 10, 330, "Export and dataset discrepancies")
    p.text(508, 330, "Affected / evaluated", 7.2, MUTED, ha="right")
    for i, (label, k, n) in enumerate(entries):
        y = 351 + i * 16
        p.text(10, y, label, 7.3)
        p.rect(216, y - 3.5, 180, 7, LIGHT)
        p.rect(216, y - 3.5, 180 * k / n, 7, ORANGE)
        p.text(456, y, f"{k:,}/{n:,}", 7.3, bold=True, ha="right")
        p.text(508, y, f"{k/n:.2%}", 7.3, ha="right")


def build():
    p = Plate(414)
    docking(p)
    dynamics(p)
    hygiene(p)
    return p


if __name__ == "__main__":
    build().save(Path(__file__).stem)
