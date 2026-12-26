"""A matched-workload comparison. Keep metered subtotals and replay endpoints distinct."""

from pathlib import Path

from plotting import BLUE, GREEN, INK, LIGHT, MUTED, ORANGE, Plate, ticks

COLORS = {"A": ORANGE, "B": BLUE, "C": GREEN}
NAMES = {"A": "Official", "B": "Reference", "C": "Certified replay"}


def endpoint_table(p, stacks):
    p.title("a", 10, 14, "Decision and integrity checks across public benchmarks")
    p.text(10, 35, "Independent fixtures", 7.2, MUTED, True)
    for j, letter in enumerate(stacks):
        x = 258 + j * 98
        p.line(x - 45, 46, x + 45, 46, COLORS[letter], 1.8)
        p.text(x, 35, f"{letter}   {NAMES[letter]}", 7.6, bold=True, ha="center")
    common = stacks["A"]["stages"]
    vs = common["screening"]
    co = common["stereo"]
    md = common["md"]
    values = lambda row, k: row[k]["value"]
    fraction = lambda row, key, total: f"{values(row,key)}/{values(row,total)}"

    groups = [
        ("screening", f"3HTB   ·   {values(vs, 'n_ligands')} ligands", [
            ("Top-10 Jaccard", lambda r: f"{values(r, 'mean_top10_jaccard'):.4f}"),
            ("Pose flips above 2 Å", lambda r: f"{values(r, 'mean_pose_flip_gt2A_frac'):.1%}")]),
        ("stereo", f"Boltz-2   ·   {values(co, 'n_drugs')} drugs × {values(co, 'samples_per_drug')} samples", [
            ("Correct stereo", lambda r: fraction(r, "n_stereo_pass", "n_predictions")),
            ("Stereo and geometry pass", lambda r: fraction(r, "n_joint_pass", "n_predictions")),
            ("Bond-length alerts", lambda r: fraction(r, "n_broken_bond_alerts", "n_predictions"))]),
        ("rescoring", f"Remdesivir   ·   {values(common['rescoring'], 'n_waters')} waters", [
            ("Binding Δ vs FP64 (kcal/mol)", lambda r: f"{values(r,'binding_delta_vs_fp64_kcal_mol'):+.2f}"
             if values(r, "binding_delta_vs_fp64_kcal_mol") else "Reference")]),
        ("md", f"1UBQ   ·   {values(md, 'n_replicas')} × {values(md, 'ns_per_replica')} ns", [
            ("Initial grid and cutoff retained", lambda r: fraction(
                r, "n_observed_initial_settings_retained", "n_observed_trajectories")),
            ("Throughput (ns/day)", lambda r: f"{values(r, 'ns_day'):,.1f}")]),
    ]
    y = 59
    for stage, title, metrics in groups:
        p.rect(9, y - 7, 500, 14, LIGHT)
        p.text(11, y, title, 7.5, bold=True)
        for label, fmt in metrics:
            y += 15
            p.text(20, y, label, 7.4)
            for j, stack in enumerate(stacks.values()):
                p.text(258 + j * 98, y, fmt(stack["stages"][stage]), 7.6, bold=True, ha="center")
        y += 18
    audit = stacks["C"]["stages"]["stereo"]["audit"]
    p.text(10, 256, f"Screening means use {values(vs,'n_replay_pairs')} replay pairs. C retries {values(audit,'n_fallback_triggered')} "
           f"of {values(audit,'n_total')} predictions for stereo and uses FP64 for rescoring.", 7, MUTED)
    p.text(10, 268, "MD fractions use observed worker trajectories. B projects serial cost from single-worker runs.", 7, MUTED)


def costs(p, stacks, x0, panel, key, name):
    p.title(panel, x0, 295, name)
    totals = [s["resources"]["screening_plus_md_" + key]["value"] for s in stacks.values()]
    axis = ticks(max(totals))
    x = lambda v: x0 + 30 + v / axis[-1] * 163
    for value in axis:
        p.line(x(value), 312, x(value), 370, LIGHT, 0.7)
        p.text(x(value), 379, f"{value:g}", 7, MUTED, ha="center")
    for i, (letter, total) in enumerate(zip(stacks, totals, strict=True)):
        y = 322 + 19 * i
        p.text(x0 + 6, y, letter, 7.8, bold=True)
        p.rect(x(0), y - 4.5, x(total) - x(0), 9, COLORS[letter])
        p.text(x(total) + 5, y, f"{total:.2f}", 7.4, bold=True)


def build():
    p = Plate(423)
    campaign = p.data.read("codex_w5/public_campaign_comparison.json",
                           "stacks/*/stages/*,stacks/*/resources/screening_plus_md_* (inline field provenance)")
    stacks = campaign["stacks"]
    endpoint_table(p, stacks)
    costs(p, stacks, 10, "b", "seconds", "Screening + MD time (s)")
    costs(p, stacks, 266, "c", "Wh", "Screening + MD energy (Wh)")
    p.text(10, 399, "Bars sum stage medians for equal work. No matching time or energy was recorded for co-folding or MACE-OFF23.", 7, MUTED)
    partial = stacks["C"]["resources"]
    ratio = partial["screening_plus_md_speedup_vs_B"]["value"]
    saving = partial["screening_plus_md_Wh_saved_vs_B_pct"]["value"]
    p.text(10, 411, f"Screening and MD only    Estimated speedup of C over B is {ratio:.2f}× with {saving:.1f}% less energy.", 7, INK, True)
    return p


if __name__ == "__main__":
    build().save(Path(__file__).stem)
