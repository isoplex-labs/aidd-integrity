"""Stereo identity and geometry are different endpoints. Keep distinct assay panels separate."""

from pathlib import Path

from plotting import BLUE, GREEN, INK, LIGHT, MUTED, ORANGE, Plate

MODES = ("boltz2_default", "boltz2_potentials")
SYMBOLS = {
    (True, True): (GREEN, "o", False, "Both pass"),
    (False, True): (ORANGE, "D", False, "PoseBusters pass, wrong stereo"),
    (False, False): (INK, "x", False, "Both fail"),
    (True, False): (BLUE, "s", True, "Stereo pass only"),
}


def cofold(p):
    data = p.data.read("tier2_probes/gpu_g2_cofold_fda_audit.json",
                       "summary_by_mode, records/*/{model_mode,drug,cif_basename,posebusters_all_pass,stereo_exact_match}")
    rows = [r for r in data["records"] if r["model_mode"] in MODES]
    drugs = list(dict.fromkeys(r["drug"] for r in rows))
    n, = {data["summary_by_mode"][mode]["n_predictions"] for mode in MODES}
    p.title("a", 10, 14, "Boltz-2  ·  stereo identity versus PoseBusters geometry")
    p.text(508, 14, f"n = {n} per mode", 7.5, MUTED, ha="right")
    for x, (color, marker, hollow, label) in zip((13, 102, 271, 368), SYMBOLS.values(), strict=True):
        p.dot(x, 35, color, 5.5, marker, hollow)
        p.text(x + 8, 35, label, 7.3)
    p.text(10, 55, "Drug", 7.2, MUTED, True)
    p.text(143, 55, "Default", 7.2, MUTED, True, "center")
    p.text(229, 55, "With potentials", 7.2, MUTED, True, "center")
    p.line(10, 64, 266, 64)
    for i, drug in enumerate(drugs):
        y = 76 + i * 15
        if i % 2:
            p.rect(9, y - 7.4, 257, 14.8, LIGHT)
        p.text(10, y, drug.replace("_", "-"))
        for j, mode in enumerate(MODES):
            samples = sorted((r for r in rows if r["drug"] == drug and r["model_mode"] == mode),
                             key=lambda r: r["cif_basename"])
            if len(samples) * len(drugs) != n:
                raise ValueError("Unequal sample counts in FDA panel")
            for k, r in enumerate(samples):
                color, shape, hollow, _ = SYMBOLS[r["stereo_exact_match"], r["posebusters_all_pass"]]
                p.dot(143 + j * 86 + (k - (len(samples) - 1) / 2) * 17, y, color, 5.6, shape, hollow)
    p.line(278, 49, 278, 162)
    p.text(291, 55, "Outcomes per mode", 7.5, bold=True)
    p.text(437, 55, "Default", 7, MUTED, True, "center")
    p.text(485, 55, "Potentials", 7, MUTED, True, "center")
    p.line(291, 64, 508, 64)
    for i, (title, field) in enumerate((
        ("Wrong stereo", "stereo_corrupted"),
        ("Geometry pass, wrong stereo", "posebusters_green_yet_stereo_corrupted"),
        ("All geometry checks pass", "posebusters_dock_pass"),
        ("Both checks pass", "joint"),
    )):
        y = 79 + i * 21
        p.text(291, y, title, 7.2)
        for j, mode in enumerate(MODES):
            summary = data["summary_by_mode"][mode]
            count = (summary["posebusters_dock_pass"] - summary["posebusters_green_yet_stereo_corrupted"]
                     if field == "joint" else summary[field])
            p.text(437 + 48 * j, y, f"{count}/{n}", 7.7, ORANGE if i < 2 and count else INK, True, "center")
    peer = p.data.worker("codex_w1", lambda d: all(
        {"n_predictions", "stereo_corrupted"} <= d.get("summary_by_mode", {}).get(m, {}).keys()
        for m in MODES), "summary_by_mode/*/{n_predictions,stereo_corrupted}")
    if peer:
        extra = [peer["summary_by_mode"][m] for m in MODES]
        p.text(10, 176, "Independent Boltz-2 panel, stereo failures (default / potentials)    " +
               "   /   ".join(f"{s['stereo_corrupted']} of {s['n_predictions']}" for s in extra), 7, MUTED)
        return
    # The fixed-seed batch MRE emits a list of cases with paired ranks.
    batch = p.data.worker("codex_w1", lambda rows: rows and all(
        isinstance(r, dict) and r.get("ranks") and all("stereo_changes" in q for q in r["ranks"])
        for r in rows), "*/ranks/*/stereo_changes", kind=list)
    if batch:
        slots = [r for group in batch for r in group["ranks"]]
        changed = sum(bool(r["stereo_changes"]) for r in slots)
        p.text(10, 176, f"Separate batch-order control    {changed}/{len(slots)} ranked outputs changed stereo between solo and batch runs.", 7, MUTED)
        return
    p.text(10, 176, "Each symbol is one archived prediction, ordered by output index. Controls below use independent panels.", 7, MUTED)


def chirality(p):
    panel = p.data.read("tier2_probes/fda_panel_20_crosstool_audit.json",
                        "drugs/*/{modality_class,af3_eval_FALSE_PASS_on_wrong_isomer}")
    focused = p.data.read("tier2_probes/wave1_af3_chiral_eval_bug.json",
                          "cases/*/{drug,true_stereoisomers_identical,af3_chiral_match_ON_WRONG_EPIMER}")
    controls = [r for r in focused["cases"] if "_P_" in r["drug"] and not r["true_stereoisomers_identical"]]
    drugs = panel["drugs"]
    groups = {"Chiral P": [], "Alkene E/Z": [], "Other": []}
    for d in drugs:
        key = d["modality_class"]
        group = "Chiral P" if key.startswith("chiral_P") else "Alkene E/Z" if key.startswith("EZ_") else "Other"
        groups[group].append(d["af3_eval_FALSE_PASS_on_wrong_isomer"])
    groups["All drugs"] = [v for values in groups.values() for v in values]
    p.title("b", 10, 204, "AlphaFold 3 chirality evaluator")
    p.text(10, 222, f"Wrong isomers accepted (n = {len(drugs)} drugs)", 7.3, MUTED)
    for i, (group, flags) in enumerate(groups.items()):
        y = 245 + i * 21
        p.text(10, y, group, 7.5, bold=group == "All drugs")
        p.rect(79, y - 4, 112, 8, LIGHT)
        p.rect(79, y - 4, 112 * sum(flags) / len(flags), 8, ORANGE)
        p.text(235, y, f"{sum(flags)}/{len(flags)}", 7.5, bold=True, ha="right")
    failed = sum(r["af3_chiral_match_ON_WRONG_EPIMER"] for r in controls)
    p.text(10, 333, f"The focused phosphorus test also accepted {failed}/{len(controls)}", 7, MUTED)
    p.text(10, 344, "wrong isomers. Overlapping controls are not pooled.", 7, MUTED)


def charge(p):
    rows = p.data.read("tier2_probes/wave1_fairchem_charge_parity.json",
                       "ionized_drugs/*/{drug,true_formal_charge,uma_assigned_charge,uma_assigned_spin,effective_n_electrons,quantum_parity_impossible}")["ionized_drugs"]
    failures = sum(row["quantum_parity_impossible"] for row in rows)
    mult, = {r["uma_assigned_spin"] for r in rows}
    p.line(250, 198, 250, 349)
    p.title("c", 265, 204, "FairChem UMA charge and spin")
    p.text(265, 222, f"Odd-electron singlets in {failures}/{len(rows)} ions (multiplicity {mult})", 7.3, MUTED)
    p.text(265, 242, "Ion", 7, MUTED, True)
    for x, name in [(382, "Input q"), (435, "UMA q"), (488, "Electrons")]:
        p.text(x, 242, name, 7, MUTED, True, "center")
    p.line(265, 250, 508, 250)
    for i, row in enumerate(rows):
        y = 260 + 15.5 * i
        if i % 2:
            p.rect(264, y - 7.6, 245, 15.2, LIGHT)
        p.text(265, y, row["drug"].split("_")[0])
        p.text(382, y, f"{row['true_formal_charge']:+d}", 7.5, ha="center")
        p.text(435, y, row["uma_assigned_charge"], ha="center")
        p.text(488, y, row["effective_n_electrons"], 7.5, ORANGE, True, "center")
    peer = p.data.worker("codex_w3", lambda d: "parity_failure" in d.get("uma", {}).get(
        "by_class", {}).get("all", {}).get("counts", {}), "uma/by_class/all/{n,counts/parity_failure}")
    if peer:
        group = peer["uma"]["by_class"]["all"]
        p.text(265, 357, f"Expanded panel    {group['counts']['parity_failure']}/{group['n']} parity failures", 7, MUTED)


def build():
    p = Plate(369)
    cofold(p)
    chirality(p)
    charge(p)
    return p


if __name__ == "__main__":
    build().save(Path(__file__).stem)
