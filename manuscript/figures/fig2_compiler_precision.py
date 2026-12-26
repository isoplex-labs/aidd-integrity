"""Reduction masks, energy resolution and diffusion drift in separate fixtures."""

from pathlib import Path

from plotting import BLUE, GREEN, LIGHT, MUTED, ORANGE, RULE, Plate, only, ticks


def scatter_panel(p):
    raw = p.data.read("tier2_probes/gpu_g1_v2_fused_scatter_and_cueq.json",
                      "torch_version, part1_fused_single_slot_scatter/*/{n_corrupted,n_tested,rows}")
    cases = p.data.read("tier1_public/inductor_scatter.json", "cases/*/{eager,compiled,guarded}")["cases"]
    fused = raw["part1_fused_single_slot_scatter"]
    p.title("a", 10, 14, "Single-slot reductions with a missing tail mask")
    p.text(508, 14, "PyTorch " + raw["torch_version"].split("+")[0], 7.5, MUTED, ha="right")
    for x, label in [(10, "Reduction test"), (175, "Raw errors / lengths"), (342, "Guarded errors / lengths")]:
        p.text(x, 34, label, 7.2, MUTED, True)
    rows = []
    for k, display in (("mace_scatter_add", "MACE  ·  scatter_add"),
                       ("fairchem_uma_index_add", "UMA  ·  index_add"),
                       ("scatter_reduce_sum", "scatter_reduce  ·  sum")):
        entries = []
        for suffix in ("raw", "guarded2"):
            group = fused.get(f"{k}_fused_{suffix}")
            if group is None:
                entries.append(None)
            else:
                if len(group["rows"]) != group["n_tested"] or sum(r["corrupted"] for r in group["rows"]) != group["n_corrupted"]:
                    raise ValueError(f"Invalid fused counts for {k}")
                entries.append((group["n_corrupted"], group["n_tested"]))
        rows.append((display, entries))
    rows.append(("Independent scatter control", [
        (sum(r[col] != r["eager"] for r in cases), len(cases)) for col in ("compiled", "guarded")]))
    for i, (name, entries) in enumerate(rows):
        y = 51 + i * 15
        p.text(10, y, name)
        for x, color, entry in zip((175, 342), (ORANGE, GREEN), entries, strict=True):
            if entry is None:
                p.text(x, y, "Not measured", 7.2, MUTED)
                continue
            count, n = entry
            p.rect(x, y - 3, 113, 6, LIGHT)
            if count:
                p.rect(x, y - 3, 113 * count / n, 6, color)
            else:
                p.line(x, y - 4, x, y + 4, color, 1.4)
            p.text(x + 121, y, f"{count}/{n}", 7.3, bold=True)
    note = "Lengths with a wrong forward sum. The guard allocates a second slot before slicing the result."
    carry = p.data.worker("codex_w3", lambda d: all(
        any(r.get("op") == "scatter_reduce_" and r.get("variant") == variant and r.get("unique_sizes")
            for r in d.get("runs", []) if isinstance(r, dict)) for variant in ("single", "guarded2")),
        "runs/*/{op,variant,unique_sizes/*/{n,eager,compiled}}")
    if carry:
        counts = []
        for variant in ("single", "guarded2"):
            results = only(carry["runs"], op="scatter_reduce_", variant=variant)["unique_sizes"]
            counts.append(f"{sum(r['eager'] != r['compiled'] for r in results)}/{len(results)}")
        note = f"Separate dynamic-shape scatter_reduce test    {counts[0]} lengths failed raw and {counts[1]} failed with two slots."
    p.text(10, 113, note, 7, MUTED)


def energy_panel(p):
    clusters = p.data.read("tier2_probes/wave3_mace_off23_fp32_mantissa_exhaustion.json",
                           "*/{n_waters,n_atoms,fp32_1ulp_kcal_mol,deltaE_err_kcal_mol}")
    repeat = p.data.read("tier2_probes/gpu_g1b_mace_off23_cueq_compile.json",
                         "fp32_{eager,cueq_eager}/deltaE_bind_err_vs_fp64_kcal_mol, fp64_eager/complex_*")
    cuda = p.data.read("tier2_probes/gpu_g1b_mace_off23_cuda.json", "system, fp32_deltaE_bind_err_kcal_mol")
    test, = [r for r in clusters if f"complex_{r['n_atoms']}_E_eV" in repeat["fp64_eager"]]
    if f"{test['n_waters']}_H2O" not in cuda["system"]:
        raise ValueError("The binding measurements refer to different solvent loads")
    p.title("b", 10, 137, "MACE-OFF23  ·  FP32 energy resolution")
    p.text(10, 155, f"Remdesivir clusters (n = {len(clusters)})", 7.5, bold=True)
    p.text(10, 168, "Energy (kcal/mol)", 7, MUTED)
    p.dot(108, 168, ORANGE, 4)
    p.text(114, 168, "ULP", 7)
    p.dot(145, 168, BLUE, 4, marker="s")
    p.text(152, 168, "Conformer |error|", 7)
    water = [r["n_waters"] for r in clusters]
    scale = ticks(max(abs(r["fp32_1ulp_kcal_mol"]) for r in clusters), 4)
    x = lambda v: 38 + 180 * v / max(water)
    y = lambda v: 245 - 61 * v / scale[-1]
    for t in scale:
        p.line(x(0), y(t), x(max(water)), y(t), LIGHT, 0.7)
        p.text(31, y(t), f"{t:g}", 6.8, MUTED, ha="right")
    for w in water:
        p.text(x(w), 256, w, 7, MUTED, ha="center")
    p.text(127, 269, "Water molecules", 7, ha="center")
    for col, color, marker in (("fp32_1ulp_kcal_mol", ORANGE, "o"), ("deltaE_err_kcal_mol", BLUE, "s")):
        points = [(x(r["n_waters"]), y(abs(r[col]))) for r in clusters]
        for a, b in zip(points, points[1:]):
            p.line(*a, *b, color, 1.1)
        for u, v in points:
            p.dot(u, v, color, 4.2, marker)
    p.text(218, y(scale[-1]) - 7, f"{abs(clusters[-1]['fp32_1ulp_kcal_mol']):.4f}", 7, ORANGE, True, "right")
    p.line(250, 150, 250, 271)
    p.text(267, 155, f"Binding energy at {test['n_waters']} waters (n = {test['n_atoms']} atoms)", 7.5, bold=True)
    p.text(267, 168, "Difference from FP64 (kcal/mol)", 7, MUTED)
    key = "deltaE_bind_err_vs_fp64_kcal_mol"
    errors = [("CUDA run", cuda["fp32_deltaE_bind_err_kcal_mol"]),
              ("Eager repeat", repeat["fp32_eager"][key]),
              ("cuEq eager", repeat["fp32_cueq_eager"][key])]
    marks = ticks(max(v for _, v in errors), 4)
    xb = lambda v: 337 + 128 * v / marks[-1]
    for t in marks:
        p.line(xb(t), 181, xb(t), 245, RULE)
        p.text(xb(t), 256, f"{t:g}", 7, MUTED, ha="center")
    for i, (label, value) in enumerate(errors):
        yp = 191 + i * 21
        p.text(267, yp, label, 7.2)
        p.rect(xb(0), yp - 3.5, xb(value) - xb(0), 7, ORANGE)
        p.text(xb(value) + 5, yp, f"{value:+.2f}", 7.3, bold=True)
    p.text(267, 269, "Each bar is a separate evaluation of the same system.", 7, MUTED)


def diffusion_panel(p):
    rows = p.data.read("tier1_public/cuda_phase2_boltz2.csv",
                       "fixture,mode,samples,error_reference,q1_fit_A,fit_A,q3_fit_A,max_fit_A")
    modes = list(dict.fromkeys(r["mode"] for r in rows if r["mode"] == "graph" or r["mode"].startswith("fp8_")))
    fixtures = list(dict.fromkeys(r["fixture"] for r in rows))
    p.title("c", 10, 296, "Boltz-2  ·  fitted all-atom displacement")
    p.dot(311, 296, BLUE, 4)
    p.text(319, 296, "Median and IQR", 7.2)
    p.dot(408, 296, ORANGE, 4.5, "D", True)
    p.text(417, 296, "Maximum", 7.2)
    for j, (fixture, start) in enumerate(zip(fixtures, [106, 329], strict=True)):
        subset = [only(rows, fixture=fixture, mode=mode) for mode in modes]
        n, = {r["samples"] for r in subset}
        marks = ticks(max(float(r["max_fit_A"]) for r in subset))
        x = lambda v: start + 167 * v / marks[-1]
        p.text(start, 317, f"{fixture.replace('_',' ')}   ·   n = {n} per mode", 7.5, bold=True)
        for t in marks:
            p.line(x(t), 327, x(t), 390, RULE)
            p.text(x(t), 399, f"{t:g}", 6.9, MUTED, ha="center")
        for i, r in enumerate(subset):
            y = 335 + i * 16
            if j == 0:
                label = "Exact graph" if r["mode"] == "graph" else "FP8  σ = " + r["mode"].split("_")[1]
                p.text(10, y, label)
            q1, median, q3, worst = [float(r[col]) for col in ("q1_fit_A", "fit_A", "q3_fit_A", "max_fit_A")]
            if not 0 <= q1 <= median <= q3 <= worst:
                raise ValueError(f"Invalid displacement intervals for {fixture}")
            p.interval(x(q1), x(q3), y, BLUE)
            p.dot(x(worst), y, ORANGE, 5, "D", True)
            p.dot(x(median), y, BLUE, 3.2)
    p.text(10, 419, "Displacement (Å). Graph uses the eager reference. FP8 uses the BF16 diffusion reference. Axis ranges differ.", 7, MUTED)


def build():
    p = Plate(433)
    scatter_panel(p)
    energy_panel(p)
    diffusion_panel(p)
    return p


if __name__ == "__main__":
    build().save(Path(__file__).stem)
