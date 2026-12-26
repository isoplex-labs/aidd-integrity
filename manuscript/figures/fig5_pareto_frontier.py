"""Certificate-specific speed, energy and integrity plus the cost of selective replay."""

from math import ceil, floor, log2
from pathlib import Path

from plotting import BLUE, GREEN, INK, LIGHT, MUTED, ORANGE, RULE, Plate, ticks

MODES = ("boltz2_default", "boltz2_potentials")
MARKS = {"bounded": (BLUE, "s"), "exact": (GREEN, "o")}


def forest(p, certs):
    p.title("a", 10, 14, "Certified acceleration relative to each engine’s reference")
    p.text(508, 14, f"n = {len(certs)} engines", 7.5, MUTED, ha="right")
    for x, label in [(10, "Engine"), (165, "Speedup (×)"), (283, "Median [IQR]"), (409, "Wh saved"), (480, "Pass")]:
        p.text(x, 36, label, 7.2, MUTED, True)
    marks = ticks(max(r["speedup_iqr"][1] for r in certs))
    x = lambda v: 118 + 145 * v / marks[-1]
    for mark in marks:
        p.line(x(mark), 48, x(mark), 165, RULE)
        p.text(x(mark), 175, f"{mark:g}", 6.9, MUTED, ha="center")
    for i, r in enumerate(certs):
        pos = 56 + 16.8 * i
        color, marker = MARKS[r["mode"]]
        lo, hi = r["speedup_iqr"]
        speed = r["speedup_median"]
        p.text(10, pos, i + 1, 7, MUTED, True)
        p.text(24, pos, r["tool"].split()[0], 7.5, bold=True)
        p.interval(x(lo), x(hi), pos, color)
        p.dot(x(speed), pos, color, 4.5, marker)
        p.text(283, pos, f"{speed:.2f}  [{lo:.2f}, {hi:.2f}]", 7.3)
        wh = r["energy_delta_pct"]
        p.text(447, pos, f"{-wh:.2f}%" if wh is not None else "N/A", 7.3, ha="right")
        p.text(498, pos, f"{r['integrity_pass_rate']:.0%}", 7.3, ha="right")
    for (mode, (color, marker)), loc in zip(MARKS.items(), [13, 74], strict=True):
        p.dot(loc, 193, color, 4.5, marker)
        p.text(loc + 7, 193, mode.title(), 7.1)
    p.text(152, 193, "IQR spans the speed ratios in each certificate. Pass rates apply only to its stated checks.", 7, MUTED)


def frontier(p, certs):
    pts = [(i, r["speedup_median"], -r["energy_delta_pct"], r["integrity_pass_rate"], r["mode"])
           for i, r in enumerate(certs, 1) if r["energy_delta_pct"] is not None]
    p.title("b", 10, 221, "Speed and energy frontier")
    p.text(10, 240, f"Wh saved (%, log scale)   ·   n = {len(pts)} engines", 7.3, MUTED)
    right = ceil(log2(max(point[1] for point in pts)))
    x = lambda v: 38 + 190 * log2(v) / right
    energy = [point[2] for point in pts]
    bottom = floor(log2(min(energy)))
    scale = [2**k for k in range(bottom, ceil(log2(max(energy))))]
    y = lambda v: 360 - 100 * (log2(v) - bottom) / len(scale)
    for v in scale:
        p.line(x(1), y(v), x(2**right), y(v), LIGHT, 0.8)
        p.text(31, y(v), f"{v:g}", 6.9, MUTED, ha="right")
    for k in range(right + 1):
        p.text(x(2**k), 373, 2**k, 7, MUTED, ha="center")
    for i, s, e, rate, mode in pts:
        color, marker = MARKS[mode]
        frontier = not any(
            ss >= s and ee >= e and rr >= rate and (ss > s or ee > e or rr > rate)
            for _, ss, ee, rr, _ in pts
        )
        if frontier:
            p.dot(x(s), y(e), INK, 11, hollow=True)
        p.dot(x(s), y(e), color, 3.7, marker)
        # Numbered keys use the row indices in panel a.
        dx, dy = {"Chai-1": (9, -3), "GROMACS": (8, 6), "Boltz-2": (-8, -6)}.get(
            certs[i - 1]["tool"].split()[0], (9, -5))
        p.text(x(s) + dx, y(e) + dy, i, 7, INK, True, "center")
    p.text(133, 388, "Speedup (×, log scale)", 7.3, ha="center")
    p.text(10, 407, "Ring marks a non-dominated certificate. Numbers", 7, MUTED)
    p.text(10, 418, "refer to panel a. Workloads differ across engines.", 7, MUTED)


def replay_curve(data):
    """Apply the first k identity-failing archived slots in input order, for each budget k."""
    fast, exact = ([r for r in data["records"] if r["model_mode"] == m] for m in MODES)
    lookup = {(r["drug"], r["cif_basename"]): r for r in exact}
    if not fast or len(fast) != len(lookup) or len(lookup) != len(exact):
        raise ValueError("Selective replay requires paired, complete output slots")
    stereo = sum(r["stereo_exact_match"] for r in fast)
    joint = sum(r["stereo_exact_match"] and r["posebusters_all_pass"] for r in fast)
    points = [(stereo, joint)]
    for row in fast:
        if not row["stereo_exact_match"]:
            retry = lookup[row["drug"], row["cif_basename"]]
            stereo += retry["stereo_exact_match"]
            joint += retry["stereo_exact_match"] and retry["posebusters_all_pass"]
            points.append((stereo, joint))
    return len(fast), points


def selective(p):
    columns = ("records/*/{model_mode,drug,cif_basename,stereo_exact_match,posebusters_all_pass}, "
               "summary_by_mode/*/{elapsed_s,n_predictions} when available")
    peer = p.data.worker("codex_w1", lambda d: all(
        any(r.get("model_mode") == m for r in d.get("records", []) if isinstance(r, dict)) for m in MODES)
        and all({"drug", "cif_basename", "stereo_exact_match", "posebusters_all_pass"} <= r.keys()
                for r in d["records"] if r["model_mode"] in MODES), columns)
    rows = peer or p.data.read("tier2_probes/gpu_g2_cofold_fda_audit.json", columns)
    n, curve = replay_curve(rows)
    retries = len(curve) - 1
    summary = [rows.get("summary_by_mode", {}).get(m, {}) for m in MODES]
    timed = all(r.get("n_predictions") == n and r.get("elapsed_s", 0) > 0 for r in summary)
    p.line(251, 214, 251, 423)
    p.title("c", 265, 221, "Boltz-2 selective fallback")
    p.text(265, 240, f"Passing predictions (n = {n} output slots)", 7.3, MUTED)
    x = lambda v: 292 + 188 * v / max(retries, 1)
    y = lambda v: 360 - 100 * v / n
    for v in (0, n / 2, n):
        p.line(x(0), y(v), x(retries), y(v), LIGHT, 0.8)
        p.text(285, y(v), f"{v:g}", 6.9, MUTED, ha="right")
    for v in sorted({0, retries // 3, 2 * retries // 3, retries}):
        value = f"{summary[0]['elapsed_s'] + v * summary[1]['elapsed_s'] / n:.1f}" if timed else v
        p.text(x(v), 373, value, 7, MUTED, ha="center")
    for col, (color, marker, label) in enumerate([(BLUE, "o", "Stereo"), (ORANGE, "s", "Stereo + geometry")]):
        for k, values in enumerate(curve):
            if k:
                p.line(x(k - 1), y(curve[k - 1][col]), x(k), y(values[col]), color, 1.1)
            p.dot(x(k), y(values[col]), color, 3.6, marker)
        p.dot(290 + 79 * col, 251, color, 4, marker)
        p.text(298 + 79 * col, 251, f"{label} ({curve[-1][col]}/{n})", 7)
    if timed:
        p.text(386, 388, "Projected runtime (s)", 7.3, ha="center")
        p.text(265, 407, f"Default {summary[0]['elapsed_s']:.1f} s, potentials {summary[1]['elapsed_s']:.1f} s per panel.", 7, MUTED)
        p.text(265, 418, f"Linear projection adds {summary[1]['elapsed_s'] / n:.2f} s per retry.", 7, MUTED)
    else:
        p.text(386, 388, "Potential-guided retries", 7.3, ha="center")
        p.text(265, 407, f"Each retry adds one evaluation to {n} default outputs.", 7, MUTED)
        p.text(265, 418, "Replay uses archived order. Timing was not recorded.", 7, MUTED)


def build():
    p = Plate(434)
    data = p.data.read("certificates/pareto_frontier_summary.json",
                       "certificates/*/{tool,mode,speedup_median,speedup_iqr,energy_delta_pct,integrity_pass_rate}")
    certs = data["certificates"]
    if len(certs) != data["n_certificates"] or not all(r["approved"] for r in certs):
        raise ValueError("Certificate summary is incomplete or contains unapproved records")
    forest(p, certs)
    frontier(p, certs)
    selective(p)
    return p


if __name__ == "__main__":
    build().save(Path(__file__).stem)
