"""Nature Computational Science pure-English 183-mm double-column style helpers (v2)."""
from __future__ import annotations

import json
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
EVIDENCE = REPO_ROOT / "evidence"
ASSETS_3D = HERE.parent / "atlas_ncs" / "assets_3d"
V1_FIG1_JPG = HERE.parent / "fig1_atlas_overview.jpg"
OUT_DIR = HERE / "out"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Nature Portfolio exact double-column width = 183 mm = 7.20472 inches
MM_TO_IN = 1.0 / 25.4
FIG_W_IN = 183.0 * MM_TO_IN
EXPORT_DPI = 600

# Colorblind-safe Okabe-Ito / Nature palette matching Fig 1 v1 aesthetics
INK = "#17212B"
SLATE = "#4A5568"
MUTED = "#64748B"
RULE = "#CBD5E1"
GRID_LIGHT = "#EDF2F7"
VIEWPORT_BG = "#F8F8F5"

BLUE = "#0072B2"       # Safe / Repaired / Reference
GREEN = "#009E73"      # Positive benchmark / Lossless conservation
VERMILION = "#D55E00"  # Silent failure / Corrupted / Default unguarded
AMBER = "#E69F00"      # Partial / Warning / Intermediate
SKY = "#56B4E9"        # Secondary safe / Cleaned
PURPLE = "#CC79A7"     # Structural / Stereo highlight

# Fig 1 category dark/light pairs (matching v1 fig1_atlas_overview.jpg)
CAT_COLORS = {
    "C1": ("#1B6E5C", "#7FB8A9"),  # Teal green: Structure I/O & FFs
    "C2": ("#6E3E82", "#B595C3"),  # Purple: Cross-stage context
    "C3": ("#B5651D", "#DFA878"),  # Warm ochre/brown: Concurrency & state
    "C4": ("#2C63A3", "#88ADD6"),  # Royal blue: Low precision & JIT
    "C5": ("#B23A2B", "#DE958A"),  # Brick red: Metrics & benchmarks
    "C6": ("#5B6777", "#B8C1CC"),  # Slate gray: Version lag & pins
}


def configure_nature_en_rc() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "mathtext.fontset": "dejavusans",
        "font.size": 6.0,
        "axes.titlesize": 6.8,
        "axes.labelsize": 6.2,
        "xtick.labelsize": 5.7,
        "ytick.labelsize": 5.7,
        "legend.fontsize": 5.6,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": "#475569",
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def new_plate(height_mm: float) -> plt.Figure:
    configure_nature_en_rc()
    return plt.figure(figsize=(FIG_W_IN, height_mm * MM_TO_IN), dpi=300, facecolor="white")


def despine(ax: plt.Axes, left: bool = True, bottom: bool = True) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)
    if not left:
        ax.tick_params(left=False)
    if not bottom:
        ax.tick_params(bottom=False)


def panel_tag(fig: plt.Figure, x_fig: float, y_fig: float, letter: str, title: str = "") -> None:
    fig.text(
        x_fig, y_fig, letter,
        fontfamily="Arial", fontsize=8.8, fontweight="bold",
        color=INK, ha="left", va="top",
    )
    if title:
        fig.text(
            x_fig + 0.018, y_fig - 0.001, title,
            fontfamily="Arial", fontsize=6.7, fontweight="semibold",
            color=INK, ha="left", va="top",
        )


def embed_3d_viewport(
    ax: plt.Axes,
    img_name: str,
    border_color: str = "#D5DCE2",
    top_label: str | None = None,
    top_color: str = INK,
) -> tuple[int, int]:
    im = Image.open(ASSETS_3D / img_name)
    w, h = im.size
    ax.imshow(im, extent=(0, w, h, 0))
    ax.set_xlim(0, w)
    ax.set_ylim(h, 0)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor(border_color)
        sp.set_linewidth(0.55)
    if top_label:
        ax.text(
            0.03, 0.955, top_label, transform=ax.transAxes,
            fontsize=5.8, fontweight="semibold", color=top_color,
            ha="left", va="top",
            bbox=dict(boxstyle="round,pad=0.22,rounding_size=0.15", facecolor="white", edgecolor=border_color, lw=0.45, alpha=0.93),
            zorder=10,
        )
    return w, h


def load_anchors() -> dict:
    return json.loads((ASSETS_3D / "anchors_2d.json").read_text(encoding="utf-8"))


def save_plate(fig: plt.Figure, stem: str, extra_dir: Path | None = None) -> tuple[Path, Path]:
    pdf_path = OUT_DIR / f"{stem}.pdf"
    png_path = OUT_DIR / f"{stem}.png"
    fig.savefig(pdf_path, format="pdf", facecolor="white")
    fig.savefig(png_path, format="png", dpi=EXPORT_DPI, facecolor="white")
    plt.close(fig)
    with Image.open(png_path) as im:
        w, h = im.size
    if extra_dir is not None:
        extra_dir.mkdir(parents=True, exist_ok=True)
        (extra_dir / f"{stem}.png").write_bytes(png_path.read_bytes())
    print(f"Saved {stem}: PDF {pdf_path.stat().st_size // 1024} KB | PNG {w}x{h} px @ {EXPORT_DPI} DPI ({png_path.stat().st_size // 1024} KB)")
    return pdf_path, png_path


C = {
    "ink": INK,
    "slate": SLATE,
    "gray": MUTED,
    "grid": RULE,
    "blue": BLUE,
    "green": GREEN,
    "orange": VERMILION,
    "red": "#B23A2B",
    "amber": AMBER,
    "sky": SKY,
    "purple": "#6E3E82",
}


def apply_ncs_style_en() -> None:
    configure_nature_en_rc()


def style_axes(ax: plt.Axes) -> None:
    despine(ax, left=True, bottom=True)


def add_panel_label(ax: plt.Axes, letter: str, title: str, x: float = -0.16, y: float = 1.08) -> None:
    fig = ax.get_figure()
    bbox = ax.get_position()
    x_fig = max(0.008, bbox.x0 + x * bbox.width)
    y_fig = min(0.992, bbox.y0 + y * bbox.height)
    fig.text(x_fig, y_fig, letter, fontfamily="DejaVu Sans", fontsize=8.6, fontweight="bold",
             color=INK, ha="left", va="bottom")
    fig.text(x_fig + 0.020, y_fig + 0.001, title, fontfamily="DejaVu Sans", fontsize=6.1, fontweight="bold",
             color=INK, ha="left", va="bottom")


def load_json(rel_path: str) -> dict:
    return json.loads((REPO_ROOT / rel_path).read_text(encoding="utf-8"))


def deterministic_offsets(n: int, spread: float = 0.12) -> np.ndarray:
    """Purely deterministic centered golden-ratio horizontal/vertical offsets (zero RNG)."""
    if n <= 1:
        return np.zeros(n, dtype=float)
    seq = ((np.arange(n, dtype=float) + 0.5) * 0.6180339887498949) % 1.0
    return (seq - 0.5) * 2.0 * spread


_PROVENANCE_LOG: dict[str, dict] = {}


def reset_provenance_manifest() -> None:
    """Clear in-memory provenance log and on-disk manifest before a clean full build."""
    _PROVENANCE_LOG.clear()
    manifest_path = OUT_DIR / "panel_provenance_manifest.json"
    if manifest_path.exists():
        manifest_path.unlink()


def record_provenance(panel_id: str, sources: list[str], note: str = "") -> None:
    """Record exact evidence file paths feeding each panel for audit transparency."""
    _PROVENANCE_LOG[panel_id] = {"sources": sources, "note": note}


def write_provenance_manifest(extra_dir: Path | None = None) -> Path:
    manifest_path = OUT_DIR / "panel_provenance_manifest.json"
    existing = {}
    if manifest_path.exists():
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))
    existing.update(_PROVENANCE_LOG)
    ordered = {k: existing[k] for k in sorted(existing)}
    payload = json.dumps(ordered, indent=2, ensure_ascii=False) + "\n"
    manifest_path.write_text(payload, encoding="utf-8")
    if extra_dir is not None:
        extra_dir.mkdir(parents=True, exist_ok=True)
        (extra_dir / "panel_provenance_manifest.json").write_text(payload, encoding="utf-8")
    return manifest_path


def save_dual_en(fig: plt.Figure, out_stem: Path, extra_dir: Path | None = None) -> tuple[Path, Path]:
    write_provenance_manifest(extra_dir=extra_dir)
    return save_plate(fig, out_stem.name, extra_dir=extra_dir)
