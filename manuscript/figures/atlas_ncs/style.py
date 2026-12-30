"""Nature Portfolio / Nature Computational Science 183-mm double-column style helpers."""
from __future__ import annotations

import json
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
EVIDENCE = REPO_ROOT / "evidence"
ASSETS_3D = HERE / "assets_3d"
OUT_DIR = HERE / "out"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Nature Portfolio exact double-column width = 183 mm = 7.20472 inches
MM_TO_IN = 1.0 / 25.4
FIG_W_IN = 183.0 * MM_TO_IN
EXPORT_DPI = 600

# Okabe-Ito / Bang Wong colorblind-safe academic palette + neutral ink hierarchy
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

# Soft low-saturation principle accent tints (for Fig 1 landscape only)
P1_TINT, P1_ACCENT = "#EEF4FA", "#1E5B8A"
P2_TINT, P2_ACCENT = "#F6EFF7", "#7A3E78"
P3_TINT, P3_ACCENT = "#FAF2EA", "#9C5214"
P4_TINT, P4_ACCENT = "#EAF5F2", "#176B5A"


def configure_nature_rc() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["PingFang SC", "Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 6.2,
        "axes.titlesize": 6.8,
        "axes.labelsize": 6.2,
        "xtick.labelsize": 5.8,
        "ytick.labelsize": 5.8,
        "legend.fontsize": 5.8,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": "#475569",
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def new_plate(height_mm: float) -> plt.Figure:
    configure_nature_rc()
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
    """Place Nature-standard 8.5 pt Arial Bold lowercase panel tag + concise 6.9 pt dark-ink subtitle."""
    fig.text(
        x_fig, y_fig, letter,
        fontfamily="Arial", fontsize=8.8, fontweight="bold",
        color=INK, ha="left", va="top",
    )
    if title:
        fig.text(
            x_fig + 0.019, y_fig - 0.001, title,
            fontsize=6.9, fontweight="semibold",
            color=INK, ha="left", va="top",
        )


def embed_3d_viewport(
    ax: plt.Axes,
    img_name: str,
    border_color: str = "#D5DCE2",
    top_label: str | None = None,
    top_color: str = INK,
) -> tuple[int, int]:
    """Display a 3D Mol* image cleanly in data coordinates [0..W, H..0] so exact pixel anchors map 1:1!"""
    im = Image.open(ASSETS_3D / img_name)
    w, h = im.size
    ax.imshow(im, extent=(0, w, h, 0), interpolation="lanczos")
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
            fontsize=6.1, fontweight="semibold", color=top_color,
            ha="left", va="top",
            bbox=dict(boxstyle="round,pad=0.22,rounding_size=0.15", facecolor="white", edgecolor=border_color, lw=0.45, alpha=0.93),
            zorder=10,
        )
    return w, h


def load_anchors() -> dict:
    return json.loads((ASSETS_3D / "anchors_2d.json").read_text(encoding="utf-8"))


def save_plate(fig: plt.Figure, stem: str, extra_png_dir: Path | None = None) -> tuple[Path, Path]:
    pdf_path = OUT_DIR / f"{stem}.pdf"
    png_path = OUT_DIR / f"{stem}.png"
    fig.savefig(pdf_path, format="pdf", facecolor="white")
    fig.savefig(png_path, format="png", dpi=EXPORT_DPI, facecolor="white")
    plt.close(fig)
    with Image.open(png_path) as im:
        w, h = im.size
    if extra_png_dir is not None:
        extra_png_dir.mkdir(parents=True, exist_ok=True)
        (extra_png_dir / f"{stem}.png").write_bytes(png_path.read_bytes())
    print(f"Saved {stem}: PDF {pdf_path.stat().st_size // 1024} KB | PNG {w}x{h} px @ {EXPORT_DPI} DPI ({png_path.stat().st_size // 1024} KB)")
    return pdf_path, png_path
