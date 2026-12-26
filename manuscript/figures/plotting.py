"""Double-column vector artboards. All geometric layout units are typographic points."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
from itertools import combinations
from pathlib import Path

# Use Matplotlib's bundled fonts on the desktop and inside the offline capsule.
os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / "out"
EVIDENCE = ROOT / "evidence"
WIDTH = 518.4
DPI = 600
INK, MUTED, RULE, LIGHT = "#172631", "#475963", "#C7D1D6", "#EDF2F4"
BLUE, ORANGE, GREEN, GOLD, SKY, PINK = "#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#CC79A7"
mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "text.color": INK,
    "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.compression": 9,
    "savefig.facecolor": "white", "text.parse_math": False,
})


def shade(color, amount):
    """Blend with paper white, so saturation can encode a proportion."""
    return tuple(1 - amount * (1 - v) for v in to_rgb(color))


def ticks(maximum, nbins=4):
    """Use a data-dependent linear axis that always includes zero."""
    if not math.isfinite(maximum) or maximum <= 0:
        raise ValueError(f"Invalid positive axis extent {maximum}")
    return MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10]).tick_values(0, maximum)


def only(rows, **where):
    row, = (r for r in rows if all(r[k] == v for k, v in where.items()))
    return row


class Evidence:
    """Log the exact data files read for each panel. Never substitute an unrelated cohort."""

    def __init__(self, root=EVIDENCE):
        self.root = root
        self.used = {}

    def read(self, rel, fields):
        p = self.root / rel
        data = p.read_bytes()
        if p.suffix == ".json":
            obj = json.loads(data)
        elif p.suffix == ".csv":
            obj = list(csv.DictReader(data.decode("utf-8").splitlines()))
        else:
            raise ValueError(f"Unsupported evidence type {p}")
        self.used["evidence/" + str(rel)] = {"sha256": hashlib.sha256(data).hexdigest(), "fields": fields}
        return obj

    def worker(self, name, accept, fields, kind=dict):
        """Use completed peer outputs only after a matching schema has been identified."""
        for p in sorted((self.root / name).glob("*.json")):
            try:
                raw = p.read_bytes()
                data = json.loads(raw)
            except json.JSONDecodeError:
                print(f"Pending incomplete peer JSON: {p.name}")
                continue
            if isinstance(data, kind) and accept(data):
                path = "evidence/" + str(p.relative_to(self.root))
                self.used[path] = {"sha256": hashlib.sha256(raw).hexdigest(), "fields": fields}
                return data
        return None


class Plate:
    """Point coordinates start at the top left. Text stays selectable in the PDF."""

    def __init__(self, height):
        self.height = height
        self.fig = plt.figure(figsize=(WIDTH / 72, height / 72), dpi=144)
        self.ax = self.fig.add_axes((0, 0, 1, 1), xlim=(0, WIDTH), ylim=(height, 0))
        self.ax.set_axis_off()
        self.labels = []
        self.data = Evidence()

    def text(self, x, y, label, size=7.5, color=INK, bold=False, ha="left"):
        if re.search(r"\b(?:nan|inf|none)\b", str(label), re.I):
            raise ValueError(f"Non-finite label {label}")
        self.labels.append(self.ax.text(
            x, y, str(label), fontsize=size, color=color, fontweight="bold" if bold else "normal",
            va="center", ha=ha, zorder=6,
        ))

    def title(self, letter, x, y, title):
        self.text(x, y, letter, 11.5, bold=True)
        self.text(x + 15, y, title, 9.1, bold=True)

    def line(self, x1, y1, x2, y2, color=RULE, lw=0.55, ls="-", z=1):
        self.ax.plot([x1, x2], [y1, y2], color=color, lw=lw, ls=ls,
                     solid_capstyle="butt", zorder=z)

    def rect(self, x, y, w, h, color, z=1):
        self.ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor="none", zorder=z))

    def dot(self, x, y, color=BLUE, size=5, marker="o", hollow=False):
        self.ax.plot(x, y, marker=marker, ms=size, markeredgecolor=color, markeredgewidth=0.85,
                     markerfacecolor="white" if hollow else color, ls="none", zorder=5)

    def interval(self, x1, x2, y, color=INK):
        self.line(x1, y, x2, y, color, 1.1, z=3)
        for x in (x1, x2):
            self.line(x, y - 2.1, x, y + 2.1, color, 0.8, z=3)

    def check(self):
        """Fail on invalid geometry or text box collisions before exporting."""
        self.fig.canvas.draw()
        renderer = self.fig.canvas.get_renderer()
        boxes = []
        for artist in self.labels:
            box = artist.get_window_extent(renderer)
            if not (0 <= box.x0 < box.x1 <= self.fig.bbox.width and
                    0 <= box.y0 < box.y1 <= self.fig.bbox.height):
                raise ValueError(f"Clipped text: {artist.get_text()!r}")
            boxes.append((artist.get_text(), box))
        overlaps = [(a, b) for (a, ab), (b, bb) in combinations(boxes, 2) if ab.overlaps(bb)]
        if overlaps:
            raise ValueError(f"Text overlaps: {overlaps}")
        for line in self.ax.lines:
            for x, y in line.get_xydata():
                if not (0 <= x <= WIDTH and 0 <= y <= self.height):
                    raise ValueError(f"Off-page or non-finite point {x}, {y}")
        for rect in self.ax.patches:
            x, y, w, h = rect.get_bbox().bounds
            if not (0 <= x <= x + w <= WIDTH and 0 <= y <= y + h <= self.height):
                raise ValueError(f"Invalid bar {x}, {y}, {w}, {h}")

    def save(self, name, out=OUT):
        self.check()
        out.mkdir(parents=True, exist_ok=True)
        pdf, png = (out / f"{name}.{ext}" for ext in ("pdf", "png"))
        self.fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None, "Title": name})
        self.fig.savefig(png, dpi=DPI)
        plt.close(self.fig)
        raw = pdf.read_bytes()
        if not raw.startswith(b"%PDF-") or not raw.rstrip().endswith(b"%%EOF") or b"/Subtype /Image" in raw:
            raise ValueError(f"Invalid or rasterized PDF: {pdf}")
        with Image.open(png) as im:
            size = im.size
            if (abs(im.info["dpi"][0] - DPI) > 0.1 or
                    any(abs(p - pt * DPI / 72) > 1 for p, pt in zip(size, (WIDTH, self.height)))):
                raise ValueError(f"Unexpected PNG size or resolution: {png}")
            im.verify()
        print(f"{name}: vector PDF {len(raw):,} B, PNG {size[0]} × {size[1]} at {DPI} dpi, "
              f"{png.stat().st_size:,} B, {len(self.labels)} labels checked")
        return self.data.used
