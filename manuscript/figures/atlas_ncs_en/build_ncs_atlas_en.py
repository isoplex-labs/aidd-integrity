#!/usr/bin/env python3
"""Build the complete pure-English Nature Computational Science v2 figure suite:
  Main Figures 1-6 + Extended Data Figures 1-2 (183 mm, 600 DPI PNG + Vector PDF).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from build_fig1_en import build_fig1
from build_fig2_to_fig4_en import build_fig2, build_fig3, build_fig4
from build_fig5_to_fig6_en import build_fig5, build_fig6
from build_ed_figs_en import build_ed_fig1, build_ed_fig2

CJK_RE = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff\u3000-\u303f\uff00-\uffef]")


def main() -> int:
    # Verify zero CJK characters across all pure-English figure scripts
    for py in sorted(HERE.glob("*.py")):
        txt = py.read_text(encoding="utf-8")
        m = CJK_RE.search(txt)
        if m:
            raise AssertionError(f"CJK character {m.group(0)!r} found in {py.name}")

    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    for fn in (build_fig1, build_fig2, build_fig3, build_fig4, build_fig5, build_fig6, build_ed_fig1, build_ed_fig2):
        fn(extra)
    print("ALL 8 PURE-ENGLISH NCS FIGURES BUILT SUCCESSFULLY (0 CJK CHARS).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
