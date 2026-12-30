#!/usr/bin/env python3
"""Master builder for all 8 Nature Computational Science double-column main figures."""
from __future__ import annotations

import sys
from pathlib import Path

from build_fig1_to_fig4 import build_fig1, build_fig2, build_fig3, build_fig4
from build_fig5_to_fig7 import build_fig5, build_fig6, build_fig7
from build_fig8_probebench import build_fig8


def main() -> int:
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    for fn in (build_fig1, build_fig2, build_fig3, build_fig4, build_fig5, build_fig6, build_fig7, build_fig8):
        fn(extra)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
