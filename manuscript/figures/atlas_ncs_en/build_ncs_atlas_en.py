#!/usr/bin/env python3
"""Build the complete pure-English Nature Computational Science v2 figure suite:
  Main Figures 1-6 + Extended Data Figures 1-2 (183 mm, 600 DPI PNG + Vector PDF).
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from style_en import OUT_DIR, REPO_ROOT, reset_provenance_manifest
from build_fig1_en import build_fig1
from build_fig2_to_fig4_en import build_fig2, build_fig3, build_fig4
from build_fig5_to_fig6_en import build_fig5, build_fig6
from build_ed_figs_en import build_ed_fig1, build_ed_fig2

CJK_RE = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff\u3000-\u303f\uff00-\uffef]")
EXPECTED_PANELS = {
    f"{pref} {n}{ltr}"
    for pref, nums in (("Fig.", range(1, 7)), ("ED Fig.", range(1, 3)))
    for n in nums
    for ltr in ("a", "b", "c", "d")
}


def main() -> int:
    # Verify zero CJK characters across all pure-English figure scripts
    for py in sorted(HERE.glob("*.py")):
        txt = py.read_text(encoding="utf-8")
        m = CJK_RE.search(txt)
        if m:
            raise AssertionError(f"CJK character {m.group(0)!r} found in {py.name}")

    # Track every repo evidence/registry file actually opened during figure generation
    opened_data_files: set[str] = set()
    repo_root_resolved = REPO_ROOT.resolve()

    def _audit_open(event: str, args: tuple) -> None:
        if event != "open" or not args:
            return
        path_arg = args[0]
        if not isinstance(path_arg, (str, Path)):
            return
        try:
            p = Path(path_arg).resolve()
            rel = p.relative_to(repo_root_resolved).as_posix()
        except Exception:
            return
        if rel.startswith(("evidence/", "registry/")) or rel == "manuscript/figures/fig1_atlas_overview.jpg":
            opened_data_files.add(rel)

    sys.addaudithook(_audit_open)

    reset_provenance_manifest()
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    for fn in (build_fig1, build_fig2, build_fig3, build_fig4, build_fig5, build_fig6, build_ed_fig1, build_ed_fig2):
        fn(extra)

    manifest = json.loads((OUT_DIR / "panel_provenance_manifest.json").read_text(encoding="utf-8"))
    if set(manifest.keys()) != EXPECTED_PANELS:
        raise AssertionError(
            f"Provenance manifest panel mismatch: missing={sorted(EXPECTED_PANELS - set(manifest))}, "
            f"extra={sorted(set(manifest) - EXPECTED_PANELS)}"
        )
    declared_sources: set[str] = set()
    for panel_id, entry in manifest.items():
        for rel in entry.get("sources", []):
            src_path = repo_root_resolved / rel
            if not src_path.is_file():
                raise AssertionError(f"Manifest source missing on disk for {panel_id}: {rel}")
            declared_sources.add(rel)
    undeclared = sorted(opened_data_files - declared_sources)
    unopened = sorted(declared_sources - opened_data_files)
    if undeclared or unopened:
        raise AssertionError(
            f"Provenance manifest mismatch: undeclared_opened={undeclared}, declared_but_unopened={unopened}"
        )
    print(
        f"ALL 8 PURE-ENGLISH NCS FIGURES BUILT SUCCESSFULLY "
        f"(0 CJK CHARS, {len(manifest)}/32 PANELS, {len(opened_data_files)}=={len(declared_sources)} EXACT OPENED/DECLARED FILES VERIFIED)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
