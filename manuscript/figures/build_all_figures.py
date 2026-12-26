#!/usr/bin/env python3
"""Build the six publication plates, verify each format and record evidence lineage."""

import json

import fig1_taxonomy
import fig2_compiler_precision
import fig3_stereo_blindspots
import fig4_pipeline_md_data
import fig5_pareto_frontier
import fig6_campaign_unified
from plotting import OUT

FIGURES = (
    fig1_taxonomy, fig2_compiler_precision, fig3_stereo_blindspots,
    fig4_pipeline_md_data, fig5_pareto_frontier, fig6_campaign_unified,
)


def main():
    index = {}
    for module in FIGURES:
        name = module.__name__
        index[name] = module.build().save(name)
        for extension in ("pdf", "png"):
            path = OUT / f"{name}.{extension}"
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"No output for {path}")
    (OUT / "figure_sources.json").write_text(json.dumps(index, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    print(f"Validated {len(index)} figure pairs and recorded their sources.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
