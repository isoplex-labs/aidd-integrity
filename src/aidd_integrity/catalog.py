"""Versioned Atlas index, independent of the frozen Wave-1 evidence ledger."""

from __future__ import annotations

import json
import math
from pathlib import Path

ATLAS_VERSION = "0.2.0"
CATALOG_PATH = Path("evidence/atlas_catalog.json")
PATHOLOGIES = ("P1", "P2", "P3", "P4", "S0")
REGIMES = ("Regime_I", "Regime_II", "Regime_III")


def load_atlas_catalog(root: Path) -> dict:
    """Read a repository's Atlas v0.2 catalog. Never replace missing or invalid input."""
    data = json.loads((Path(root) / CATALOG_PATH).read_bytes())
    if not isinstance(data, dict) or data.get("schema_version") != ATLAS_VERSION:
        raise ValueError("Unsupported Atlas catalog schema_version")
    controls = data.get("positive_controls")
    if not isinstance(controls, list) or not controls or not all(
        isinstance(c, dict) and isinstance(c.get("id"), str) and c["id"] for c in controls
    ):
        raise ValueError("Atlas requires positive_controls")
    control_ids = {c["id"] for c in controls}
    if len(control_ids) != len(controls):
        raise ValueError("Duplicate positive control ID")
    required = (
        ("pathologies", PATHOLOGIES, ("name", "mechanism", "boundary", "prescription",
                                      "exemplars", "positive_controls")),
        ("acceleration_regimes", REGIMES, ("name", "criterion", "entries")),
    )
    for section, ids, fields in required:
        rows = data.get(section)
        if not isinstance(rows, dict) or set(rows) != set(ids):
            raise ValueError(f"Expected {', '.join(ids)} in {section}")
        for key, row in rows.items():
            if not isinstance(row, dict) or not all(row.get(f) for f in fields):
                raise ValueError(f"Incomplete Atlas entry {section}.{key}")
            if section == "pathologies":
                refs = row["positive_controls"]
                if not isinstance(refs, list) or not all(isinstance(c, str) and c in control_ids for c in refs):
                    raise ValueError(f"Invalid control references for {key}")
                entries = row["exemplars"]
            else:
                entries = row["entries"]
            if not isinstance(entries, list) or not all(isinstance(e, dict) and e.get("source") for e in entries):
                raise ValueError(f"Missing evidence in {key}")
    for entry in data["acceleration_regimes"]["Regime_I"]["entries"]:
        speed = entry.get("speedup")
        if not entry.get("baseline") or type(speed) not in (int, float) or not math.isfinite(speed) or speed <= 0:
            raise ValueError("Regime_I requires a baseline and positive finite speedup")
    return data


def summarize_atlas(data: dict) -> dict:
    """Project a full index onto the small summary distributed with the SDK."""
    regimes = data["acceleration_regimes"]
    speeds = [e["speedup"] for e in regimes["Regime_I"]["entries"]]
    return {
        "schema_version": data["schema_version"],
        "positive_controls": len(data["positive_controls"]),
        "pathologies": {k: {"name": v["name"], "exemplars": len(v["exemplars"])}
                        for k, v in data["pathologies"].items()},
        "acceleration_regimes": {k: {"name": v["name"], "entries": len(v["entries"])}
                                 for k, v in regimes.items()},
        "regime_I_speedup_range": [round(min(speeds), 2), round(max(speeds), 2)],
    }
