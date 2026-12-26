#!/usr/bin/env python3
"""Repository-local entry point for the deterministic public campaign replay."""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from aidd_integrity.campaign import run_campaign


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare with the stored JSON without rewriting it")
    raise SystemExit(run_campaign(ROOT, check=parser.parse_args().check))
