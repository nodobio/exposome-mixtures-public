#!/usr/bin/env python3
"""Generate all publication tables (CSV + MD) and 600 DPI figures (PNG + PDF).

Reads exclusively from frozen JSON outputs in ``results/``, curated CSVs in
``data/curated/``, and ``preregistration/preregistration_protocol_v1.json``
without altering any upstream or preregistration-locked artifact.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from exposome_mixtures import SEED
from exposome_mixtures.plotting.figures import build_all_figures
from exposome_mixtures.plotting.tables import build_all_tables

DEFAULT_REPO = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser(description="Build Table1-3, TableS1-6, Fig1-5, and FigS1-3.")
    parser.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Path to repository root.")
    parser.add_argument("--tables-only", action="store_true", help="Only build CSV/Markdown tables.")
    parser.add_argument("--figures-only", action="store_true", help="Only build 600 DPI PNG/PDF figures.")
    args = parser.parse_args()

    repo = args.repo.resolve()
    summary: dict[str, object] = {"seed": SEED, "tables": [], "figures": []}

    if not args.figures_only:
        summary["tables"] = build_all_tables(repo)
    if not args.tables_only:
        summary["figures"] = build_all_figures(repo)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
