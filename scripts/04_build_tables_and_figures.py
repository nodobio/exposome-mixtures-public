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
    parser.add_argument(
        "--only-tables",
        nargs="+",
        default=None,
        help="Subset of table stems to build (e.g. Table3 TableS5 TableS6).",
    )
    parser.add_argument(
        "--only-figures",
        nargs="+",
        default=None,
        help="Subset of figure stems to build (e.g. Fig5 FigS2).",
    )
    args = parser.parse_args()

    repo = args.repo.resolve()
    summary: dict[str, object] = {"seed": SEED, "tables": [], "figures": []}
    run_tables = not args.figures_only and (args.only_tables is not None or args.only_figures is None)
    run_figures = not args.tables_only and (args.only_figures is not None or args.only_tables is None)

    if run_tables:
        summary["tables"] = build_all_tables(repo, only=set(args.only_tables) if args.only_tables else None)
    if run_figures:
        summary["figures"] = build_all_figures(repo, only=set(args.only_figures) if args.only_figures else None)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
