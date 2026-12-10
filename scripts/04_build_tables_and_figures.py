#!/usr/bin/env python3
"""Generate all publication tables (CSV + MD + XLSX) and 600 DPI figures (PNG + PDF).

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
from exposome_mixtures.plotting.tables import build_all_tables, build_supplementary_excel_workbook

DEFAULT_REPO = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build Table1-3, TableS1-6 (+ XLSX), Fig1-5, FigS1-3, and Graphical_Abstract."
    )
    parser.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Path to repository root.")
    parser.add_argument("--tables-only", action="store_true", help="Only build CSV/Markdown/XLSX tables.")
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
        help="Subset of figure stems to build (e.g. Fig5 FigS2 Graphical_Abstract).",
    )
    parser.add_argument(
        "--skip-xlsx",
        action="store_true",
        help="Skip assembling tables/Supplementary_Tables_S1-S6.xlsx.",
    )
    args = parser.parse_args()

    repo = args.repo.resolve()
    summary: dict[str, object] = {"seed": SEED, "tables": [], "supplementary_xlsx": None, "figures": []}
    run_tables = not args.figures_only and (args.only_tables is not None or args.only_figures is None)
    run_figures = not args.tables_only and (args.only_figures is not None or args.only_tables is None)

    if run_tables:
        only_t = set(args.only_tables) if args.only_tables else None
        table_meta = build_all_tables(repo, only=only_t)
        summary["tables"] = table_meta
        if not args.skip_xlsx and (only_t is None or any(s.startswith("TableS") for s in only_t)):
            summary["supplementary_xlsx"] = build_supplementary_excel_workbook(repo, table_meta)
    if run_figures:
        summary["figures"] = build_all_figures(repo, only=set(args.only_figures) if args.only_figures else None)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
