"""Command-line interface: ``whr-potential streams.csv --t0 25 --eta-ii 0.4``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

from . import __version__
from .analysis import (
    DEFAULT_ETA_II_ILLUSTRATIVE,
    DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE,
    ZERO_CELSIUS,
    analyze_inventory,
)
from .io import load_inventory
from .report import format_notes, format_table, markdown_report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="whr-potential",
        description=(
            "Screen an inventory of waste-heat streams: recoverable heat, exergy, "
            "electric output estimate and ranking."
        ),
    )
    parser.add_argument("inventory", help="stream inventory file (.csv or .json)")
    parser.add_argument(
        "--t0", type=float, default=25.0, metavar="DEGC",
        help="ambient (dead-state) temperature in degC (default: 25)",
    )
    parser.add_argument(
        "--eta-ii", type=float, default=DEFAULT_ETA_II_ILLUSTRATIVE, metavar="ETA",
        help=(
            "second-law (exergetic) efficiency of the heat-to-power conversion, 0-1 "
            f"(default: {DEFAULT_ETA_II_ILLUSTRATIVE}, an illustrative assumption)"
        ),
    )
    parser.add_argument(
        "--grid-ef", type=float, default=DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE, metavar="KG_PER_KWH",
        help=(
            "grid emission factor in kg CO2/kWh "
            f"(default: {DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE}, an illustrative assumption)"
        ),
    )
    parser.add_argument(
        "--sort", choices=("electric", "exergy", "heat"), default="electric",
        help="ranking criterion: annual electricity, recoverable exergy rate or recoverable heat rate",
    )
    parser.add_argument("--report", metavar="FILE.md", help="also write a Markdown report to this file")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point.  Returns the process exit code (0 on success, 2 on input errors)."""
    args = build_parser().parse_args(argv)
    try:
        streams = load_inventory(args.inventory)
        results = analyze_inventory(
            streams,
            t0=args.t0 + ZERO_CELSIUS,
            eta_ii=args.eta_ii,
            grid_emission_factor=args.grid_ef,
            sort_by=args.sort,
        )
    except (OSError, ValueError) as exc:
        print(f"whr-potential: error: {exc}", file=sys.stderr)
        return 2

    print(
        f"Waste-heat screening of {args.inventory}\n"
        f"T0 = {args.t0:g} degC, eta_II = {args.eta_ii:g}, "
        f"grid emission factor = {args.grid_ef:g} kg CO2/kWh, ranked by {args.sort}\n"
    )
    print(format_table(results))
    notes = format_notes(results)
    if notes:
        print("\nNotes:")
        print(notes)
    if args.report:
        report_path = Path(args.report)
        if report_path.parent != Path(""):
            report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(
            markdown_report(results, args.grid_ef, source=Path(args.inventory).name),
            encoding="utf-8",
        )
        print(f"\nMarkdown report written to {report_path}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
