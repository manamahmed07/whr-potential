"""Screen the hypothetical plant inventory in ``plant_inventory.csv``.

Prints the ranked table, writes a Markdown report to ``examples/output/`` and,
if matplotlib is installed, a bar chart of the annual electricity estimate.

Run from the repository root:  python examples/screen_inventory.py

The inventory values are hypothetical.  ETA_II and GRID_EF below are
illustrative assumptions, not measured figures.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))  # allow running without installing

from whrpotential import analyze_inventory, format_table, load_inventory, markdown_report, totals  # noqa: E402

T0_C = 25.0      # ambient temperature, degC
ETA_II = 0.40    # second-law efficiency of the power cycle (illustrative assumption)
GRID_EF = 0.40   # grid emission factor, kg CO2/kWh (illustrative assumption)


def main() -> None:
    inventory = HERE / "plant_inventory.csv"
    results = analyze_inventory(
        load_inventory(inventory), t0=T0_C + 273.15, eta_ii=ETA_II, grid_emission_factor=GRID_EF
    )

    print(f"Hypothetical inventory: {inventory.name}")
    print(f"T0 = {T0_C:g} degC, eta_II = {ETA_II:g} (assumed), grid EF = {GRID_EF:g} kg CO2/kWh (assumed)\n")
    print(format_table(results))

    tot = totals(results)
    print(
        f"\nRecoverable heat {tot['heat_recoverable_kw']:.0f} kW contains "
        f"{tot['exergy_recoverable_kw']:.0f} kW of exergy "
        f"({100 * tot['exergy_recoverable_kw'] / tot['heat_recoverable_kw']:.0f} %)."
    )
    print("\nPer-stream detail:")
    print(f"{'Stream':<44}{'T_mean':>8}{'Carnot':>8}{'Carnot':>8}{'P_el/Q':>8}{'dew pt':>8}")
    print(f"{'':<44}{'degC':>8}{'mean':>8}{'inlet':>8}{'-':>8}{'degC':>8}")
    for r in results:
        dew = f"{r.water_dew_point - 273.15:.0f}" if r.water_dew_point else "-"
        print(
            f"{r.name:<44}{r.t_mean_c:>8.0f}{r.carnot_factor_mean:>8.3f}"
            f"{r.carnot_factor_inlet:>8.3f}{r.first_law_efficiency:>8.3f}{dew:>8}"
        )

    out_dir = HERE / "output"
    out_dir.mkdir(exist_ok=True)
    report = out_dir / "screening_report.md"
    report.write_text(markdown_report(results, GRID_EF, source=inventory.name), encoding="utf-8")
    print(f"\nReport written to {report.relative_to(HERE.parent)}")

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping the chart.")
        return

    ordered = results[::-1]  # best stream at the top
    fig, ax = plt.subplots(figsize=(8.0, 3.8))
    bars = ax.barh([r.name for r in ordered], [r.electric_mwh for r in ordered], height=0.55, color="#257de0")
    ax.bar_label(bars, labels=[f"{r.electric_mwh:,.0f}" for r in ordered], padding=4, color="#191919", fontsize=9)
    ax.set_xlabel("Estimated annual electricity, MWh/a")
    ax.set_title(
        f"Hypothetical inventory, eta_II = {ETA_II:g} (assumed), T0 = {T0_C:g} degC",
        fontsize=10, loc="left", color="#191919",
    )
    ax.set_xlim(0, 1.12 * max(r.electric_mwh for r in results))
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#999999")
    ax.tick_params(axis="y", length=0, labelsize=9, colors="#191919")
    ax.tick_params(axis="x", labelsize=9, colors="#666666")
    ax.xaxis.label.set_color("#666666")
    ax.xaxis.grid(True, color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    chart = out_dir / "annual_electricity.png"
    fig.savefig(chart, dpi=150)
    print(f"Chart written to {chart.relative_to(HERE.parent)}")


if __name__ == "__main__":
    main()
