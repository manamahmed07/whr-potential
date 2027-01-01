"""Exergy content of a natural-gas (methane) flue gas, using the Python API.

1. Excess air from a measured dry O2 reading, flue-gas composition, dew point.
2. Recoverable heat and exergy per kg of flue gas versus inlet temperature.
3. Effect of the allowable outlet temperature on one 400 degC stream.

Run from the repository root:  python examples/flue_gas_exergy.py

All operating values are hypothetical.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))  # allow running without installing

from whrpotential import (  # noqa: E402
    WasteHeatStream,
    air_fuel_ratio,
    analyze_stream,
    excess_air_from_o2,
    flue_gas,
    flue_gas_composition,
)

T0_C = 25.0
O2_DRY = 0.03        # measured O2 in dry flue gas, mole fraction (hypothetical reading)
T_MIN_C = 120.0      # allowable stack temperature, degC (hypothetical limit)


def main() -> None:
    t0 = T0_C + 273.15

    # --- 1. combustion ------------------------------------------------------
    excess = excess_air_from_o2("methane", O2_DRY, basis="dry")
    wet = flue_gas_composition("methane", excess, basis="wet")
    gas = flue_gas("methane", excess)
    print(f"Methane, {100 * O2_DRY:.1f} % O2 (dry) -> excess air = {100 * excess:.1f} %")
    print(f"Air-fuel ratio           = {air_fuel_ratio('methane', excess):.2f} kg air / kg fuel")
    print("Wet flue-gas mole fractions: " + ", ".join(f"{k} {v:.4f}" for k, v in wet.items()))
    print(f"Molar mass               = {1e3 * gas.molar_mass:.2f} g/mol")
    print(f"cp at 150 / 400 degC     = {gas.cp(423.15) / 1e3:.3f} / {gas.cp(673.15) / 1e3:.3f} kJ/(kg K)")
    print(f"Water dew point          = {gas.water_dew_point() - 273.15:.1f} degC at 101.325 kPa")

    # --- 2. specific heat and exergy versus inlet temperature ---------------
    print(f"\nPer kg/s of flue gas cooled to {T_MIN_C:.0f} degC, T0 = {T0_C:.0f} degC:")
    print(f"{'T_in':>6}{'grade':>8}{'Q_rec':>9}{'Ex_rec':>9}{'T_mean':>8}{'Ex/Q':>8}{'Carnot(T_in)':>14}")
    print(f"{'degC':>6}{'':>8}{'kW':>9}{'kW':>9}{'degC':>8}{'-':>8}{'-':>14}")
    inlet_temps = [150, 200, 300, 400, 500, 650, 800, 1000]
    rows = []
    for t_in_c in inlet_temps:
        r = analyze_stream(WasteHeatStream.from_celsius("flue", gas, 1.0, t_in_c, T_MIN_C), t0=t0)
        rows.append(r)
        print(
            f"{t_in_c:>6.0f}{r.grade:>8}{r.heat_recoverable_kw:>9.1f}{r.exergy_recoverable_kw:>9.1f}"
            f"{r.t_mean_c:>8.0f}{r.carnot_factor_mean:>8.3f}{r.carnot_factor_inlet:>14.3f}"
        )

    # --- 3. effect of the outlet limit --------------------------------------
    print("\n5 kg/s at 400 degC: effect of the allowable outlet temperature")
    print(f"{'T_min':>6}{'Q_rec':>9}{'Ex_rec':>9}{'Ex/Q':>8}{'dEx/dQ of last step':>22}")
    print(f"{'degC':>6}{'kW':>9}{'kW':>9}{'-':>8}{'-':>22}")
    previous = None
    for t_min_c in (200, 170, 140, 110, 80):
        r = analyze_stream(WasteHeatStream.from_celsius("flue", gas, 5.0, 400.0, t_min_c), t0=t0)
        if previous is None:
            marginal = ""
        else:
            marginal = (
                f"{(r.exergy_recoverable_kw - previous.exergy_recoverable_kw) / (r.heat_recoverable_kw - previous.heat_recoverable_kw):.3f}"
            )
        print(
            f"{t_min_c:>6.0f}{r.heat_recoverable_kw:>9.0f}{r.exergy_recoverable_kw:>9.0f}"
            f"{r.carnot_factor_mean:>8.3f}{marginal:>22}"
        )
        previous = r

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib not installed; skipping the chart.")
        return

    out_dir = HERE / "output"
    out_dir.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    ax.plot(inlet_temps, [r.carnot_factor_inlet for r in rows], color="#f47230", linewidth=2, marker="o", markersize=5)
    ax.plot(inlet_temps, [r.carnot_factor_mean for r in rows], color="#257de0", linewidth=2, marker="o", markersize=5)
    ax.annotate("Carnot factor at T_in", (inlet_temps[-3], rows[-3].carnot_factor_inlet),
                xytext=(-8, 10), textcoords="offset points", ha="right", fontsize=9, color="#191919")
    ax.annotate("Ex_rec / Q_rec (at mean temperature)", (inlet_temps[-4], rows[-4].carnot_factor_mean),
                xytext=(8, -18), textcoords="offset points", ha="left", fontsize=9, color="#191919")
    ax.set_xlabel("Flue-gas inlet temperature, degC")
    ax.set_ylabel("Exergy per unit of heat, -")
    ax.set_title(
        f"Methane flue gas, {100 * excess:.0f} % excess air, cooled to {T_MIN_C:.0f} degC, T0 = {T0_C:.0f} degC",
        fontsize=10, loc="left", color="#191919",
    )
    ax.set_ylim(0, 0.85)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.tick_params(labelsize=9, colors="#666666")
    ax.xaxis.label.set_color("#666666")
    ax.yaxis.label.set_color("#666666")
    ax.grid(True, color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    chart = out_dir / "flue_gas_exergy_fraction.png"
    fig.savefig(chart, dpi=150)
    print(f"\nChart written to {chart.relative_to(HERE.parent)}")


if __name__ == "__main__":
    main()
