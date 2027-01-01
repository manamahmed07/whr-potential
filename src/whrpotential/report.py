"""Plain-text table and Markdown report of a ranked inventory (ASCII only)."""

from __future__ import annotations

from typing import Sequence

from .analysis import GRADE_LOW_MAX_C, GRADE_MEDIUM_MAX_C, ZERO_CELSIUS, StreamResult, totals

_COLUMNS = (
    # header, unit, width, formatter
    ("#", "", 2, lambda r: f"{r.rank:d}"),
    ("Stream", "", 0, lambda r: r.name),
    ("Grade", "", 6, lambda r: r.grade),
    ("T_in", "degC", 6, lambda r: f"{r.t_in_c:.0f}"),
    ("T_out", "degC", 6, lambda r: f"{r.t_out_c:.0f}"),
    ("Q_rec", "kW", 8, lambda r: f"{r.heat_recoverable_kw:.0f}"),
    ("Ex_rec", "kW", 8, lambda r: f"{r.exergy_recoverable_kw:.0f}"),
    ("Carnot", "-", 6, lambda r: f"{r.carnot_factor_mean:.3f}"),
    ("P_el", "kW", 7, lambda r: f"{r.electric_kw:.0f}"),
    ("E_el", "MWh/a", 8, lambda r: f"{r.electric_mwh:.0f}"),
    ("CO2", "t/a", 7, lambda r: f"{r.co2_avoided_t:.0f}"),
)


def format_table(results: Sequence[StreamResult]) -> str:
    """Fixed-width ranked table with a totals row.

    Columns: rank, stream, grade, inlet and effective outlet temperature,
    recoverable heat, recoverable exergy, Carnot factor at the thermodynamic
    mean temperature, electric output estimate, annual electricity, avoided CO2.
    """
    name_width = max([len("Stream")] + [len(r.name) for r in results])
    widths = [w if w else name_width for _, _, w, _ in _COLUMNS]

    def line(cells: Sequence[str]) -> str:
        parts = []
        for i, (cell, width) in enumerate(zip(cells, widths)):
            parts.append(cell.ljust(width) if i in (1, 2) else cell.rjust(width))
        return "  ".join(parts).rstrip()

    rows = [
        line([c[0] for c in _COLUMNS]),
        line([c[1] for c in _COLUMNS]),
        line(["-" * w for w in widths]),
    ]
    for r in results:
        rows.append(line([fmt(r) for *_, fmt in _COLUMNS]))
    tot = totals(results)
    rows.append(line(["-" * w for w in widths]))
    rows.append(
        line(
            [
                "", "Total", "", "", "",
                f"{tot['heat_recoverable_kw']:.0f}",
                f"{tot['exergy_recoverable_kw']:.0f}",
                "",
                f"{tot['electric_kw']:.0f}",
                f"{tot['electric_mwh']:.0f}",
                f"{tot['co2_avoided_t']:.0f}",
            ]
        )
    )
    return "\n".join(rows)


def format_notes(results: Sequence[StreamResult]) -> str:
    """One line per stream note (empty string if there are none)."""
    lines = [f"  [{r.rank}] {r.name}: {note}" for r in results for note in r.notes]
    return "\n".join(lines)


def markdown_report(
    results: Sequence[StreamResult],
    grid_emission_factor: float,
    title: str = "Waste-heat recovery screening",
    source: str | None = None,
) -> str:
    """Markdown report: assumptions, ranked summary, per-stream detail, notes.

    Parameters
    ----------
    results
        Ranked results from :func:`whrpotential.analysis.analyze_inventory`.
    grid_emission_factor
        Emission factor used for the avoided-CO2 column [kg CO2 / kWh].
    title
        Report heading.
    source
        Optional name of the inventory file, printed under the heading.
    """
    out: list[str] = [f"# {title}", ""]
    if source:
        out += [f"Inventory: `{source}`", ""]
    if not results:
        out.append("No streams.")
        return "\n".join(out) + "\n"

    t0_c = results[0].t0 - ZERO_CELSIUS
    etas = sorted({r.eta_ii for r in results})
    eta_txt = ", ".join(f"{e:.2f}" for e in etas)
    out += [
        "## Assumptions",
        "",
        f"- Ambient (dead-state) temperature T0 = {t0_c:.1f} degC.",
        f"- Second-law (exergetic) efficiency of the heat-to-power conversion: {eta_txt} "
        "(user input or illustrative default, not a measured figure).",
        f"- Grid emission factor: {grid_emission_factor:.3f} kg CO2/kWh "
        "(user input or illustrative default).",
        "- Thermal exergy only, at constant stream pressure; gas streams as ideal-gas mixtures "
        "without condensation.",
        f"- Temperature grade after U.S. DOE (2008): low < {GRADE_LOW_MAX_C:.0f} degC, "
        f"medium {GRADE_LOW_MAX_C:.0f}-{GRADE_MEDIUM_MAX_C:.0f} degC, high > {GRADE_MEDIUM_MAX_C:.0f} degC.",
        "",
        "## Ranked summary",
        "",
        "| # | Stream | Grade | T_in [degC] | T_out [degC] | Q_rec [kW] | Ex_rec [kW] | Carnot [-] "
        "| P_el [kW] | E_el [MWh/a] | CO2 avoided [t/a] |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in results:
        out.append(
            f"| {r.rank} | {r.name} | {r.grade} | {r.t_in_c:.0f} | {r.t_out_c:.0f} "
            f"| {r.heat_recoverable_kw:.0f} | {r.exergy_recoverable_kw:.0f} "
            f"| {r.carnot_factor_mean:.3f} | {r.electric_kw:.0f} | {r.electric_mwh:.0f} "
            f"| {r.co2_avoided_t:.0f} |"
        )
    tot = totals(results)
    out.append(
        f"| | **Total** | | | | {tot['heat_recoverable_kw']:.0f} | {tot['exergy_recoverable_kw']:.0f} "
        f"| | {tot['electric_kw']:.0f} | {tot['electric_mwh']:.0f} | {tot['co2_avoided_t']:.0f} |"
    )
    out += [
        "",
        "## Stream detail",
        "",
        "| Stream | Fluid | m [kg/s] | h/a | Q to T0 [kW] | Recovered fraction [-] | Ex to T0 [kW] "
        "| Ex left at T_out [kW] | T_mean [degC] | eta_II [-] | P_el / Q_rec [-] | Q_rec [MWh/a] |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in results:
        out.append(
            f"| {r.name} | {r.fluid_name} | {r.mass_flow:.2f} | {r.hours_per_year:.0f} "
            f"| {r.heat_content_kw:.0f} | {r.recovery_fraction:.2f} | {r.exergy_content_kw:.0f} "
            f"| {r.exergy_unrecovered_kw:.0f} | {r.t_mean_c:.0f} | {r.eta_ii:.2f} "
            f"| {r.first_law_efficiency:.3f} | {r.heat_recoverable_mwh:.0f} |"
        )
    noted = [r for r in results if r.notes]
    if noted:
        out += ["", "## Notes", ""]
        for r in noted:
            for note in r.notes:
                out.append(f"- **{r.name}**: {note}")
    out += [
        "",
        "Q_rec: heat released between T_in and T_out = max(T_min, T0). "
        "Ex_rec: thermal exergy released over the same interval. "
        "Carnot: 1 - T0/T_mean with T_mean the thermodynamic mean temperature. "
        "P_el = eta_II x Ex_rec. Screening estimate only.",
    ]
    return "\n".join(out) + "\n"
