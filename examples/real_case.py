"""Test of the package against published data (runs offline from ``data/``).

Source: BCS, Incorporated, "Waste Heat Recovery: Technology and Opportunities
in U.S. Industry", U.S. Department of Energy, Industrial Technologies
Program, March 2008 (Tables 20, 21, A1.1, A1.2, A2.2, A2.14, A2.20), and NIST
Chemistry WebBook enthalpies of combustion.  See ``data/SOURCES.md``.

Four comparisons:

1. Carnot efficiency and work potential of the 29 process rows of Table 20,
   recomputed from the printed exhaust temperatures and heat losses with the
   report's own definitions (``eta = 1 - T0/TH``, ``WP = eta * E``,
   ``T0 = 77 degF``).
2. Waste heat and work potential by temperature group (Table 21), obtained by
   classifying the Table 20 rows with ``temperature_grade``.
3. Flue-gas composition of the report's natural gas (Table A1.2) from the
   combustion helper.
4. Fraction of the fuel's higher heating value lost in the exhaust at the
   300 degF and 77 degF references (Appendix A.2), computed with
   ``analyze_stream`` from the report's stated assumptions, and the exergy of
   the same exhaust compared with the report's work potential.

Nothing is fitted: the inputs are the report's printed temperatures, fuel
composition and excess air, and the NIST heating values.

Run from the repository root:  python examples/real_case.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))  # allow running without installing

from whrpotential import (  # noqa: E402
    IdealGasMixture,
    WasteHeatStream,
    analyze_stream,
    carnot_factor,
    flue_gas_moles,
    steam,
    temperature_grade,
)
from whrpotential.fluids import P_ATM, molar_mass  # noqa: E402

DATA = HERE.parent / "data"
DOE = DATA / "doe_whr_2008"

#: Hydrocarbons of the report's natural gas: formula -> (x, y) in CxHy.
HYDROCARBONS = {"CH4": (1, 4), "C2H6": (2, 6), "C3H8": (3, 8), "C4H10": (4, 10)}

#: Excess air stated in report Appendix A.1.
EXCESS_AIR_STATED = 0.10


def fahrenheit_to_kelvin(t_f: float) -> float:
    """Convert degF to K."""
    return (t_f - 32.0) / 1.8 + 273.15


#: The report's two reference temperatures, 77 degF and 300 degF, in K.
T0 = fahrenheit_to_kelvin(77.0)
T_REF_300F = fahrenheit_to_kelvin(300.0)


def read_table(path: Path) -> list[dict[str, str]]:
    """Read one of the transcribed CSV files (``#`` lines are comments)."""
    with open(path, encoding="utf-8") as handle:
        return list(csv.DictReader(line for line in handle if not line.startswith("#")))


# --------------------------------------------------------------------------
# 1 and 2: Table 20 and Table 21
# --------------------------------------------------------------------------

def table20_comparison() -> list[dict]:
    """Recompute Carnot efficiency and work potential for every Table 20 row.

    ``carnot`` uses the printed degF temperature; ``carnot_from_c`` the printed
    degC temperature (the two are not always consistent in the report).
    """
    out = []
    for row in read_table(DOE / "table20_process_exhaust_gases.csv"):
        t_k = fahrenheit_to_kelvin(float(row["t_exhaust_f"]))
        eta = carnot_factor(t_k, T0)
        heat_77 = float(row["waste_heat_77f_ref_tbtu"])
        heat_300 = float(row["waste_heat_300f_ref_tbtu"] or 0.0)
        wp_reported = float(row["work_potential_tbtu"])
        wp = eta * heat_77
        out.append(
            {
                "sector": row["sector"],
                "source": row["source"],
                "t_f": float(row["t_exhaust_f"]),
                "t_k": t_k,
                "grade": temperature_grade(t_k - 273.15),
                "heat_77": heat_77,
                "heat_300": heat_300,
                "carnot": eta,
                "carnot_from_c": carnot_factor(float(row["t_exhaust_c_as_printed"]) + 273.15, T0),
                "carnot_reported_pct": float(row["carnot_efficiency_pct"]),
                "wp": wp,
                "wp_reported": wp_reported,
                "wp_diff_pct": 100.0 * (wp - wp_reported) / wp_reported if wp_reported else float("nan"),
            }
        )
    return out


def grade_totals(rows: list[dict]) -> dict[str, dict[str, float]]:
    """Sum the Table 20 rows by temperature grade (the grouping of Table 21)."""
    totals = {g: {"heat_77": 0.0, "heat_300": 0.0, "wp_reported_rows": 0.0, "wp": 0.0} for g in ("low", "medium", "high")}
    for r in rows:
        t = totals[r["grade"]]
        t["heat_77"] += r["heat_77"]
        t["heat_300"] += r["heat_300"]
        t["wp_reported_rows"] += r["wp_reported"]
        t["wp"] += r["wp"]
    return totals


# --------------------------------------------------------------------------
# 3 and 4: the report's natural gas
# --------------------------------------------------------------------------

def natural_gas() -> dict:
    """Properties of the natural gas of report Table A1.1, per mole of fuel gas.

    Returns the equivalent ``CxHy`` of the hydrocarbon part, the inert N2 and
    CO2, the molar mass [kg/mol] and the higher heating value [J/mol] from
    the NIST enthalpies of combustion.
    """
    vol = {r["formula"]: float(r["volume_percent"]) / 100.0 for r in read_table(DOE / "tableA1_1_natural_gas_composition.csv")}
    nist = {r["formula"]: r for r in read_table(DATA / "nist_webbook" / "enthalpy_of_combustion.csv")}
    x = sum(vol[f] * c for f, (c, _) in HYDROCARBONS.items())
    y = sum(vol[f] * h for f, (_, h) in HYDROCARBONS.items())
    hhv = sum(vol[f] * -float(nist[f]["delta_c_h_gas_kj_mol"]) * 1e3 for f in HYDROCARBONS)
    mass = (
        sum(vol[f] * float(nist[f]["molecular_weight_g_mol"]) * 1e-3 for f in HYDROCARBONS)
        + vol["N2"] * molar_mass("N2")
        + vol["CO2"] * molar_mass("CO2")
    )
    return {"x": x, "y": y, "n2": vol["N2"], "co2": vol["CO2"], "molar_mass": mass, "hhv_molar": hhv}


def combustion_products(excess: float, oxidant: str = "air") -> dict[str, float]:
    """Moles of exhaust species per mole of the report's natural gas.

    ``oxidant="oxygen"`` removes the air nitrogen (oxy-fuel firing with the
    same excess-oxygen fraction; the report does not print this case).
    """
    gas = natural_gas()
    moles = flue_gas_moles((gas["x"], gas["y"]), excess)
    if oxidant == "oxygen":
        moles["N2"] = 0.0
    elif oxidant != "air":
        raise ValueError("oxidant must be 'air' or 'oxygen'.")
    moles["N2"] += gas["n2"]
    moles["CO2"] += gas["co2"]
    return moles


def composition_percent(excess: float) -> dict[str, float]:
    """Wet exhaust composition in volume % for the report's natural gas."""
    moles = combustion_products(excess)
    total = sum(moles.values())
    return {sp: 100.0 * n / total for sp, n in moles.items()}


def furnace_case(t_exhaust_f: float, excess: float = EXCESS_AIR_STATED, oxidant: str = "air") -> dict[str, float]:
    """Exhaust losses per unit of fuel higher heating value, via ``analyze_stream``.

    Basis: 1 MW of fuel (HHV).  Two models of the same exhaust are evaluated
    with ``T0 = 77 degF`` and a minimum outlet temperature of 300 degF:

    * the package's gas model: one wet ideal-gas stream, no condensation;
    * the report's stated method for water: a dry ideal-gas stream plus a
      ``steam`` stream at the H2O partial pressure, so that cooling to 77 degF
      condenses the water (steam-table enthalpies, latent heat included).

    Returns fractions of the fuel HHV:
    ``q300`` (heat above 300 degF), ``q77_sensible`` and ``ex_sensible``
    (wet-gas model), ``q77_condensing`` and ``ex_condensing`` (two-stream
    model), plus ``carnot`` at the exhaust temperature.
    """
    gas = natural_gas()
    moles = {sp: n for sp, n in combustion_products(excess, oxidant).items() if n > 0.0}
    total = sum(moles.values())
    fuel_rate = 1.0e6 / gas["hhv_molar"]  # mol fuel per second for 1 MW (HHV)
    t_in = fahrenheit_to_kelvin(t_exhaust_f)

    def evaluate(name, fluid, mass_per_mol_fuel):
        stream = WasteHeatStream(name, fluid, fuel_rate * mass_per_mol_fuel, t_in, T_REF_300F, hours_per_year=8760.0)
        return analyze_stream(stream, t0=T0)

    wet = evaluate(
        "wet exhaust",
        IdealGasMixture({sp: n / total for sp, n in moles.items()}),
        sum(n * molar_mass(sp) for sp, n in moles.items()),
    )
    dry_moles = {sp: n for sp, n in moles.items() if sp != "H2O"}
    dry_total = sum(dry_moles.values())
    dry = evaluate(
        "dry exhaust",
        IdealGasMixture({sp: n / dry_total for sp, n in dry_moles.items()}),
        sum(n * molar_mass(sp) for sp, n in dry_moles.items()),
    )
    p_h2o = moles["H2O"] / total * P_ATM
    vapour = evaluate("water vapour", steam(p_h2o), moles["H2O"] * molar_mass("H2O"))

    kw_fuel = 1000.0
    return {
        "q300": wet.heat_recoverable_kw / kw_fuel,
        "q77_sensible": wet.heat_content_kw / kw_fuel,
        "ex_sensible": wet.exergy_content_kw / kw_fuel,
        "q300_condensing": (dry.heat_recoverable_kw + vapour.heat_recoverable_kw) / kw_fuel,
        "q77_condensing": (dry.heat_content_kw + vapour.heat_content_kw) / kw_fuel,
        "ex_condensing": (dry.exergy_content_kw + vapour.exergy_content_kw) / kw_fuel,
        "carnot": carnot_factor(t_in, T0),
        "p_h2o": p_h2o,
    }


def fuel_loss_comparison(excess: float = EXCESS_AIR_STATED) -> list[dict]:
    """Appendix A.2 rows with the computed fractions from :func:`furnace_case`."""
    out = []
    for row in read_table(DOE / "appendixA2_fraction_fuel_lost.csv"):
        case = furnace_case(float(row["t_exhaust_f"]), excess, row["oxidant"])
        case.update(
            furnace=row["furnace"],
            t_f=float(row["t_exhaust_f"]),
            fuel_stated=row["fuel_stated"],
            oxidant=row["oxidant"],
            reported_77=float(row["pct_fuel_lost_77f_ref"]) / 100.0,
            reported_300=float(row["pct_fuel_lost_300f_ref"]) / 100.0,
        )
        out.append(case)
    return out


# --------------------------------------------------------------------------
# Printing
# --------------------------------------------------------------------------

def main() -> None:
    rows = table20_comparison()
    print("1. DOE (2008) Table 20: Carnot efficiency and work potential, T0 = 77 degF")
    print(f"{'Source':<48}{'T':>6}{'grade':>8}{'E(77F)':>9}{'eta rep':>9}{'eta calc':>9}{'WP rep':>8}{'WP calc':>9}{'diff':>8}")
    print(f"{'':<48}{'degF':>6}{'':>8}{'TBtu/yr':>9}{'%':>9}{'%':>9}{'TBtu/yr':>8}{'TBtu/yr':>9}{'%':>8}")
    for r in rows:
        label = f"{r['sector']}: {r['source']}" if r["source"] != r["sector"] else r["source"]
        diff = f"{r['wp_diff_pct']:+.1f}" if r["wp_reported"] else "n/a"
        print(
            f"{label[:47]:<48}{r['t_f']:>6.0f}{r['grade']:>8}{r['heat_77']:>9.1f}{r['carnot_reported_pct']:>9.0f}"
            f"{100 * r['carnot']:>9.1f}{r['wp_reported']:>8.1f}{r['wp']:>9.2f}{diff:>8}"
        )
    total_reported = sum(r["wp_reported"] for r in rows)
    total = sum(r["wp"] for r in rows)
    print(f"{'Sum of rows':<48}{'':>6}{'':>8}{sum(r['heat_77'] for r in rows):>9.1f}{'':>9}{'':>9}{total_reported:>8.1f}{total:>9.2f}{100 * (total - total_reported) / total_reported:>+8.1f}")

    print("\n2. DOE (2008) Table 21: totals by temperature group (rows classified with temperature_grade)")
    table21 = {r["group"]: r for r in read_table(DOE / "table21_temperature_groups.csv")}
    totals = grade_totals(rows)
    print(f"{'group':<8}{'E77 rep':>9}{'E77 calc':>10}{'E300 rep':>10}{'E300 calc':>11}{'WP rep':>8}{'WP calc':>9}{'WP diff %':>11}")
    for g in ("low", "medium", "high"):
        rep, calc = table21[g], totals[g]
        wp_rep = float(rep["work_potential_77f_ref_tbtu"])
        print(
            f"{g:<8}{float(rep['waste_heat_77f_ref_tbtu']):>9.0f}{calc['heat_77']:>10.1f}"
            f"{float(rep['waste_heat_300f_ref_tbtu']):>10.0f}{calc['heat_300']:>11.1f}"
            f"{wp_rep:>8.0f}{calc['wp']:>9.1f}{100 * (calc['wp'] - wp_rep) / wp_rep:>+11.1f}"
        )

    print("\n3. DOE (2008) Table A1.2: exhaust of the report's natural gas, volume %")
    gas = natural_gas()
    reported = {r["species"]: float(r["volume_percent"]) for r in read_table(DOE / "tableA1_2_natural_gas_flue_gas.csv")}
    stoich, stated = composition_percent(0.0), composition_percent(EXCESS_AIR_STATED)
    print(f"natural gas as C{gas['x']:.4f}H{gas['y']:.4f} + {gas['n2']:.4f} N2 + {gas['co2']:.4f} CO2; "
          f"HHV = {gas['hhv_molar'] / gas['molar_mass'] / 1e6:.2f} MJ/kg (NIST)")
    print(f"{'species':<9}{'reported':>10}{'calc, 0 % excess air':>23}{'calc, 10 % excess air':>24}")
    for sp in ("CO2", "H2O", "N2", "O2"):
        rep = f"{reported[sp]:.1f}" if sp in reported else "not listed"
        print(f"{sp:<9}{rep:>10}{stoich[sp]:>23.2f}{stated[sp]:>24.2f}")

    print("\n4. DOE (2008) Appendix A.2: exhaust loss as % of fuel HHV (10 % excess air, as stated in the report)")
    print(f"{'Furnace':<52}{'T':>6}{'300F ref':>10}{'300F ref':>10}{'77F ref':>9}{'77F calc':>10}{'77F calc':>11}{'300F calc':>11}")
    print(f"{'':<52}{'degF':>6}{'reported':>10}{'calc':>10}{'reported':>9}{'no cond.':>10}{'condensing':>11}{'0 % excess':>11}")
    cases = fuel_loss_comparison()
    stoichiometric = fuel_loss_comparison(excess=0.0)
    for c, c0 in zip(cases, stoichiometric):
        print(
            f"{c['furnace'][:51]:<52}{c['t_f']:>6.0f}{100 * c['reported_300']:>10.0f}{100 * c['q300']:>10.1f}"
            f"{100 * c['reported_77']:>9.0f}{100 * c['q77_sensible']:>10.1f}{100 * c['q77_condensing']:>11.1f}"
            f"{100 * c0['q300']:>11.1f}"
        )

    print("\n   Maximum work as % of fuel HHV: report definition (Carnot at exhaust temperature x heat) and exergy")
    print(f"{'Furnace':<52}{'T':>6}{'WP rep.':>9}{'WP def.':>9}{'exergy':>9}{'exergy':>11}{'ratio':>8}")
    print(f"{'':<52}{'degF':>6}{'eta*E77':>9}{'calc':>9}{'no cond.':>9}{'condensing':>11}{'ex/WP':>8}")
    for c in cases:
        wp_reported = c["carnot"] * c["reported_77"]
        wp_calc = c["carnot"] * c["q77_condensing"]
        print(
            f"{c['furnace'][:51]:<52}{c['t_f']:>6.0f}{100 * wp_reported:>9.1f}{100 * wp_calc:>9.1f}"
            f"{100 * c['ex_sensible']:>9.1f}{100 * c['ex_condensing']:>11.1f}{c['ex_condensing'] / wp_calc:>8.2f}"
        )


if __name__ == "__main__":
    main()
