"""Comparison with published data (offline; reads the transcribed files in ``data/``).

Source: BCS, Incorporated, "Waste Heat Recovery: Technology and Opportunities
in U.S. Industry", U.S. DOE Industrial Technologies Program, March 2008, and
NIST Chemistry WebBook enthalpies of combustion (see ``data/SOURCES.md``).

The calculations live in ``examples/real_case.py`` so that the numbers quoted
in the README are the ones tested here.  Where the package and the report
differ, the tolerances below record the size of the difference that was found;
they were not obtained by adjusting any input.
"""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

_spec = importlib.util.spec_from_file_location("real_case", ROOT / "examples" / "real_case.py")
real_case = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(real_case)


@pytest.fixture(scope="module")
def table20():
    return real_case.table20_comparison()


@pytest.fixture(scope="module")
def furnaces():
    return {c["furnace"]: c for c in real_case.fuel_loss_comparison()}


# --------------------------------------------------------------------------
# Integrity of the transcription
# --------------------------------------------------------------------------

def test_data_files_are_present():
    assert (DATA / "SOURCES.md").is_file()
    for name in (
        "table20_process_exhaust_gases.csv",
        "table20_subtotals.csv",
        "table21_temperature_groups.csv",
        "tableA1_1_natural_gas_composition.csv",
        "tableA1_2_natural_gas_flue_gas.csv",
        "appendixA2_fraction_fuel_lost.csv",
    ):
        assert (DATA / "doe_whr_2008" / name).is_file(), name
    assert (DATA / "nist_webbook" / "enthalpy_of_combustion.csv").is_file()


def test_reference_temperatures():
    # 77 degF = 25 degC exactly; 300 degF = 148.9 degC
    assert real_case.T0 == pytest.approx(298.15)
    assert real_case.T_REF_300F == pytest.approx(422.039, abs=1e-3)


def test_table20_rows_sum_to_the_printed_subtotals(table20):
    """The 29 transcribed rows reproduce the report's own sector subtotals."""
    assert len(table20) == 29
    sector_of = {
        "Aluminum Primary": "Aluminum",
        "Aluminum Secondary": "Aluminum",
    }
    sums: dict[str, list[float]] = {}
    for r in table20:
        s = sums.setdefault(sector_of.get(r["sector"], r["sector"]), [0.0, 0.0, 0.0])
        s[0] += r["heat_77"]
        s[1] += r["heat_300"]
        s[2] += r["wp_reported"]
    printed = {r["sector"]: r for r in real_case.read_table(real_case.DOE / "table20_subtotals.csv")}
    for sector, (heat_77, heat_300, wp) in sums.items():
        row = printed[sector]
        assert heat_77 == pytest.approx(float(row["waste_heat_77f_ref_tbtu"]), abs=0.15), sector
        if row["waste_heat_300f_ref_tbtu"]:
            assert heat_300 == pytest.approx(float(row["waste_heat_300f_ref_tbtu"]), abs=0.15), sector
        if sector == "Iron/Steel Making":
            # Printed subtotal 52.3 TBtu/yr (Table 12 prints 49.2); the printed rows sum to 50.3.
            assert wp == pytest.approx(50.3, abs=0.05)
            assert float(row["work_potential_tbtu"]) == 52.3
        else:
            assert wp == pytest.approx(float(row["work_potential_tbtu"]), abs=0.15), sector
    total = printed["Total"]
    assert sum(r["heat_77"] for r in table20) == pytest.approx(float(total["waste_heat_77f_ref_tbtu"]), abs=0.5)
    assert sum(r["heat_300"] for r in table20) == pytest.approx(float(total["waste_heat_300f_ref_tbtu"]), abs=0.75)


# --------------------------------------------------------------------------
# 1. Carnot efficiency and work potential (Table 20)
# --------------------------------------------------------------------------

def test_carnot_efficiencies_of_table20_are_reproduced(table20):
    """1 - T0/TH from the printed degF temperature rounds to the printed whole percent.

    One row differs: "Boilers, conventional fuels with recovery" is printed as
    300 degF / 150 degC with 30 %.  300 degF gives 29.4 %; the printed 150 degC
    (= 302 degF) gives 29.5 %, which rounds to the printed value.
    """
    exceptions = []
    for r in table20:
        printed = r["carnot_reported_pct"]
        if round(100.0 * r["carnot"]) == printed:
            continue
        exceptions.append(r["source"])
        assert round(100.0 * r["carnot_from_c"]) == printed, r["source"]
        assert 100.0 * r["carnot"] == pytest.approx(printed, abs=0.7), r["source"]
    assert exceptions == ["Conventional Fuels with Recovery"]


def test_blast_furnace_gas_temperature_as_printed(table20):
    """200 degF is printed beside 430 degC; only the degF value gives the printed 19 %."""
    row = next(r for r in table20 if r["source"] == "Blast Furnace Gas")
    assert round(100.0 * row["carnot"]) == 19
    assert round(100.0 * row["carnot_from_c"]) == 58


def test_work_potentials_of_table20_are_reproduced(table20):
    for r in table20:
        # printed to 0.1 TBtu/yr from heat losses printed to 0.1 TBtu/yr
        tolerance = max(0.1, 0.01 * r["wp_reported"])
        assert r["wp"] == pytest.approx(r["wp_reported"], abs=tolerance), r["source"]
    total_reported = sum(r["wp_reported"] for r in table20)
    total = sum(r["wp"] for r in table20)
    assert total == pytest.approx(total_reported, rel=0.002)


# --------------------------------------------------------------------------
# 2. Temperature groups (Table 21)
# --------------------------------------------------------------------------

def test_grade_classification_reproduces_table21(table20):
    printed = {r["group"]: r for r in real_case.read_table(real_case.DOE / "table21_temperature_groups.csv")}
    totals = real_case.grade_totals(table20)
    assert [sum(1 for r in table20 if r["grade"] == g) for g in ("low", "medium", "high")] == [9, 10, 10]
    for group in ("low", "medium", "high"):
        rep, calc = printed[group], totals[group]
        assert calc["heat_77"] == pytest.approx(float(rep["waste_heat_77f_ref_tbtu"]), abs=0.6), group
        assert calc["heat_300"] == pytest.approx(float(rep["waste_heat_300f_ref_tbtu"]), abs=0.6), group
    assert totals["medium"]["wp"] == pytest.approx(216.0, abs=0.6)
    assert totals["high"]["wp"] == pytest.approx(86.0, abs=0.6)
    # Low group: Table 21 prints 287 TBtu/yr; the printed Table 20 rows of this group sum to 285.0
    # and the recomputed values to 284.1 (1.0 % below the printed 287).
    assert totals["low"]["wp_reported_rows"] == pytest.approx(285.0, abs=0.05)
    assert totals["low"]["wp"] == pytest.approx(287.0, rel=0.011)


# --------------------------------------------------------------------------
# 3. Combustion products of the report's natural gas (Table A1.2)
# --------------------------------------------------------------------------

def test_natural_gas_exhaust_composition_matches_table_a1_2_without_excess_air():
    printed = {
        r["species"]: float(r["volume_percent"])
        for r in real_case.read_table(real_case.DOE / "tableA1_2_natural_gas_flue_gas.csv")
    }
    stoichiometric = real_case.composition_percent(0.0)
    for species in ("CO2", "H2O", "N2"):
        assert stoichiometric[species] == pytest.approx(printed[species], abs=0.05), species
    assert stoichiometric["O2"] == 0.0

    # With the 10 % excess air named in the table caption the helper gives a different
    # composition (and 1.7 % O2, a species the printed table does not list).
    stated = real_case.composition_percent(0.10)
    assert stated["CO2"] == pytest.approx(8.90, abs=0.01)
    assert stated["H2O"] == pytest.approx(17.18, abs=0.01)
    assert stated["N2"] == pytest.approx(72.17, abs=0.01)
    assert stated["O2"] == pytest.approx(1.74, abs=0.01)
    assert abs(stated["H2O"] - printed["H2O"]) > 1.0


def test_natural_gas_heating_value_from_nist():
    gas = real_case.natural_gas()
    assert gas["x"] == pytest.approx(1.0372)
    assert gas["y"] == pytest.approx(4.0328)
    # 0.9327*890.7 + 0.0379*1560.7 + 0.0057*2219.2 + 0.0029*2877.5 kJ/mol
    assert gas["hhv_molar"] == pytest.approx(910.90e3, rel=1e-4)
    assert gas["hhv_molar"] / gas["molar_mass"] / 1e6 == pytest.approx(52.95, abs=0.01)


# --------------------------------------------------------------------------
# 4. Exhaust loss as a fraction of fuel input (Appendix A.2)
# --------------------------------------------------------------------------

def test_loss_above_300F_as_fraction_of_fuel_input(furnaces):
    """Sensible heat above 300 degF: no condensation involved, like-for-like with the gas model.

    Found: computed minus reported between -3.1 and +0.6 percentage points
    (reported values are whole percents).
    """
    differences = {name: 100.0 * (c["q300"] - c["reported_300"]) for name, c in furnaces.items()}
    assert len(differences) == 8
    for name, diff in differences.items():
        assert -3.5 < diff < 1.0, (name, diff)
    # rows for which the report does not state the fuel agree within its rounding
    for name in (
        "Secondary aluminum no heat recovery",
        "Secondary aluminum with recovery",
        "Industrial boilers no heat recovery",
        "Industrial boilers conventional fuels with recovery",
    ):
        assert abs(differences[name]) < 0.6, name
    # glass rows (natural gas stated) are 0.4 to 3.1 points below the report
    for name in ("Glass regenerative / electric boost", "Glass recuperative melter", "Glass direct melter", "Glass oxy-fuel"):
        assert -3.5 < differences[name] < 0.0, name


def test_ideal_gas_water_agrees_with_steam_tables_above_300F(furnaces):
    """Above 300 degF the wet ideal-gas stream and the dry-gas + IAPWS-95 steam pair agree."""
    for name, c in furnaces.items():
        assert c["q300"] == pytest.approx(c["q300_condensing"], abs=5e-4), name


def test_loss_to_77F_reference_needs_the_latent_heat(furnaces):
    """The report's 77 degF figures include condensation of the water vapour; the gas model does not."""
    for name, c in furnaces.items():
        gap_sensible = 100.0 * (c["reported_77"] - c["q77_sensible"])
        gap_condensing = 100.0 * (c["reported_77"] - c["q77_condensing"])
        # gas model without condensation: 11 to 16 points of fuel input below the report
        assert 10.5 < gap_sensible < 16.0, (name, gap_sensible)
        # dry gas + steam condensing at its partial pressure: 1.3 to 5.8 points below the report
        assert 1.0 < gap_condensing < 6.5, (name, gap_condensing)
        assert c["q77_condensing"] > c["q77_sensible"]


def test_exergy_is_below_the_report_work_potential(furnaces):
    """Second law: exergy of a cooling gas stream < heat x Carnot factor at the exhaust temperature."""
    for name, c in furnaces.items():
        assert 0.0 < c["ex_sensible"] < c["carnot"] * c["q77_sensible"], name
        wp = c["carnot"] * c["q77_condensing"]
        assert c["ex_sensible"] < c["ex_condensing"] < wp, name
        # found: exergy is 40 % to 68 % of the work potential as the report defines it
        assert 0.38 < c["ex_condensing"] / wp < 0.70, (name, c["ex_condensing"] / wp)


def test_example_script_prints_all_four_comparisons(capsys):
    real_case.main()
    out = capsys.readouterr().out
    for heading in ("1. DOE (2008) Table 20", "2. DOE (2008) Table 21", "3. DOE (2008) Table A1.2", "4. DOE (2008) Appendix A.2"):
        assert heading in out
    assert out.isascii()
