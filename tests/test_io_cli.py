"""Inventory readers, report writers and the command-line interface."""

import json
from pathlib import Path

import pytest

from whrpotential import analyze_inventory, format_table, load_inventory, markdown_report
from whrpotential.cli import main
from whrpotential.fluids import ConstantCpFluid, IdealGasMixture, Water, air
from whrpotential.io import load_csv, load_json, parse_composition, stream_from_record

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "plant_inventory.csv"

CSV_TEXT = """# comment line
name,fluid,mass_flow_kg_s,flow_nm3_h,t_in_c,t_min_c,hours_per_year,excess_air,composition,pressure_kpa,cp_kj_kg_k,eta_ii,notes
Furnace,flue_gas:methane,2.0,,500,150,7000,0.2,,,,,
Kiln,mixture,,10000,300,160,8000,,N2=0.65;CO2=0.20;H2O=0.10;O2=0.05,,,0.35,dusty
Hot water,water,4.0,,120,60,6000,,,400,,,
Oil,constant_cp,3.0,,250,120,,,,,2.2,,
Air,air,1.0,,90,40,5000,,,,,,
"""


def test_load_csv(tmp_path):
    path = tmp_path / "streams.csv"
    path.write_text(CSV_TEXT, encoding="utf-8")
    streams = load_csv(path)
    assert [s.name for s in streams] == ["Furnace", "Kiln", "Hot water", "Oil", "Air"]

    furnace, kiln, hot_water, oil, air_stream = streams
    assert isinstance(furnace.fluid, IdealGasMixture)
    assert furnace.fluid.mole_fractions["O2"] == pytest.approx(0.4 / 12.424)
    assert furnace.t_in == pytest.approx(773.15)
    assert furnace.t_min == pytest.approx(423.15)
    assert furnace.hours_per_year == 7000.0

    # 10000 Nm3/h of a gas with M = 0.65*28.013 + 0.20*44.010 + 0.10*18.015 + 0.05*31.999 g/mol
    m_mix = 0.65 * 28.0135 + 0.20 * 44.0098 + 0.10 * 18.0153 + 0.05 * 31.9988
    expected = 10000.0 / 3600.0 * 101325.0 * m_mix * 1e-3 / (8.314462618 * 273.15)
    assert kiln.mass_flow == pytest.approx(expected, rel=1e-5)
    assert kiln.eta_ii == 0.35
    assert kiln.notes == "dusty"

    assert isinstance(hot_water.fluid, Water)
    assert hot_water.fluid.pressure == pytest.approx(400e3)
    assert isinstance(oil.fluid, ConstantCpFluid)
    assert oil.fluid.cp(400.0) == pytest.approx(2200.0)
    assert oil.hours_per_year == 8000.0  # default
    assert air_stream.fluid.mole_fractions == air().mole_fractions


def test_load_json_both_layouts(tmp_path):
    records = [
        {"name": "Furnace", "fluid": "flue_gas:C3H8", "mass_flow_kg_s": 2.0, "t_in_c": 500,
         "t_min_c": 150, "excess_air": 0.1},
        {"name": "Kiln", "fluid": "mixture", "flow_nm3_h": 5000, "t_in_c": 320, "t_min_c": 170,
         "composition": {"N2": 0.7, "CO2": 0.2, "H2O": 0.1}, "hours_per_year": 7500},
    ]
    as_list = tmp_path / "a.json"
    as_list.write_text(json.dumps(records), encoding="utf-8")
    as_object = tmp_path / "b.json"
    as_object.write_text(json.dumps({"streams": records}), encoding="utf-8")

    for path in (as_list, as_object):
        streams = load_json(path)
        assert [s.name for s in streams] == ["Furnace", "Kiln"]
        assert streams[1].fluid.mole_fractions["CO2"] == pytest.approx(0.2)
        assert streams[1].hours_per_year == 7500.0
    assert load_inventory(as_list)[0].name == "Furnace"


def test_csv_and_json_give_identical_results(tmp_path):
    csv_path = tmp_path / "s.csv"
    csv_path.write_text(
        "name,fluid,mass_flow_kg_s,t_in_c,t_min_c,hours_per_year,excess_air\n"
        "A,flue_gas,3.0,400,150,7000,0.15\n",
        encoding="utf-8",
    )
    json_path = tmp_path / "s.json"
    json_path.write_text(
        json.dumps([{"name": "A", "fluid": "flue_gas", "mass_flow_kg_s": 3.0, "t_in_c": 400,
                     "t_min_c": 150, "hours_per_year": 7000, "excess_air": 0.15}]),
        encoding="utf-8",
    )
    a = analyze_inventory(load_inventory(csv_path))[0]
    b = analyze_inventory(load_inventory(json_path))[0]
    assert a == b


def test_parse_composition():
    assert parse_composition("N2=0.7; CO2=0.2 ;H2O=0.1") == {"N2": 0.7, "CO2": 0.2, "H2O": 0.1}
    assert parse_composition("N2:0.79, O2:0.21") == {"N2": 0.79, "O2": 0.21}
    assert parse_composition({"N2": 1}) == {"N2": 1.0}
    with pytest.raises(ValueError):
        parse_composition("N2 0.7")
    with pytest.raises(ValueError):
        parse_composition("")


@pytest.mark.parametrize(
    "record",
    [
        {"fluid": "air", "mass_flow_kg_s": 1, "t_in_c": 100, "t_min_c": 50},  # no name
        {"name": "x", "fluid": "lava", "mass_flow_kg_s": 1, "t_in_c": 100, "t_min_c": 50},
        {"name": "x", "fluid": "air", "t_in_c": 100, "t_min_c": 50},  # no flow
        {"name": "x", "fluid": "air", "mass_flow_kg_s": 1, "flow_nm3_h": 5, "t_in_c": 100, "t_min_c": 50},
        {"name": "x", "fluid": "water", "flow_nm3_h": 5, "t_in_c": 80, "t_min_c": 50},
        {"name": "x", "fluid": "air", "mass_flow_kg_s": 1, "t_in_c": 100},  # no t_min
        {"name": "x", "fluid": "air", "mass_flow_kg_s": "lots", "t_in_c": 100, "t_min_c": 50},
        {"name": "x", "fluid": "mixture", "mass_flow_kg_s": 1, "t_in_c": 100, "t_min_c": 50},
        {"name": "x", "fluid": "constant_cp", "mass_flow_kg_s": 1, "t_in_c": 100, "t_min_c": 50},
        {"name": "x", "fluid": "air", "mass_flow_kg_s": 1, "t_in_c": 100, "t_min_c": 50, "tmin": 3},
    ],
)
def test_bad_records_raise(record):
    with pytest.raises(ValueError):
        stream_from_record(record)


def test_unsupported_extension(tmp_path):
    path = tmp_path / "streams.xlsx"
    path.write_text("x", encoding="utf-8")
    with pytest.raises(ValueError):
        load_inventory(path)


def test_example_inventory_loads_and_ranks():
    results = analyze_inventory(load_inventory(EXAMPLE))
    assert len(results) == 6
    assert {r.grade for r in results} == {"low", "medium", "high"}
    assert [r.rank for r in results] == [1, 2, 3, 4, 5, 6]
    table = format_table(results)
    assert "Total" in table and results[0].name in table
    assert table.isascii()


def test_example_csv_and_json_inventories_agree():
    from_csv = analyze_inventory(load_inventory(EXAMPLE))
    from_json = analyze_inventory(load_inventory(EXAMPLE.with_suffix(".json")))
    assert from_csv == from_json


def test_markdown_report_content():
    results = analyze_inventory(load_inventory(EXAMPLE), eta_ii=0.3)
    text = markdown_report(results, 0.5, source="plant_inventory.csv")
    assert text.startswith("# Waste-heat recovery screening")
    assert "| 1 | " + results[0].name in text
    assert "0.30" in text and "0.500 kg CO2/kWh" in text
    assert "illustrative" in text
    assert text.isascii()
    assert markdown_report([], 0.4).strip().endswith("No streams.")


def test_cli_prints_table_and_writes_report(tmp_path, capsys):
    report = tmp_path / "out" / "report.md"
    code = main([str(EXAMPLE), "--t0", "25", "--eta-ii", "0.4", "--report", str(report)])
    out = capsys.readouterr().out
    assert code == 0
    assert "Rotary kiln exhaust" in out and "Total" in out
    assert "eta_II = 0.4" in out
    assert report.exists()
    assert "## Ranked summary" in report.read_text(encoding="utf-8")


def test_cli_sort_option_changes_order(capsys):
    assert main([str(EXAMPLE), "--sort", "heat"]) == 0
    out = capsys.readouterr().out
    first_row = next(line for line in out.splitlines() if line.lstrip().startswith("1 "))
    expected = analyze_inventory(load_inventory(EXAMPLE), sort_by="heat")[0].name
    assert expected in first_row


def test_cli_reports_input_errors(tmp_path, capsys):
    assert main([str(tmp_path / "missing.csv")]) == 2
    assert "error" in capsys.readouterr().err
    bad = tmp_path / "bad.csv"
    bad.write_text("name,fluid,mass_flow_kg_s,t_in_c,t_min_c\nx,air,1,10,5\n", encoding="utf-8")
    assert main([str(bad), "--t0", "25"]) == 2  # colder than ambient
    assert "not a waste-heat source" in capsys.readouterr().err
