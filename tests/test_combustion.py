"""Combustion stoichiometry against hand-balanced reactions."""

import pytest

from whrpotential.combustion import (
    air_fuel_ratio,
    excess_air_from_o2,
    flue_gas_composition,
    flue_gas_moles,
    parse_fuel,
)


def test_stoichiometric_methane_moles():
    # CH4 + 2 (O2 + 3.76 N2) -> CO2 + 2 H2O + 7.52 N2
    moles = flue_gas_moles("methane", 0.0)
    assert moles == pytest.approx({"CO2": 1.0, "H2O": 2.0, "O2": 0.0, "N2": 7.52})


def test_stoichiometric_methane_wet_mole_fractions():
    # 1 : 2 : 7.52 of 10.52 mol -> 0.0950 / 0.1901 / 0.7148 (four-figure textbook values)
    x = flue_gas_composition("CH4", 0.0)
    assert x["CO2"] == pytest.approx(0.0950, abs=1e-4)
    assert x["H2O"] == pytest.approx(0.1901, abs=1e-4)
    assert x["N2"] == pytest.approx(0.7148, abs=1e-4)
    assert x["CO2"] == pytest.approx(1.0 / 10.52, rel=1e-12)
    assert x["H2O"] == pytest.approx(2.0 / 10.52, rel=1e-12)
    assert x["N2"] == pytest.approx(7.52 / 10.52, rel=1e-12)
    assert "O2" not in x
    assert sum(x.values()) == pytest.approx(1.0)


def test_methane_20_percent_excess_air():
    moles = flue_gas_moles("methane", 0.20)
    assert moles["O2"] == pytest.approx(0.4)
    assert moles["N2"] == pytest.approx(9.024)
    assert moles["CO2"] == pytest.approx(1.0)
    assert moles["H2O"] == pytest.approx(2.0)


def test_propane_stoichiometric():
    # C3H8 + 5 (O2 + 3.76 N2) -> 3 CO2 + 4 H2O + 18.8 N2
    moles = flue_gas_moles("C3H8", 0.0)
    assert moles == pytest.approx({"CO2": 3.0, "H2O": 4.0, "O2": 0.0, "N2": 18.8})


def test_hydrogen_stoichiometric():
    # H2 + 0.5 (O2 + 3.76 N2) -> H2O + 1.88 N2
    moles = flue_gas_moles("hydrogen", 0.0)
    assert moles == pytest.approx({"CO2": 0.0, "H2O": 1.0, "O2": 0.0, "N2": 1.88})
    assert "CO2" not in flue_gas_composition("H2", 0.0)


@pytest.mark.parametrize("fuel", ["methane", "ethane", "C3H8", (4, 10), (7.5, 13.2)])
@pytest.mark.parametrize("excess", [0.0, 0.15, 1.0])
def test_atom_balance(fuel, excess):
    x, y = parse_fuel(fuel)
    a = (1.0 + excess) * (x + y / 4.0)  # mol O2 supplied
    p = flue_gas_moles(fuel, excess)
    assert p["CO2"] == pytest.approx(x)  # C
    assert 2.0 * p["H2O"] == pytest.approx(y)  # H
    assert 2.0 * p["CO2"] + p["H2O"] + 2.0 * p["O2"] == pytest.approx(2.0 * a)  # O
    assert p["N2"] == pytest.approx(3.76 * a)  # N2


def test_dry_basis_removes_water():
    dry = flue_gas_composition("methane", 0.2, basis="dry")
    assert "H2O" not in dry
    assert dry["O2"] == pytest.approx(0.4 / (1.0 + 0.4 + 9.024))
    assert sum(dry.values()) == pytest.approx(1.0)


@pytest.mark.parametrize("fuel", ["methane", "propane"])
@pytest.mark.parametrize("basis", ["dry", "wet"])
@pytest.mark.parametrize("excess", [0.0, 0.1, 0.35, 2.0])
def test_excess_air_from_o2_round_trip(fuel, basis, excess):
    o2 = flue_gas_composition(fuel, excess, basis=basis).get("O2", 0.0)
    assert excess_air_from_o2(fuel, o2, basis=basis) == pytest.approx(excess, abs=1e-12)


def test_three_percent_dry_o2_methane():
    # e = 0.03 (1 + 7.52) / (2 (1 - 4.76 * 0.03)) = 0.1491
    assert excess_air_from_o2("methane", 0.03) == pytest.approx(0.1491, abs=1e-4)


def test_air_fuel_ratio_methane():
    # Hand calculation: 2 * (31.998 + 3.76 * 28.0134) / 16.043 = 17.12 kg/kg;
    # textbooks quote about 17.2 with M_air = 28.97.
    assert air_fuel_ratio("methane") == pytest.approx(17.12, abs=0.01)
    assert air_fuel_ratio("methane") == pytest.approx(17.2, rel=0.01)
    assert air_fuel_ratio("methane", 0.2) == pytest.approx(1.2 * air_fuel_ratio("methane"))


def test_parse_fuel():
    assert parse_fuel("CH4") == (1.0, 4.0)
    assert parse_fuel("c2h6") == (2.0, 6.0)
    assert parse_fuel("Butane") == (4.0, 10.0)
    assert parse_fuel((3, 8)) == (3.0, 8.0)
    for bad in ["", "diesel", "CO2", (0, 0), (-1, 4)]:
        with pytest.raises(ValueError):
            parse_fuel(bad)


def test_invalid_inputs():
    with pytest.raises(ValueError):
        flue_gas_moles("methane", -0.1)
    with pytest.raises(ValueError):
        flue_gas_composition("methane", 0.1, basis="moist")
    with pytest.raises(ValueError):
        excess_air_from_o2("methane", 0.22)  # more O2 than air contains
