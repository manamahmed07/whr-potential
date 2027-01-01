"""Exergy relations: closed forms, second-law bounds, additivity."""

import math

import pytest

from whrpotential.exergy import (
    carnot_factor,
    mean_thermodynamic_temperature,
    specific_exergy_change,
    specific_flow_exergy,
    specific_heat_release,
)
from whrpotential.fluids import ConstantCpFluid, Water, air, flue_gas, steam

T0 = 298.15

FLUIDS = {
    "constant_cp": ConstantCpFluid(1100.0),
    "air": air(),
    "flue_gas": flue_gas("methane", 0.15),
    "water": Water(2.0e6),
}


@pytest.mark.parametrize("cp", [1005.0, 4180.0])
@pytest.mark.parametrize("t", [320.0, 500.0, 900.0, 1500.0])
@pytest.mark.parametrize("t0", [273.15, 298.15, 313.15])
def test_constant_cp_closed_form(cp, t, t0):
    # ex = cp [(T - T0) - T0 ln(T / T0)]
    expected = cp * ((t - t0) - t0 * math.log(t / t0))
    assert specific_flow_exergy(ConstantCpFluid(cp), t, t0) == pytest.approx(expected, rel=1e-12)


def test_constant_cp_textbook_number():
    # cp = 1.0 kJ/(kg K), T = 600 K, T0 = 300 K:
    # ex = 1.0 * (300 - 300 ln 2) = 92.06 kJ/kg
    assert specific_flow_exergy(ConstantCpFluid(1000.0), 600.0, 300.0) / 1e3 == pytest.approx(92.06, abs=0.005)


def test_constant_cp_mean_temperature_is_log_mean():
    f = ConstantCpFluid(1234.0)
    t_hot, t_cold = 700.0, 400.0
    expected = (t_hot - t_cold) / math.log(t_hot / t_cold)
    assert mean_thermodynamic_temperature(f, t_hot, t_cold) == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("name", FLUIDS)
def test_exergy_is_zero_at_t0(name):
    assert specific_flow_exergy(FLUIDS[name], T0, T0) == 0.0
    # and vanishes quadratically close to T0: ex ~ cp dT^2 / (2 T0)
    f = FLUIDS[name]
    d_t = 0.5
    approx = float(f.cp(T0)) * d_t**2 / (2.0 * T0)
    assert specific_flow_exergy(f, T0 + d_t, T0) == pytest.approx(approx, rel=0.01)


@pytest.mark.parametrize("name", FLUIDS)
@pytest.mark.parametrize("t", [280.0, 310.0, 400.0, 480.0])
def test_exergy_is_positive_away_from_t0(name, t):
    assert specific_flow_exergy(FLUIDS[name], t, T0) > 0.0


@pytest.mark.parametrize("name", FLUIDS)
@pytest.mark.parametrize("t_in,t_min", [(480.0, 350.0), (450.0, 300.0), (330.0, 310.0)])
def test_additivity(name, t_in, t_min):
    f = FLUIDS[name]
    total = specific_flow_exergy(f, t_in, T0)
    recoverable = specific_exergy_change(f, t_in, t_min, T0)
    remainder = specific_flow_exergy(f, t_min, T0)
    assert total == pytest.approx(recoverable + remainder, rel=1e-10)
    assert 0.0 < recoverable < total


@pytest.mark.parametrize("name", FLUIDS)
@pytest.mark.parametrize("t_in,t_min", [(480.0, 350.0), (450.0, 300.0), (330.0, 310.0), (400.0, T0)])
def test_recoverable_exergy_bounded_by_carnot_at_inlet(name, t_in, t_min):
    f = FLUIDS[name]
    q = specific_heat_release(f, t_in, t_min)
    ex = specific_exergy_change(f, t_in, t_min, T0)
    t_mean = mean_thermodynamic_temperature(f, t_in, t_min)
    assert t_min < t_mean < t_in
    assert ex == pytest.approx(q * carnot_factor(t_mean, T0), rel=1e-10)
    assert ex <= q * carnot_factor(t_in, T0)
    assert ex >= q * carnot_factor(t_min, T0) - 1e-9


@pytest.mark.parametrize("t_in", [600.0, 1000.0, 1800.0])
def test_bound_for_hot_gases(t_in):
    f = flue_gas("methane", 0.1)
    q = specific_heat_release(f, t_in, 420.0)
    ex = specific_exergy_change(f, t_in, 420.0, T0)
    assert 0.0 < ex <= q * carnot_factor(t_in, T0)


def test_air_exergy_against_table_A17():
    # Cengel & Boles Table A-17: air 300 K -> 600 K, dh = 306.83 kJ/kg,
    # ds0 = 2.40902 - 1.70203 = 0.70699 kJ/(kg K); with T0 = 300 K
    # ex = 306.83 - 300 * 0.70699 = 94.73 kJ/kg.
    ex = specific_flow_exergy(air(), 600.0, 300.0) / 1e3
    assert ex == pytest.approx(94.73, rel=0.01)


def test_condensing_steam_mean_temperature():
    # Steam at 1 atm cooled from 150 to 50 degC releases most heat at 100 degC,
    # so T_mean lies just below the saturation temperature.
    st = steam(101325.0)
    t_mean = mean_thermodynamic_temperature(st, 423.15, 323.15)
    assert 360.0 < t_mean < st.t_sat + 1.0


def test_carnot_factor():
    assert carnot_factor(600.0, 300.0) == pytest.approx(0.5)
    assert carnot_factor(300.0, 300.0) == 0.0
    with pytest.raises(ValueError):
        carnot_factor(0.0, 300.0)
