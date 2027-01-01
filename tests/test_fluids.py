"""Fluid property models against air tables, steam tables and direct quadrature."""

import math

import numpy as np
import pytest
from scipy.integrate import quad

from CoolProp.CoolProp import PropsSI

from whrpotential import fluids
from whrpotential.fluids import (
    ConstantCpFluid,
    IdealGasMixture,
    Water,
    air,
    cp0_molar,
    flue_gas,
    normal_volume_to_mass_flow,
    species_enthalpy_molar,
    species_entropy_molar,
    steam,
)

# Cengel & Boles, Table A-17 (ideal-gas properties of air): T [K] -> (h [kJ/kg], s0 [kJ/(kg K)])
A17 = {300.0: (300.19, 1.70203), 600.0: (607.02, 2.40902), 1000.0: (1046.04, 2.96770)}


def test_air_enthalpy_rise_300_to_600_K_vs_table_A17():
    dh = (air().h(600.0) - air().h(300.0)) / 1e3
    reference = A17[600.0][0] - A17[300.0][0]  # 306.83 kJ/kg
    assert reference == pytest.approx(306.83)
    assert dh == pytest.approx(reference, rel=0.01)
    # The agreement is in fact much better than the 1 % requirement.
    assert dh == pytest.approx(reference, rel=0.002)


def test_air_enthalpy_rise_300_to_1000_K_vs_table_A17():
    dh = (air().h(1000.0) - air().h(300.0)) / 1e3
    assert dh == pytest.approx(A17[1000.0][0] - A17[300.0][0], rel=0.005)


@pytest.mark.parametrize("t_hot", [600.0, 1000.0])
def test_air_entropy_function_vs_table_A17(t_hot):
    ds = (air().s(t_hot) - air().s(300.0)) / 1e3
    assert ds == pytest.approx(A17[t_hot][1] - A17[300.0][1], rel=0.005)


def test_air_molar_mass_and_gas_constant():
    a = air()
    assert a.molar_mass * 1e3 == pytest.approx(28.97, abs=0.01)
    assert a.gas_constant == pytest.approx(287.0, abs=0.2)
    assert sum(a.mole_fractions.values()) == pytest.approx(1.0)
    assert sum(a.mass_fractions.values()) == pytest.approx(1.0)


def test_air_normal_density():
    # Dry air at 0 degC, 101.325 kPa: 1.292 - 1.293 kg/m3
    assert air().density(273.15, 101325.0) == pytest.approx(1.2925, abs=0.001)
    assert normal_volume_to_mass_flow(air(), 3600.0) == pytest.approx(1.2925, abs=0.001)
    with pytest.raises(TypeError):
        normal_volume_to_mass_flow(Water(), 100.0)


def test_species_cp_at_300_K_vs_textbook():
    # Cengel & Boles, Table A-2(b), cp at 300 K in kJ/(kg K): N2 1.039, O2 0.918, CO2 0.846
    for species, cp_ref in (("N2", 1.039), ("O2", 0.918), ("CO2", 0.846)):
        cp = IdealGasMixture({species: 1.0}).cp(300.0) / 1e3
        assert cp == pytest.approx(cp_ref, abs=0.002), species


def test_argon_is_monatomic():
    # cp = 5/2 R (the argon equation of state in CoolProp uses R = 8.31451 J/(mol K),
    # hence the 1e-5 tolerance); h and s then follow in closed form.
    cp = cp0_molar("Ar", 800.0)
    assert cp == pytest.approx(2.5 * fluids.R_UNIVERSAL, rel=1e-5)
    assert species_enthalpy_molar("Ar", 900.0) == pytest.approx(cp * (900.0 - fluids.T_REF), rel=1e-10)
    assert species_entropy_molar("Ar", 900.0) == pytest.approx(cp * math.log(900.0 / fluids.T_REF), rel=1e-10)


@pytest.mark.parametrize("species", ["N2", "O2", "CO2", "H2O", "Ar"])
def test_tabulated_integrals_match_adaptive_quadrature(species):
    t1, t2 = 300.0, 1500.0
    dh_ref, _ = quad(lambda t: cp0_molar(species, t), t1, t2, epsabs=0.0, epsrel=1e-12)
    ds_ref, _ = quad(lambda t: cp0_molar(species, t) / t, t1, t2, epsabs=0.0, epsrel=1e-12)
    dh = species_enthalpy_molar(species, t2) - species_enthalpy_molar(species, t1)
    ds = species_entropy_molar(species, t2) - species_entropy_molar(species, t1)
    assert dh == pytest.approx(dh_ref, rel=1e-9)
    assert ds == pytest.approx(ds_ref, rel=1e-9)


@pytest.mark.parametrize("species,name", [("N2", "Nitrogen"), ("CO2", "CarbonDioxide"), ("O2", "Oxygen")])
def test_enthalpy_matches_coolprop_low_pressure_limit(species, name):
    # Independent check: real-gas enthalpy difference at 1 Pa (ideal-gas limit).
    t1, t2 = 350.0, 1200.0
    ref = PropsSI("HMOLAR", "T", t2, "P", 1.0, name) - PropsSI("HMOLAR", "T", t1, "P", 1.0, name)
    dh = species_enthalpy_molar(species, t2) - species_enthalpy_molar(species, t1)
    assert dh == pytest.approx(ref, rel=1e-6)
    ref_s = PropsSI("SMOLAR", "T", t2, "P", 1.0, name) - PropsSI("SMOLAR", "T", t1, "P", 1.0, name)
    ds = species_entropy_molar(species, t2) - species_entropy_molar(species, t1)
    assert ds == pytest.approx(ref_s, rel=1e-6)


def test_mixture_is_mole_weighted_sum():
    x = {"N2": 0.7, "CO2": 0.1, "H2O": 0.15, "O2": 0.05}
    mix = IdealGasMixture(x)
    m = sum(xi * fluids.molar_mass(sp) for sp, xi in x.items())
    h = sum(xi * species_enthalpy_molar(sp, 700.0) for sp, xi in x.items()) / m
    s = sum(xi * species_entropy_molar(sp, 700.0) for sp, xi in x.items()) / m
    cp = sum(xi * cp0_molar(sp, 700.0) for sp, xi in x.items()) / m
    assert mix.h(700.0) == pytest.approx(h, rel=1e-12)
    assert mix.s(700.0) == pytest.approx(s, rel=1e-12)
    assert mix.cp(700.0) == pytest.approx(cp, rel=1e-8)


def test_cp_is_derivative_of_h_and_T_times_ds():
    mix = flue_gas("methane", 0.15)
    t, dt = 650.0, 0.5
    dh = (mix.h(t + dt) - mix.h(t - dt)) / (2 * dt)
    ds = (mix.s(t + dt) - mix.s(t - dt)) / (2 * dt)
    assert dh == pytest.approx(mix.cp(t), rel=1e-6)
    assert t * ds == pytest.approx(mix.cp(t), rel=1e-6)


def test_vectorised_evaluation():
    mix = air()
    temps = np.array([300.0, 450.0, 900.0])
    assert mix.h(temps).shape == (3,)
    assert mix.h(temps)[1] == pytest.approx(mix.h(450.0))
    assert isinstance(mix.h(450.0), float)
    w = Water()
    assert w.h(np.array([300.0, 350.0]))[1] == pytest.approx(w.h(350.0))


def test_mixture_input_handling():
    a = IdealGasMixture({"n2": 0.79, "Oxygen": 0.21})
    assert set(a.mole_fractions) == {"N2", "O2"}
    # 0.5 % closure error of a gas analysis is normalised
    b = IdealGasMixture({"N2": 0.72, "CO2": 0.09, "H2O": 0.165, "O2": 0.02})
    assert sum(b.mole_fractions.values()) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        IdealGasMixture({"N2": 79.0, "O2": 21.0})  # percentages
    with pytest.raises(ValueError):
        IdealGasMixture({"N2": 0.9, "CH4": 0.1})
    with pytest.raises(ValueError):
        IdealGasMixture({"N2": 1.1, "O2": -0.1})
    with pytest.raises(ValueError):
        a.h(150.0)
    with pytest.raises(ValueError):
        a.h(2100.0)


def test_mass_fraction_round_trip():
    mix = flue_gas("propane", 0.25)
    again = IdealGasMixture.from_mass_fractions(mix.mass_fractions)
    for sp, x in mix.mole_fractions.items():
        assert again.mole_fractions[sp] == pytest.approx(x, rel=1e-12)


def test_flue_gas_water_dew_point():
    # Stoichiometric methane flue gas: p_H2O = 0.1901 * 101.325 kPa = 19.26 kPa.
    # Steam tables: T_sat(19.26 kPa) is about 59 degC (p_sat(60 degC) = 19.95 kPa).
    t_dew = flue_gas("methane", 0.0).water_dew_point()
    assert t_dew - 273.15 == pytest.approx(59.2, abs=0.3)
    # More excess air dilutes the water vapour and lowers the dew point.
    assert flue_gas("methane", 0.5).water_dew_point() < t_dew
    assert IdealGasMixture({"N2": 0.79, "O2": 0.21}).water_dew_point() is None


def test_liquid_water_enthalpy_vs_steam_table():
    # Cengel & Boles, Table A-4: h_f(40 degC) = 167.53, h_f(80 degC) = 335.02 kJ/kg.
    w = Water(101325.0)
    dh = (w.h(353.15) - w.h(313.15)) / 1e3
    assert dh == pytest.approx(335.02 - 167.53, rel=0.002)
    assert w.cp(323.15) / 1e3 == pytest.approx(4.18, abs=0.01)
    assert w.t_sat - 273.15 == pytest.approx(99.97, abs=0.02)


def test_liquid_water_guard_and_steam():
    w = Water(101325.0)
    with pytest.raises(ValueError):
        w.h(393.15)  # 120 degC "liquid" at 1 atm
    assert Water(300e3).h(393.15) > 0.0  # fine at 3 bar
    # Cengel & Boles, Table A-6: superheated steam at 0.1 MPa, 150 degC: h = 2776.6, s = 7.6148;
    # Table A-4: saturated liquid at 50 degC: h_f = 209.34, s_f = 0.7038.
    st = steam(100e3)
    assert (st.h(423.15) - st.h(323.15)) / 1e3 == pytest.approx(2776.6 - 209.34, rel=0.001)
    assert (st.s(423.15) - st.s(323.15)) / 1e3 == pytest.approx(7.6148 - 0.7038, rel=0.001)
    assert st.phase(423.15) == "vapour" and st.phase(323.15) == "liquid"


def test_constant_cp_fluid():
    f = ConstantCpFluid(1000.0)
    assert f.h(500.0) - f.h(300.0) == pytest.approx(200e3)
    assert f.s(500.0) - f.s(300.0) == pytest.approx(1000.0 * math.log(500.0 / 300.0))
    assert f.cp(123.0) == 1000.0
    with pytest.raises(ValueError):
        ConstantCpFluid(0.0)
