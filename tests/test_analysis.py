"""Stream analysis: grades, energy/exergy rates, electric estimate, ranking."""

import math

import pytest

from whrpotential.analysis import (
    DEFAULT_ETA_II_ILLUSTRATIVE,
    DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE,
    WasteHeatStream,
    analyze_inventory,
    analyze_stream,
    temperature_grade,
    totals,
)
from whrpotential.fluids import ConstantCpFluid, air, flue_gas, steam, water

T0 = 298.15


@pytest.mark.parametrize(
    "t_c,grade",
    [
        (-10.0, "low"),
        (100.0, "low"),
        (231.9, "low"),
        (232.0, "medium"),
        (232.1, "medium"),
        (450.0, "medium"),
        (649.0, "medium"),
        (649.1, "high"),
        (1200.0, "high"),
    ],
)
def test_grade_band_edges(t_c, grade):
    # U.S. DOE (2008): low < 232 degC, medium 232-649 degC, high > 649 degC
    assert temperature_grade(t_c) == grade


def test_grade_uses_inlet_temperature():
    s = WasteHeatStream.from_celsius("kiln", flue_gas(), 1.0, 700.0, 200.0)
    assert analyze_stream(s).grade == "high"
    s = WasteHeatStream.from_celsius("boiler", flue_gas(), 1.0, 180.0, 120.0)
    assert analyze_stream(s).grade == "low"


def test_constant_cp_stream_closed_form():
    cp, m, t_in, t_min, t0 = 1000.0, 2.0, 600.0, 400.0, 300.0
    s = WasteHeatStream("test", ConstantCpFluid(cp), m, t_in, t_min, hours_per_year=5000.0)
    r = analyze_stream(s, t0=t0, eta_ii=0.5, grid_emission_factor=0.25)

    q_rec = m * cp * (t_in - t_min) / 1e3  # 400 kW
    q_0 = m * cp * (t_in - t0) / 1e3  # 600 kW
    ex_0 = m * cp * ((t_in - t0) - t0 * math.log(t_in / t0)) / 1e3
    ex_rec = m * cp * ((t_in - t_min) - t0 * math.log(t_in / t_min)) / 1e3
    t_mean = (t_in - t_min) / math.log(t_in / t_min)

    assert r.heat_recoverable_kw == pytest.approx(q_rec)
    assert r.heat_content_kw == pytest.approx(q_0)
    assert r.recovery_fraction == pytest.approx(q_rec / q_0)
    assert r.exergy_content_kw == pytest.approx(ex_0, rel=1e-12)
    assert r.exergy_recoverable_kw == pytest.approx(ex_rec, rel=1e-12)
    assert r.exergy_unrecovered_kw == pytest.approx(ex_0 - ex_rec, rel=1e-10)
    assert r.t_mean == pytest.approx(t_mean, rel=1e-12)
    assert r.carnot_factor_mean == pytest.approx(1.0 - t0 / t_mean, rel=1e-12)
    assert r.carnot_factor_inlet == pytest.approx(0.5)
    assert r.electric_kw == pytest.approx(0.5 * ex_rec, rel=1e-12)
    assert r.first_law_efficiency == pytest.approx(0.5 * (1.0 - t0 / t_mean), rel=1e-12)
    assert r.heat_recoverable_mwh == pytest.approx(q_rec * 5000.0 / 1e3)
    assert r.electric_mwh == pytest.approx(0.5 * ex_rec * 5.0, rel=1e-12)
    assert r.co2_avoided_t == pytest.approx(0.25 * 0.5 * ex_rec * 5.0, rel=1e-12)
    assert r.water_dew_point is None


@pytest.mark.parametrize(
    "fluid,t_in_c,t_min_c",
    [
        (flue_gas("methane", 0.15), 450.0, 150.0),
        (flue_gas("propane", 0.3), 900.0, 180.0),
        (air(), 120.0, 60.0),
        (water(300e3), 90.0, 50.0),
        (steam(101325.0), 140.0, 60.0),
    ],
)
def test_second_law_bounds_and_additivity(fluid, t_in_c, t_min_c):
    r = analyze_stream(WasteHeatStream.from_celsius("s", fluid, 3.0, t_in_c, t_min_c), t0=T0)
    assert 0.0 < r.exergy_recoverable_kw <= r.heat_recoverable_kw * r.carnot_factor_inlet
    assert r.exergy_recoverable_kw == pytest.approx(r.heat_recoverable_kw * r.carnot_factor_mean, rel=1e-10)
    assert r.exergy_content_kw == pytest.approx(
        r.exergy_recoverable_kw + r.exergy_unrecovered_kw, rel=1e-10
    )
    assert r.exergy_recoverable_kw < r.exergy_content_kw < r.heat_content_kw
    assert r.heat_recoverable_kw < r.heat_content_kw
    assert r.t_out < r.t_mean < r.t_in
    assert r.electric_kw == pytest.approx(DEFAULT_ETA_II_ILLUSTRATIVE * r.exergy_recoverable_kw)
    assert r.co2_avoided_t == pytest.approx(
        r.electric_mwh * DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE
    )


def test_rates_scale_linearly_with_mass_flow():
    one = analyze_stream(WasteHeatStream.from_celsius("a", flue_gas(), 1.0, 400.0, 150.0))
    five = analyze_stream(WasteHeatStream.from_celsius("a", flue_gas(), 5.0, 400.0, 150.0))
    assert five.heat_recoverable_kw == pytest.approx(5.0 * one.heat_recoverable_kw)
    assert five.exergy_recoverable_kw == pytest.approx(5.0 * one.exergy_recoverable_kw)
    assert five.carnot_factor_mean == pytest.approx(one.carnot_factor_mean)


def test_stream_at_ambient_has_zero_exergy():
    r = analyze_stream(WasteHeatStream("ambient", air(), 10.0, T0, T0), t0=T0)
    assert r.exergy_content_kw == 0.0
    assert r.exergy_recoverable_kw == 0.0
    assert r.heat_recoverable_kw == 0.0
    assert r.electric_kw == 0.0
    assert r.carnot_factor_mean == 0.0


def test_t_min_below_ambient_is_clamped_to_t0():
    s = WasteHeatStream("cold limit", air(), 1.0, 400.0, 280.0)
    r = analyze_stream(s, t0=T0)
    assert r.t_out == T0
    assert r.heat_recoverable_kw == pytest.approx(r.heat_content_kw)
    assert r.exergy_recoverable_kw == pytest.approx(r.exergy_content_kw)
    assert r.exergy_unrecovered_kw == 0.0
    assert any("ambient" in n for n in r.notes)


def test_t_min_above_inlet_gives_nothing():
    s = WasteHeatStream("too cold", air(), 1.0, 400.0, 450.0)
    r = analyze_stream(s, t0=T0)
    assert r.heat_recoverable_kw == 0.0
    assert r.exergy_recoverable_kw == 0.0
    assert r.exergy_unrecovered_kw == pytest.approx(r.exergy_content_kw)
    assert r.first_law_efficiency == 0.0


def test_dew_point_note_for_wet_flue_gas():
    s = WasteHeatStream.from_celsius("condensing", flue_gas("methane", 0.1), 1.0, 150.0, 40.0)
    r = analyze_stream(s)
    assert r.water_dew_point is not None
    assert any("dew point" in n for n in r.notes)
    s = WasteHeatStream.from_celsius("dry", flue_gas("methane", 0.1), 1.0, 150.0, 90.0)
    assert not any("dew point" in n for n in analyze_stream(s).notes)


def test_condensing_steam_note_and_latent_heat():
    r = analyze_stream(WasteHeatStream.from_celsius("vent", steam(), 1.0, 120.0, 60.0))
    assert any("latent" in n for n in r.notes)
    # latent heat of water at 1 atm is about 2257 kJ/kg
    assert r.heat_recoverable_kw > 2257.0


def test_stream_eta_overrides_global():
    s = WasteHeatStream.from_celsius("a", air(), 1.0, 300.0, 100.0, eta_ii=0.25)
    r = analyze_stream(s, eta_ii=0.5)
    assert r.eta_ii == 0.25
    assert r.electric_kw == pytest.approx(0.25 * r.exergy_recoverable_kw)


def test_invalid_inputs():
    good = WasteHeatStream("ok", air(), 1.0, 400.0, 350.0)
    with pytest.raises(ValueError):
        analyze_stream(WasteHeatStream("cold", air(), 1.0, 280.0, 270.0), t0=T0)
    with pytest.raises(ValueError):
        analyze_stream(good, eta_ii=1.2)
    with pytest.raises(ValueError):
        analyze_stream(good, grid_emission_factor=-0.1)
    with pytest.raises(ValueError):
        analyze_stream(good, t0=0.0)
    with pytest.raises(ValueError):
        WasteHeatStream("neg", air(), -1.0, 400.0, 350.0)
    with pytest.raises(ValueError):
        WasteHeatStream("hours", air(), 1.0, 400.0, 350.0, hours_per_year=9000.0)
    with pytest.raises(ValueError):
        WasteHeatStream("eta", air(), 1.0, 400.0, 350.0, eta_ii=1.5)
    with pytest.raises(ValueError):
        # liquid water above its boiling point at 1 atm: pressure is missing
        analyze_stream(WasteHeatStream.from_celsius("hot water", water(), 1.0, 130.0, 80.0))


def _inventory():
    return [
        WasteHeatStream.from_celsius("small hot", flue_gas(), 0.5, 800.0, 200.0, 8000.0),
        WasteHeatStream.from_celsius("large warm", water(), 50.0, 80.0, 40.0, 8000.0),
        WasteHeatStream.from_celsius("medium", flue_gas(), 5.0, 350.0, 150.0, 4000.0),
    ]


def test_ranking_and_totals():
    by_electric = analyze_inventory(_inventory(), sort_by="electric")
    assert [r.rank for r in by_electric] == [1, 2, 3]
    assert all(a.electric_mwh >= b.electric_mwh for a, b in zip(by_electric, by_electric[1:]))

    by_heat = analyze_inventory(_inventory(), sort_by="heat")
    assert by_heat[0].name == "large warm"  # most heat, but low exergy
    assert all(a.heat_recoverable_kw >= b.heat_recoverable_kw for a, b in zip(by_heat, by_heat[1:]))

    by_exergy = analyze_inventory(_inventory(), sort_by="exergy")
    assert all(
        a.exergy_recoverable_kw >= b.exergy_recoverable_kw for a, b in zip(by_exergy, by_exergy[1:])
    )

    tot = totals(by_electric)
    assert tot["electric_mwh"] == pytest.approx(sum(r.electric_mwh for r in by_heat))
    assert tot["heat_recoverable_kw"] == pytest.approx(sum(r.heat_recoverable_kw for r in by_heat))

    with pytest.raises(ValueError):
        analyze_inventory(_inventory(), sort_by="money")


def test_higher_ambient_temperature_reduces_exergy():
    s = WasteHeatStream.from_celsius("a", flue_gas(), 1.0, 300.0, 120.0)
    cold = analyze_stream(s, t0=278.15)
    warm = analyze_stream(s, t0=308.15)
    assert cold.heat_recoverable_kw == pytest.approx(warm.heat_recoverable_kw)
    assert cold.exergy_recoverable_kw > warm.exergy_recoverable_kw
