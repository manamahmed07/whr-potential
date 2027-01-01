# whr-potential

Screening of industrial waste-heat streams: recoverable heat, exergy, an
electric-output estimate and a ranking, computed stream by stream from a plant
inventory.

## What it is for

Before selecting heat-to-power equipment (ORC, Kalina, steam bottoming cycle)
an energy engineer has to decide which waste-heat streams of a site are worth
a closer look. Heat rate alone is a poor guide: 1 MW of 75 degC cooling water
and 1 MW of 450 degC furnace exhaust are very different resources. This
package takes an inventory of streams (fluid or gas composition, mass flow,
available temperature, minimum allowable outlet temperature, operating hours)
and reports for each stream

- the heat recoverable down to the allowable outlet temperature and the heat
  content relative to ambient,
- the thermal exergy (maximum work) in total and over the recoverable interval,
- the thermodynamic mean temperature and the Carnot factor,
- the temperature grade (low / medium / high) after U.S. DOE (2008),
- an electric-output estimate from a user-supplied second-law efficiency,
  annual MWh and avoided CO2,

and ranks the streams. It is intended for plant energy engineers, auditors and
students doing first-pass screening. It is not a cycle design tool.

## Install

Python 3.10 or newer; depends on `numpy`, `scipy` and `CoolProp`.

```
git clone https://github.com/manamahmed07/whr-potential.git
cd whr-potential
pip install -e .            # add [dev] for pytest, [plot] for matplotlib
```

## Quick start

### Command line

```
whr-potential examples/plant_inventory.csv --t0 25 --eta-ii 0.4
```

(`python -m whrpotential ...` is equivalent.) Output for the hypothetical
inventory shipped in `examples/`:

```
Waste-heat screening of examples/plant_inventory.csv
T0 = 25 degC, eta_II = 0.4, grid emission factor = 0.4 kg CO2/kWh, ranked by electric

 #  Stream                                      Grade     T_in   T_out     Q_rec    Ex_rec  Carnot     P_el      E_el      CO2
                                                          degC    degC        kW        kW       -       kW     MWh/a      t/a
--  ------------------------------------------  ------  ------  ------  --------  --------  ------  -------  --------  -------
 1  Rotary kiln exhaust                         medium     340     170      2561      1105   0.431      442      3447     1379
 2  Reheat furnace exhaust (after recuperator)  medium     430     160      2047       955   0.466      382      2864     1146
 3  Heat-treatment furnace exhaust              high       720     180      1185       676   0.571      270      1758      703
 4  Steam boiler flue gas                       low        185      70       541       136   0.251       54       435      174
 5  Compressor cooling water                    low         78      45      1243       135   0.108       54       323      129
 6  Dryer exhaust air                           low        115      60       278        48   0.172       19       114       46
--  ------------------------------------------  ------  ------  ------  --------  --------  ------  -------  --------  -------
    Total                                                                   7855      3054             1222      8942     3577

Notes:
  [1] Rotary kiln exhaust: dust-laden gas
```

The compressor cooling water carries more recoverable heat than the
heat-treatment furnace exhaust (1243 kW against 1185 kW) but one fifth of the
exergy, which is the point of the exercise.

Options:

| Option | Meaning | Default |
|---|---|---|
| `--t0 DEGC` | ambient (dead-state) temperature | 25 |
| `--eta-ii ETA` | second-law efficiency of the heat-to-power conversion | 0.40 (illustrative assumption) |
| `--grid-ef KG_PER_KWH` | grid emission factor, kg CO2/kWh | 0.40 (illustrative assumption) |
| `--sort {electric,exergy,heat}` | ranking criterion | `electric` (annual MWh) |
| `--report FILE.md` | also write a Markdown report | off |

The two defaults marked "illustrative assumption" are placeholders so that the
tool runs without extra input. They are not measured values, not data for any
product, grid or year, and should be replaced by figures appropriate to the
case. In the code they are named `DEFAULT_ETA_II_ILLUSTRATIVE` and
`DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE`.

### Python

```python
from whrpotential import WasteHeatStream, analyze_stream, flue_gas

gas = flue_gas("methane", excess_air=0.15)          # ideal-gas mixture from stoichiometry
stream = WasteHeatStream.from_celsius(
    name="Furnace exhaust", fluid=gas, mass_flow=6.5,   # kg/s
    t_in_c=430.0, t_min_c=160.0, hours_per_year=7500.0,
)
r = analyze_stream(stream, t0=298.15, eta_ii=0.40, grid_emission_factor=0.40)

print(f"grade                 {r.grade}")
print(f"heat recoverable      {r.heat_recoverable_kw:8.1f} kW")
print(f"heat content to T0    {r.heat_content_kw:8.1f} kW")
print(f"exergy recoverable    {r.exergy_recoverable_kw:8.1f} kW")
print(f"exergy content to T0  {r.exergy_content_kw:8.1f} kW")
print(f"mean temperature      {r.t_mean_c:8.1f} degC")
print(f"Carnot factor (mean)  {r.carnot_factor_mean:8.3f}")
print(f"electric estimate     {r.electric_kw:8.1f} kW")
print(f"annual electricity    {r.electric_mwh:8.1f} MWh/a")
print(f"avoided CO2           {r.co2_avoided_t:8.1f} t/a")
```

```
grade                 medium
heat recoverable        2046.6 kW
heat content to T0      3023.4 kW
exergy recoverable       954.7 kW
exergy content to T0    1126.4 kW
mean temperature         285.7 degC
Carnot factor (mean)     0.466
electric estimate        381.9 kW
annual electricity      2864.0 MWh/a
avoided CO2             1145.6 t/a
```

`examples/screen_inventory.py` runs the whole inventory and writes a Markdown
report and a bar chart to `examples/output/`. `examples/flue_gas_exergy.py`
shows the combustion helpers (excess air from a dry O2 reading, composition,
water dew point) and tabulates heat and exergy per kg of flue gas against
inlet and outlet temperature. `examples/real_case.py` compares the package
with the U.S. DOE (2008) waste heat tables (see "Test against real data").

## Inventory file

CSV with a header row; lines starting with `#` are comments. JSON is either a
list of objects with the same keys or an object with a `"streams"` list.
See `examples/plant_inventory.csv` and `examples/plant_inventory.json`; both
contain hypothetical values.

| Column | Required | Meaning |
|---|---|---|
| `name` | yes | stream label |
| `fluid` | yes | `air`, `water`, `steam`, `flue_gas[:FUEL]`, `mixture`, `constant_cp` |
| `mass_flow_kg_s` | one of these two | mass flow, kg/s |
| `flow_nm3_h` | | gas flow, Nm3/h at 0 degC and 101.325 kPa (gas streams only) |
| `t_in_c` | yes | temperature at which the stream is available, degC |
| `t_min_c` | yes | minimum allowable outlet temperature, degC (acid dew-point limit, process limit) |
| `hours_per_year` | no | operating hours, default 8000 |
| `excess_air` | no | for `flue_gas`: excess-air fraction, default 0.15 |
| `composition` | for `mixture` | mole fractions, e.g. `N2=0.62;CO2=0.22;H2O=0.08;O2=0.08` |
| `pressure_kpa` | no | for `water` / `steam`: stream pressure, default 101.325 |
| `cp_kj_kg_k` | for `constant_cp` | constant heat capacity, kJ/(kg K) |
| `eta_ii` | no | stream-specific second-law efficiency, overrides `--eta-ii` |
| `notes` | no | free text, carried into the report |

`flue_gas:methane`, `flue_gas:C3H8` and so on select the fuel `CxHy`; plain
`flue_gas` means methane. `water` is liquid only and raises an error above the
saturation temperature at the given pressure (this catches a pressurised
hot-water stream entered without its pressure); `steam` accepts vapour and
includes the latent heat if the stream is cooled through saturation.

## Method

All properties are evaluated along the isobar of the stream. SI units
internally (K, kg/s, J/kg); rates are reported in kW.

### Gas mixtures

Gas streams are ideal-gas mixtures of N2, O2, CO2, H2O and Ar. The ideal-gas
molar heat capacity `cp0_i(T)` of each species is taken from CoolProp
(`CP0MOLAR`) and integrated numerically:

```
h_i(T) - h_i(T_ref) = integral from T_ref to T of cp0_i(T') dT'            [J/mol]
s_i(T) - s_i(T_ref) = integral from T_ref to T of cp0_i(T') / T' dT'       [J/(mol K)]

h(T) = (1/M) sum_i x_i h_i(T),   s(T) = (1/M) sum_i x_i s_i(T),   M = sum_i x_i M_i
```

`cp0_i` is tabulated once per species every 1 K from 200 K to 2000 K; the
integrals are the exact antiderivatives of cubic splines through `cp0_i` and
`cp0_i / T`. At constant pressure and composition the pressure and mixing
terms of the entropy cancel in every difference and are omitted.

Presets: `air()` (N2 0.78084, O2 0.20946, Ar 0.00934, CO2 0.00036 by mole),
`flue_gas(fuel, excess_air)`, `water(pressure)`, `steam(pressure)`.
Liquid water and steam use CoolProp real-fluid properties (IAPWS-95).
`ConstantCpFluid(cp)` has `h = cp (T - T_ref)` and `s = cp ln(T / T_ref)`.

### Combustion stoichiometry

Complete combustion of `CxHy` in dry air taken as `O2 + 3.76 N2`, with
excess-air fraction `e` and `a = x + y/4`:

```
CxHy + (1 + e) a (O2 + 3.76 N2)  ->  x CO2 + (y/2) H2O + e a O2 + 3.76 (1 + e) a N2
```

`excess_air_from_o2` inverts this for a measured O2 mole fraction `o`
(dry basis): `e = o (x + 3.76 a) / (a (1 - 4.76 o))`.

### Stream quantities

With mass flow `m`, inlet temperature `T_in`, ambient temperature `T0` and
effective outlet temperature `T_out = max(T_min, T0)`:

```
Q_rec  = m [h(T_in) - h(T_out)]                                    heat recoverable
Q_0    = m [h(T_in) - h(T0)]                                       heat content relative to ambient
Ex_0   = m {[h(T_in) - h(T0)]    - T0 [s(T_in) - s(T0)]}           flow exergy (thermal part)
Ex_rec = m {[h(T_in) - h(T_out)] - T0 [s(T_in) - s(T_out)]}        exergy recoverable
T_m    = [h(T_in) - h(T_out)] / [s(T_in) - s(T_out)]               thermodynamic mean temperature
Carnot factor = 1 - T0 / T_m,   so that   Ex_rec = Q_rec (1 - T0 / T_m)
P_el   = eta_II * Ex_rec                                           electric output estimate
E_el   = P_el * hours_per_year
CO2 avoided = E_el * grid emission factor
```

`eta_II` is the second-law (exergetic) efficiency of the conversion
technology: net electric power divided by the exergy taken from the heat
source. It lumps together everything the screening does not model (heat
exchanger temperature differences, cycle irreversibilities, parasitic loads).
The implied first-law efficiency `P_el / Q_rec = eta_II (1 - T0 / T_m)` is
reported so that the assumption can be compared with vendor figures.

### Temperature grade

From the inlet temperature, after U.S. DOE (2008): low below 232 degC
(450 degF), medium 232 to 649 degC (450 to 1200 degF), high above 649 degC
(1200 degF). The edges 232 degC and 649 degC themselves are classified as
medium.

### Water dew point

For gas mixtures containing H2O the water dew point at 101.325 kPa is
computed as the saturation temperature at the partial pressure
`x_H2O * p`. If the outlet temperature is below it, the result carries a note;
the condensation itself is not modelled (see Limitations).

## Validation

`python -m pytest -q` runs 207 tests in a few seconds (14 of them are the
comparison with published data described in the next section). The comparisons against
external benchmarks are listed below; "computed" values are from this package
with CoolProp 8.2.0.

| Test (file) | Benchmark | Benchmark value | Computed | Deviation |
|---|---|---|---|---|
| `test_air_enthalpy_rise_300_to_600_K_vs_table_A17` (`test_fluids.py`) | Cengel and Boles, Table A-17, h(600 K) - h(300 K) = 607.02 - 300.19 | 306.83 kJ/kg | 306.94 kJ/kg | +0.03 % |
| `test_air_enthalpy_rise_300_to_1000_K_vs_table_A17` | Table A-17, 1046.04 - 300.19 | 745.85 kJ/kg | 746.04 kJ/kg | +0.03 % |
| `test_air_entropy_function_vs_table_A17` | Table A-17, s0(600 K) - s0(300 K) = 2.40902 - 1.70203 | 0.70699 kJ/(kg K) | 0.70736 kJ/(kg K) | +0.05 % |
| same, 1000 K | Table A-17, 2.96770 - 1.70203 | 1.26567 kJ/(kg K) | 1.26614 kJ/(kg K) | +0.04 % |
| `test_air_exergy_against_table_A17` (`test_exergy.py`) | From the two rows above with T0 = 300 K | 94.73 kJ/kg | 94.73 kJ/kg | < 0.01 % |
| `test_species_cp_at_300_K_vs_textbook` | Cengel and Boles, Table A-2, cp at 300 K: N2 1.039, O2 0.918, CO2 0.846 kJ/(kg K) | as listed | 1.0397, 0.9183, 0.8458 | < 0.1 % |
| `test_tabulated_integrals_match_adaptive_quadrature` | `scipy.integrate.quad` of direct CoolProp `cp0` calls, 300 to 1500 K, all five species | - | - | < 1e-12 relative observed (1e-9 asserted) |
| `test_enthalpy_matches_coolprop_low_pressure_limit` | CoolProp real-gas h and s differences at 1 Pa, 350 to 1200 K (N2, O2, CO2) | - | - | < 1e-8 relative observed (1e-6 asserted) |
| `test_stoichiometric_methane_wet_mole_fractions` (`test_combustion.py`) | 1 CO2 : 2 H2O : 7.52 N2 | 0.0950 / 0.1901 / 0.7148 | 0.09506 / 0.19011 / 0.71483 | exact ratios |
| `test_methane_20_percent_excess_air` | Hand balance | O2 0.4 mol, N2 9.024 mol per mol CH4 | 0.4, 9.024 | exact |
| `test_propane_stoichiometric`, `test_atom_balance` | C3H8 + 5 O2 -> 3 CO2 + 4 H2O, 18.8 N2; C, H, O, N balances for several fuels | - | - | exact |
| `test_flue_gas_water_dew_point` | Saturation temperature of water at 0.1901 x 101.325 kPa = 19.26 kPa (steam tables: about 59 degC) | 59.2 degC | 59.25 degC | - |
| `test_liquid_water_enthalpy_vs_steam_table` | Cengel and Boles, Table A-4, hf(80 degC) - hf(40 degC) = 335.02 - 167.53 | 167.49 kJ/kg | 167.44 kJ/kg | -0.03 % |
| `test_liquid_water_guard_and_steam` | Tables A-6 and A-4: steam 0.1 MPa, 150 degC (h 2776.6, s 7.6148) to liquid 50 degC (hf 209.34, sf 0.7038) | 2567.26 kJ/kg, 6.9110 kJ/(kg K) | 2567.19, 6.9110 | < 0.01 % |
| `test_constant_cp_closed_form` (`test_exergy.py`) | ex = cp [(T - T0) - T0 ln(T / T0)], 24 combinations of cp, T, T0 | - | - | < 1e-12 relative |
| `test_constant_cp_stream_closed_form` (`test_analysis.py`) | Closed-form Q, Ex, log-mean T_m, P_el, MWh, CO2 for a constant-cp stream | - | - | < 1e-10 relative |

Property tests (no external reference): exergy is zero at `T0` and positive
elsewhere; `Ex(T_in -> T0) = Ex(T_in -> T_min) + Ex(T_min -> T0)` to 1e-10;
`Q_rec (1 - T0/T_out) <= Ex_rec <= Q_rec (1 - T0/T_in)`; the grade
classification at 231.9, 232.0, 649.0 and 649.1 degC; CSV and JSON inputs give
identical results.

The liquid-water comparison uses saturated-liquid table values against
compressed liquid at 101.325 kPa, which accounts for part of the 0.03 %
difference. The package has not been validated against plant measurements;
the next section compares it with published estimates.

## Test against real data

`examples/real_case.py` and `tests/test_real_data.py` compare the package with
published figures. They run offline from the files in `data/`; every value
there was transcribed on 2026-12-31 from the sources listed in
`data/SOURCES.md`, with table and page numbers.

Source of the data: BCS, Incorporated, *Waste Heat Recovery: Technology and
Opportunities in U.S. Industry*, U.S. DOE Industrial Technologies Program,
March 2008. Its Table 20 lists 29 industrial exhaust streams (glass, cement,
iron and steel, aluminum, metal casting, boilers, ethylene furnaces) with an
assumed exhaust temperature, the unrecovered heat relative to 77 degF (25 degC)
and to 300 degF (149 degC), a Carnot efficiency and a "work potential".
Heating values come from the NIST Chemistry WebBook.

Basis of the report, as stated in it: ambient temperature `T0` = 77 degF;
Carnot efficiency `eta = 1 - T0/TH` at the exhaust temperature `TH`; work
potential `WP = eta * E` with `E` the heat relative to 77 degF; fired
equipment with complete combustion and 10 % excess air; ideal-gas enthalpies
except for water vapour, which is taken from steam tables at its partial
pressure; losses expressed relative to the higher heating value of the fuel.
The report's figures are national estimates calculated from assumed
temperatures and fuel use. They are not plant measurements, so this section
compares one calculation with another.

No input was adjusted to improve agreement. The inputs are the printed
temperatures and heat losses, the report's fuel composition and excess air,
and the NIST heating values.

### 1. Carnot efficiency and work potential (Table 20)

Computed with `carnot_factor(TH, T0)` from the printed degF temperature and
multiplied by the printed heat loss, i.e. with the report's own definition.

| Source (Table 20 row) | T, degF | E at 77 degF ref, TBtu/yr | Carnot reported, % | Carnot computed, % | WP reported, TBtu/yr | WP computed, TBtu/yr | WP difference, % |
|---|---:|---:|---:|---:|---:|---:|---:|
| Aluminum Primary: Hall Heroult Cells | 1292 | 2.6 | 69 | 69.4 | 1.8 | 1.80 | +0.2 |
| Aluminum Secondary: no Recovery | 2100 | 6.1 | 79 | 79.0 | 4.8 | 4.82 | +0.4 |
| Aluminum Secondary: with Recovery | 1000 | 0.8 | 63 | 63.2 | 0.5 | 0.51 | +1.2 |
| Iron/Steel Making: Coke Oven Gas | 1800 | 15.8 | 76 | 76.3 | 12.1 | 12.05 | -0.4 |
| Iron/Steel Making: Coke Oven Waste Gas | 392 | 11.2 | 37 | 37.0 | 4.1 | 4.14 | +1.0 |
| Iron/Steel Making: Blast Furnace Gas | 200 | 5.3 | 19 | 18.6 | 1.0 | 0.99 | -1.2 |
| Iron/Steel Making: Blast Stove Exhaust no Recovery | 482 | 10.6 | 43 | 43.0 | 4.6 | 4.56 | -0.9 |
| Iron/Steel Making: Blast Stove Exhaust with Recovery | 266 | 3.2 | 26 | 26.0 | 0.8 | 0.83 | +4.2 |
| Iron/Steel Making: Basic Oxygen Furnace | 3100 | 27.1 | 85 | 84.9 | 23.0 | 23.01 | +0.1 |
| Iron/Steel Making: Electric Arc Furnace no Recovery | 2200 | 5.8 | 80 | 79.8 | 4.6 | 4.63 | +0.6 |
| Iron/Steel Making: Electric Arc Furnace with Recovery | 400 | 0.2 | 38 | 37.6 | 0.1 | 0.08 | -24.9 |
| Glass Melting: Regenerative | 800 | 15.1 | 57 | 57.4 | 8.7 | 8.67 | -0.4 |
| Glass Melting: Recuperative | 1800 | 7.6 | 76 | 76.3 | 5.8 | 5.80 | -0.1 |
| Glass Melting: OxyFuel | 2600 | 4.2 | 82 | 82.5 | 3.4 | 3.46 | +1.9 |
| Glass Melting: Electric Boost | 800 | 8.6 | 57 | 57.4 | 4.9 | 4.94 | +0.7 |
| Glass Melting: Direct Melter | 2400 | 7.5 | 81 | 81.2 | 6.1 | 6.09 | -0.1 |
| Cement: Wet kiln | 640 | 18.8 | 51 | 51.2 | 9.6 | 9.63 | +0.3 |
| Cement: Dry kiln | 840 | 20.6 | 59 | 58.7 | 12.1 | 12.09 | -0.1 |
| Cement: Preheater (only) | 640 | 13.9 | 51 | 51.2 | 7.1 | 7.12 | +0.2 |
| Cement: Precalciner | 640 | 29.7 | 51 | 51.2 | 15.2 | 15.21 | +0.0 |
| Metal Casting: Aluminum Reverb Furnace | 2100 | 12.5 | 79 | 79.0 | 9.9 | 9.88 | -0.2 |
| Metal Casting: Aluminum Stack Melter | 250 | 0.2 | 24 | 24.4 | 0.0 | 0.05 | n/a |
| Metal Casting: Iron Cupola no Recovery | 1650 | 19.3 | 75 | 74.6 | 14.4 | 14.39 | -0.1 |
| Metal Casting: Iron Cupola with Recovery | 400 | 0.8 | 38 | 37.6 | 0.3 | 0.30 | +0.2 |
| Boilers: Conventional Fuels no Recovery | 500 | 173.8 | 44 | 44.1 | 76.6 | 76.61 | +0.0 |
| Boilers: Conventional Fuels with Recovery | 300 | 394.3 | 30 | 29.4 | 116.5 | 115.75 | -0.6 |
| Boilers: Byproduct Fuels no Recovery | 500 | 173.8 | 44 | 44.1 | 76.6 | 76.61 | +0.0 |
| Boilers: Byproduct Fuels with Recovery | 350 | 427.8 | 34 | 33.7 | 144.4 | 144.24 | -0.1 |
| Ethylene Furnace | 300 | 60.5 | 29 | 29.4 | 17.8 | 17.76 | -0.2 |
| Sum of the 29 rows | | 1477.7 | | | 586.8 | 586.00 | -0.1 |

- 28 of the 29 computed Carnot efficiencies round to the printed whole
  percent. The exception is "Boilers: Conventional Fuels with Recovery",
  printed as 300 degF / 150 degC with 30 %: 300 degF gives 29.4 %, the printed
  150 degC (302 degF) gives 29.5 %. The same row has the largest absolute
  difference in work potential (-0.75 TBtu/yr); with 150 degC it is 116.5.
- 27 rows are within 0.1 TBtu/yr of the printed work potential. The large
  percentage differences (-24.9 %, +4.2 %) are on rows printed with one
  significant digit (0.1 and 0.8 TBtu/yr) and are within the rounding of the
  printed inputs.
- The printed rows sum to 586.8 TBtu/yr. The printed total is 589 because the
  iron and steel subtotal is printed as 52.3 while its rows sum to 50.3.
- Blast furnace gas is printed as 200 degF next to 430 degC. Only 200 degF
  reproduces the printed 19 %, so the degF column was used throughout.

This comparison uses the report's definition of work potential. It checks the
temperature conversion, `carnot_factor` and the bookkeeping, not the property
models.

### 2. Totals by temperature group (Table 21)

Each Table 20 row was classified with `temperature_grade` (low below 232 degC,
medium 232 to 649 degC, high above 649 degC) and the rows were summed. All
values in TBtu/yr.

| Group | E (77 degF ref) reported | computed | E (300 degF ref) reported | computed | WP reported | WP computed | WP difference, % |
|---|---:|---:|---:|---:|---:|---:|---:|
| low | 903 | 903.5 | 37 | 37.3 | 287 | 284.1 | -1.0 |
| medium | 466 | 465.7 | 130 | 129.8 | 216 | 215.9 | -0.0 |
| high | 108 | 108.5 | 89 | 89.4 | 86 | 85.9 | -0.1 |

The classification puts 9, 10 and 10 rows in the three groups and reproduces
the report's heat totals to within its rounding. The low-temperature work
potential is 1.0 % below the printed 287; the printed Table 20 rows of that
group themselves sum to 285.0.

### 3. Exhaust composition of the report's natural gas (Table A1.2)

The report's natural gas (Table A1.1: 93.27 % CH4, 3.79 % C2H6, 0.57 % C3H8,
0.29 % C4H10, 1.19 % N2, 0.79 % CO2 by volume) was passed to `flue_gas_moles`
as the equivalent hydrocarbon C1.0372H4.0328 and the inert N2 and CO2 were
added to the products.

| Species | Reported, vol % | Computed, 0 % excess air | Computed, 10 % excess air |
|---|---:|---:|---:|
| CO2 | 9.7 | 9.71 | 8.90 |
| H2O | 18.7 | 18.73 | 17.18 |
| N2 | 71.6 | 71.56 | 72.17 |
| O2 | not listed | 0.00 | 1.74 |

The printed composition agrees with the helper to 0.05 percentage points for
stoichiometric combustion. It does not agree with the 10 % excess air named
in the table caption and in the report's equation A6, and it lists no O2.
Which of the two the report used for its enthalpy calculations cannot be
determined from the document.

### 4. Exhaust loss as a fraction of fuel input (Appendix A.2)

This is the only comparison that exercises the property models. For each
furnace the exhaust of 1 MW of fuel (higher heating value, 52.95 MJ/kg for the
report's natural gas from the NIST values) was built from the report's stated
assumptions (10 % excess air) and evaluated with `analyze_stream`, `T0` =
77 degF and a minimum outlet temperature of 300 degF. Values are percent of
fuel input; the report prints whole percents.

| Furnace (exhaust temperature) | 300 degF ref: reported | computed | difference, % of reported | 77 degF ref: reported | computed, gas model (no condensation) | difference, % | computed, dry gas + condensing steam | difference, % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Glass regenerative / electric boost (800 degF) | 12 | 11.6 | -3 | 29 | 16.6 | -43 | 26.3 | -9 |
| Glass recuperative melter (1800 degF) | 40 | 37.3 | -7 | 56 | 42.2 | -25 | 52.0 | -7 |
| Glass direct melter (2400 degF) | 57 | 53.9 | -5 | 74 | 58.9 | -20 | 68.6 | -7 |
| Glass oxy-fuel (2600 degF) | 23 | 20.8 | -10 | 36 | 22.3 | -38 | 32.1 | -11 |
| Secondary aluminum no heat recovery (2100 degF) | 45 | 45.5 | +1 | 66 | 50.5 | -24 | 60.2 | -9 |
| Secondary aluminum with recovery (1000 degF) | 16 | 16.5 | +3 | 34 | 21.4 | -37 | 31.2 | -8 |
| Industrial boilers no heat recovery (500 degF) | 4 | 4.5 | +14 | 21 | 9.5 | -55 | 19.2 | -8 |
| Industrial boilers conventional fuels with recovery (300 degF) | 0 | 0.0 | n/a | 16 | 4.9 | -69 | 14.7 | -8 |

"Gas model" is the package's normal treatment: one wet ideal-gas stream.
"Dry gas + condensing steam" follows the report's stated method for water
using two streams of the package: the dry flue gas as an ideal-gas mixture and
the water vapour as a `steam` stream at its partial pressure, so that cooling
to 77 degF condenses it and the latent heat is counted.

Findings and discrepancies:

- Heat above 300 degF, where no condensation is involved and the comparison
  is like for like: the computed values are between 3.1 percentage points
  below and 0.6 points above the printed whole percents. The aluminum and
  boiler rows agree within the rounding of the printed values (the +14 % on
  the boiler row is 4.5 against a printed 4). The four glass rows are 0.4 to
  3.1 points low (3 to 10 % of the reported value). The report states natural
  gas for the glass rows only; for the aluminum and boiler rows the fuel is
  not stated and natural gas was assumed here. The oxy-fuel row additionally
  assumes pure oxygen with 10 % excess, which the report does not print.
- The cause of the glass-row difference was not identified. The report does
  not print the heating value, the exhaust mass per unit of fuel or the
  enthalpies it used. With 0 % excess air, which is what the printed exhaust
  composition corresponds to (comparison 3), the computed 300 degF values are
  lower still (10.7, 34.4, 49.8 and 19.8 for the four glass rows), so that
  choice does not explain it.
- Heat relative to 77 degF: the package's gas model gives values 20 to 69 %
  below the report. This is the documented limitation that water vapour never
  condenses in the gas model, whereas the report's 77 degF figures include the
  latent heat. For a natural-gas exhaust the latent heat is about 10 % of the
  fuel input, which dominates at low exhaust temperatures.
- With the condensing two-stream model the computed values are 7 to 11 %
  (1.3 to 5.8 percentage points) below the report at the 77 degF reference.
  The remaining difference is consistently in one direction and was not
  resolved; candidate causes that cannot be checked from the report are its
  heating value, its exhaust composition and the reference state of its
  steam-table enthalpies.
- Above 300 degF the wet ideal-gas stream and the dry-gas plus IAPWS-95 steam
  pair agree to better than 0.05 percentage points of fuel input in all eight
  cases, which confirms that treating water vapour as an ideal gas is
  adequate above the dew point.

### Work potential and exergy are different quantities

The report's work potential multiplies all the heat relative to 77 degF by the
Carnot factor at the exhaust temperature. A gas stream gives up its heat over
the whole range from the exhaust temperature down to ambient, so the maximum
work is the exergy, which is smaller. For the eight cases above, per unit of
fuel input and with the condensing two-stream model for both quantities:

| Furnace (exhaust temperature) | Carnot factor at exhaust temperature | Work potential, report definition, % of HHV | Exergy, % of HHV | Exergy / work potential |
|---|---:|---:|---:|---:|
| Glass regenerative / electric boost (800 degF) | 0.574 | 15.1 | 7.1 | 0.47 |
| Glass recuperative melter (1800 degF) | 0.763 | 39.6 | 24.8 | 0.62 |
| Glass direct melter (2400 degF) | 0.812 | 55.7 | 37.9 | 0.68 |
| Glass oxy-fuel (2600 degF) | 0.825 | 26.5 | 16.2 | 0.61 |
| Secondary aluminum no heat recovery (2100 degF) | 0.790 | 47.6 | 31.1 | 0.65 |
| Secondary aluminum with recovery (1000 degF) | 0.632 | 19.7 | 10.0 | 0.51 |
| Industrial boilers no heat recovery (500 degF) | 0.441 | 8.5 | 3.4 | 0.41 |
| Industrial boilers conventional fuels with recovery (300 degF) | 0.294 | 4.3 | 1.7 | 0.40 |

The exergy is 40 to 68 % of the work potential as the report defines it, and
the ratio is lowest for the low-temperature streams. The quantity in this
package that corresponds to the report's work potential is
`carnot_factor_inlet * heat_content_kw`; `exergy_content_kw` and
`exergy_recoverable_kw` are lower by construction and should not be compared
with the report's numbers directly.

### What this test does and does not show

- It shows that the package reproduces the report's Carnot efficiencies, work
  potentials and temperature-group totals from the report's own inputs, and
  that the combustion helper reproduces the report's exhaust composition for
  stoichiometric combustion.
- It shows agreement within about 3 percentage points of fuel input for
  sensible heat above 300 degF, and a systematic shortfall of 7 to 11 % at the
  77 degF reference even when condensation is included.
- It does not validate the package against measured plant data. No measured
  stream inventory with flows, compositions and temperatures was used.

## Limitations

- Thermal exergy only, along the stream isobar, with the dead state at the
  stream pressure and composition. Pressure, chemical, kinetic and potential
  exergy are not included.
- Gas streams are ideal-gas mixtures of five species (N2, O2, CO2, H2O, Ar),
  valid from 200 K to 2000 K. SO2, CO, unburned fuel, dust loading and
  dissociation are not represented.
- Water vapour in gas streams never condenses in the model. Below the water
  dew point the latent heat is not counted, so the heat content relative to
  ambient of a humid flue gas is the sensible heat only and condensing
  economisers are underestimated. A note is printed when the outlet
  temperature is below the dew point, which is evaluated at 101.325 kPa.
- The minimum outlet temperature is an input. Acid dew points are not
  calculated.
- Combustion is complete, with dry air and a pure `CxHy` fuel. Inerts in the
  fuel, air humidity and fuel-bound sulphur or nitrogen are ignored. For real
  fuels enter the measured flue-gas composition as a `mixture`.
- The electric output is `eta_II * Ex_rec` with a single lumped efficiency. No
  cycle, working fluid, pinch point, heat-exchanger area, part-load behaviour
  or parasitic load is modelled. In practice `eta_II` depends on temperature
  level and plant size; use the per-stream `eta_ii` column if different
  technologies are considered. The default of 0.40 is an illustrative
  assumption.
- Avoided CO2 uses one average grid emission factor; the default of
  0.40 kg CO2/kWh is an illustrative assumption.
- Steady state: constant flow and temperature over the stated operating
  hours. Batch operation, fouling and seasonal ambient temperature are not
  treated.
- Streams are evaluated independently. There is no heat integration or pinch
  analysis, no economics, and no comparison with direct heat reuse, which is
  often the better option for low-grade streams.
- `water` and `steam` require a single-phase state at `T_in`, `T_out` and
  `T0`; the state exactly at the saturation temperature is rejected.
- The example inventory is hypothetical. The results are screening
  estimates, not a substitute for a design study.

## References

- BCS, Incorporated. *Waste Heat Recovery: Technology and Opportunities in
  U.S. Industry.* Prepared for the U.S. Department of Energy, Industrial
  Technologies Program, March 2008.
  <https://www1.eere.energy.gov/manufacturing/intensiveprocesses/pdfs/waste_heat_recovery.pdf>
  (retrieved 2026-12-31).
- NIST Chemistry WebBook, NIST Standard Reference Database Number 69,
  <https://webbook.nist.gov/> (enthalpies of combustion of methane, ethane,
  propane and butane, retrieved 2026-12-31).
- Cengel, Y. A., and Boles, M. A. *Thermodynamics: An Engineering Approach.*
  McGraw-Hill. Property tables A-2, A-4, A-6 and A-17 (SI units).
- Kotas, T. J. *The Exergy Method of Thermal Plant Analysis.* Butterworths, 1985.
- Bejan, A., Tsatsaronis, G., and Moran, M. *Thermal Design and Optimization.*
  Wiley, 1996.
- Turns, S. R. *An Introduction to Combustion: Concepts and Applications.*
  McGraw-Hill.
- Bell, I. H., Wronski, J., Quoilin, S., and Lemort, V. "Pure and Pseudo-pure
  Fluid Thermophysical Property Evaluation and the Open-Source Thermophysical
  Property Library CoolProp." *Industrial & Engineering Chemistry Research*,
  53(6), 2498-2508, 2014.
- Wagner, W., and Pruss, A. "The IAPWS Formulation 1995 for the Thermodynamic
  Properties of Ordinary Water Substance for General and Scientific Use."
  *Journal of Physical and Chemical Reference Data*, 31, 387-535, 2002.

## License

MIT, see `LICENSE`. Citation metadata in `CITATION.cff`.
