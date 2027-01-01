# Data sources

Everything under `data/` was transcribed on 2026-12-31 from the two public
sources below. Values are copied exactly as printed; nothing was adjusted.
The source documents themselves are not redistributed in this repository.

## 1. U.S. DOE waste heat report (`data/doe_whr_2008/`)

- Publisher: U.S. Department of Energy, Industrial Technologies Program
  (report prepared by BCS, Incorporated).
- Title: *Waste Heat Recovery: Technology and Opportunities in U.S. Industry*,
  March 2008.
- URL fetched: <https://www1.eere.energy.gov/manufacturing/intensiveprocesses/pdfs/waste_heat_recovery.pdf>
- Retrieved: 2026-12-31. PDF of 112 pages, 4,903,130 bytes,
  SHA-256 `857bf0cf42273d54d81e59725ab1af1379111e0f1412050e978425b74bb72434`.
- Terms: the report carries the standard disclaimer of "an account of work
  sponsored by an Agency of the United States Government" and no copyright or
  licence statement. Works of the U.S. Government are in the public domain in
  the United States; this report was prepared by a contractor under DOE
  sponsorship and does not state its status explicitly. Only numerical facts
  are transcribed here, with attribution.
- Method of transcription: text layer of the PDF extracted with PyMuPDF; the
  Table 20 transcription was checked programmatically (every value occurs in
  the extracted text in the same order) and against the report's own
  subtotals (see `tests/test_real_data.py`).

| File | Content | Location in the report |
|---|---|---|
| `table20_process_exhaust_gases.csv` | 29 process rows: energy consumption, exhaust temperature (degF and degC as printed), waste heat at the 77 degF and 300 degF references, Carnot efficiency, work potential | Table 20, report page 53 (PDF page 68) |
| `table20_subtotals.csv` | sector subtotals and total of the same table | Table 20, report page 53 (PDF page 68) |
| `table21_temperature_groups.csv` | waste heat and work potential by temperature group | Table 21, report page 55 (PDF page 70) |
| `tableA1_1_natural_gas_composition.csv` | assumed natural gas composition, % volume | Table A1.1, page A-3 (PDF page 89) |
| `tableA1_2_natural_gas_flue_gas.csv` | assumed natural gas exhaust composition, volume % | Table A1.2, page A-4 (PDF page 90) |
| `appendixA2_fraction_fuel_lost.csv` | % of fuel input lost as waste heat at both references, Carnot efficiency | Tables A2.2 (A-7), A2.14 (A-17), A2.20 (A-22); temperatures from Tables A2.1 (A-6), A2.13 (A-16), A2.18 (A-21); PDF pages 92-93, 102-103, 107-108 |

Statements of method quoted or paraphrased in the README and in the code
(reference temperatures 77 degF and 300 degF, Carnot efficiency
`1 - TL/TH`, work potential `WP = eta * E` with `T0 = 77 degF`, 10 % excess
air, water vapour enthalpy from steam tables at its partial pressure, heat
loss expressed relative to the higher heating value) are from report Section
2.2.2 (equations 3 and 4, PDF pages 24-25), Section 4 (equation 7, PDF page
48) and Appendix A.1 (pages A-1 to A-5, PDF pages 87-91).

Printed inconsistencies noticed during transcription (left as printed):

- Blast furnace gas: 200 degF is printed next to 430 degC. The printed Carnot
  efficiency (19 %) corresponds to 200 degF.
- Glass oxy-fuel furnace: 2,600 degF is printed next to 1,420 degC in Table 20
  and next to 1,427 degC in Table 10.
- Iron and steel work-potential subtotal: 52.3 TBtu/yr in Table 20 and
  49.2 TBtu/yr in Table 12; the printed rows sum to 50.3 TBtu/yr.
- Aluminum stack melter: 250 degF in Table 20 and 325 degF in Table A2.16.

## 2. NIST Chemistry WebBook (`data/nist_webbook/`)

- Publisher: National Institute of Standards and Technology, U.S. Department
  of Commerce.
- Title: *NIST Chemistry WebBook, NIST Standard Reference Database Number 69*,
  species pages, "Gas phase thermochemistry data".
- URLs fetched (retrieved 2026-12-31):
  - methane: <https://webbook.nist.gov/cgi/cbook.cgi?ID=C74828&Units=SI&Mask=1>
  - ethane: <https://webbook.nist.gov/cgi/cbook.cgi?ID=C74840&Units=SI&Mask=1>
  - propane: <https://webbook.nist.gov/cgi/cbook.cgi?ID=C74986&Units=SI&Mask=1>
  - butane: <https://webbook.nist.gov/cgi/cbook.cgi?ID=C106978&Units=SI&Mask=1>
- Terms: the pages state that the data are from NIST Standard Reference
  Database 69 and are copyrighted by the U.S. Secretary of Commerce on behalf
  of the U.S.A., all rights reserved. Four literature values and four
  molecular weights are quoted here with attribution.

| File | Content | Location |
|---|---|---|
| `enthalpy_of_combustion.csv` | standard enthalpy of combustion of the gas, first-listed value on each page (original reference: Pittam and Pilcher, 1972), and the molecular weight printed on the page | "Gas phase thermochemistry data" table, row "Delta_c H(gas)" |

These values are used only to express heat losses as a fraction of the higher
heating value of the report's natural gas.
