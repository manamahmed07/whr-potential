"""Read a waste-heat stream inventory from CSV or JSON.

CSV columns (header row required; lines starting with ``#`` are comments):

==================  =========  ====================================================
column              required   meaning
==================  =========  ====================================================
name                yes        stream label
fluid               yes        ``air``, ``water``, ``steam``, ``flue_gas[:FUEL]``,
                               ``mixture`` or ``constant_cp`` (see below)
mass_flow_kg_s      one of     mass flow [kg/s]
flow_nm3_h          these two  gas flow [Nm3/h at 0 degC, 101.325 kPa]; gases only
t_in_c              yes        available temperature [degC]
t_min_c             yes        minimum allowable outlet temperature [degC]
hours_per_year      no         operating hours [h/a]; default 8000
excess_air          no         for ``flue_gas``: excess-air fraction [-]; default 0.15
composition         no         for ``mixture``: mole fractions, ``N2=0.70;CO2=0.12;...``
pressure_kpa        no         for ``water``/``steam``: pressure [kPa]; default 101.325
cp_kj_kg_k          no         for ``constant_cp``: heat capacity [kJ/(kg K)]
eta_ii              no         stream-specific second-law efficiency [-]
notes               no         free text
==================  =========  ====================================================

``flue_gas:methane``, ``flue_gas:C3H8`` etc. select the fuel (``CxHy``);
plain ``flue_gas`` means methane.

JSON: either a list of objects with the same keys, or an object with a
``"streams"`` list.  In JSON ``composition`` may also be an object
``{"N2": 0.7, ...}``.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Mapping

from . import fluids
from .analysis import WasteHeatStream
from .fluids import ConstantCpFluid, Fluid, IdealGasMixture

DEFAULT_HOURS_PER_YEAR = 8000.0
DEFAULT_EXCESS_AIR = 0.15

_KNOWN_COLUMNS = {
    "name", "fluid", "mass_flow_kg_s", "flow_nm3_h", "t_in_c", "t_min_c",
    "hours_per_year", "excess_air", "composition", "pressure_kpa",
    "cp_kj_kg_k", "eta_ii", "notes",
}


def _blank(value: Any) -> bool:
    return value is None or (isinstance(value, str) and value.strip() == "")


def _number(record: Mapping[str, Any], key: str, default: float | None = None) -> float | None:
    value = record.get(key)
    if _blank(value):
        return default
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ValueError(f"Stream {record.get('name')!r}: column {key!r} is not a number: {value!r}.") from None


def parse_composition(text: str | Mapping[str, float]) -> dict[str, float]:
    """Parse ``"N2=0.70; CO2=0.12; H2O=0.10; O2=0.08"`` into a dict of mole fractions.

    ``:`` is accepted instead of ``=`` and ``,`` instead of ``;`` as separators.
    """
    if isinstance(text, Mapping):
        return {str(k): float(v) for k, v in text.items()}
    result: dict[str, float] = {}
    for item in text.replace(",", ";").split(";"):
        item = item.strip()
        if not item:
            continue
        sep = "=" if "=" in item else ":"
        if sep not in item:
            raise ValueError(f"Cannot parse composition item {item!r}; expected 'SPECIES=fraction'.")
        species, value = item.split(sep, 1)
        result[species.strip()] = float(value)
    if not result:
        raise ValueError("Empty composition.")
    return result


def fluid_from_record(record: Mapping[str, Any]) -> Fluid:
    """Build the fluid model described by one inventory record."""
    spec = str(record.get("fluid", "")).strip()
    kind, _, option = spec.partition(":")
    kind = kind.strip().lower().replace("-", "_").replace(" ", "_")
    option = option.strip()
    name = record.get("name")

    if kind == "air":
        return fluids.air()
    if kind in ("water", "steam"):
        pressure_kpa = _number(record, "pressure_kpa", fluids.P_ATM / 1e3)
        maker = fluids.water if kind == "water" else fluids.steam
        return maker(pressure_kpa * 1e3)
    if kind in ("flue_gas", "flue", "fluegas"):
        excess = _number(record, "excess_air", DEFAULT_EXCESS_AIR)
        return fluids.flue_gas(option or "methane", excess)
    if kind in ("mixture", "mix", "gas"):
        composition = record.get("composition")
        if _blank(composition):
            raise ValueError(f"Stream {name!r}: fluid 'mixture' needs a 'composition' column.")
        return IdealGasMixture(parse_composition(composition), name="gas mixture")
    if kind in ("constant_cp", "const_cp", "cp"):
        cp = _number(record, "cp_kj_kg_k")
        if cp is None:
            raise ValueError(f"Stream {name!r}: fluid 'constant_cp' needs 'cp_kj_kg_k'.")
        return ConstantCpFluid(cp * 1e3, name=f"constant cp = {cp:g} kJ/(kg K)")
    raise ValueError(
        f"Stream {name!r}: unknown fluid {spec!r}. Use air, water, steam, "
        "flue_gas[:FUEL], mixture or constant_cp."
    )


def stream_from_record(record: Mapping[str, Any]) -> WasteHeatStream:
    """Convert one inventory record (dict with the keys documented above) to a stream."""
    record = {str(k).strip().lower(): v for k, v in record.items() if k is not None}
    unknown = set(record) - _KNOWN_COLUMNS
    if unknown:
        raise ValueError(f"Unknown column(s) {sorted(unknown)}; known: {sorted(_KNOWN_COLUMNS)}.")
    name = record.get("name")
    if _blank(name):
        raise ValueError("Every stream needs a 'name'.")
    name = str(name).strip()
    record["name"] = name

    fluid = fluid_from_record(record)

    mass_flow = _number(record, "mass_flow_kg_s")
    flow_nm3_h = _number(record, "flow_nm3_h")
    if (mass_flow is None) == (flow_nm3_h is None):
        raise ValueError(f"Stream {name!r}: give exactly one of 'mass_flow_kg_s' and 'flow_nm3_h'.")
    if mass_flow is None:
        if not isinstance(fluid, IdealGasMixture):
            raise ValueError(f"Stream {name!r}: 'flow_nm3_h' is only valid for gas streams.")
        mass_flow = fluids.normal_volume_to_mass_flow(fluid, flow_nm3_h)

    t_in_c = _number(record, "t_in_c")
    t_min_c = _number(record, "t_min_c")
    if t_in_c is None or t_min_c is None:
        raise ValueError(f"Stream {name!r}: 't_in_c' and 't_min_c' are required.")

    notes = record.get("notes")
    return WasteHeatStream.from_celsius(
        name=name,
        fluid=fluid,
        mass_flow=mass_flow,
        t_in_c=t_in_c,
        t_min_c=t_min_c,
        hours_per_year=_number(record, "hours_per_year", DEFAULT_HOURS_PER_YEAR),
        eta_ii=_number(record, "eta_ii"),
        notes="" if _blank(notes) else str(notes).strip(),
    )


def load_csv(path: str | Path) -> list[WasteHeatStream]:
    """Load an inventory from a CSV file (format in the module docstring)."""
    with open(path, newline="", encoding="utf-8-sig") as handle:
        lines = [line for line in handle if line.strip() and not line.lstrip().startswith("#")]
    rows = list(csv.DictReader(lines, skipinitialspace=True))
    if not rows:
        raise ValueError(f"No streams found in {path}.")
    return [stream_from_record(row) for row in rows]


def load_json(path: str | Path) -> list[WasteHeatStream]:
    """Load an inventory from a JSON file (format in the module docstring)."""
    with open(path, encoding="utf-8-sig") as handle:
        data = json.load(handle)
    records = data.get("streams") if isinstance(data, dict) else data
    if not isinstance(records, list) or not records:
        raise ValueError(f"No streams found in {path}: expected a list or an object with 'streams'.")
    return [stream_from_record(record) for record in records]


def load_inventory(path: str | Path) -> list[WasteHeatStream]:
    """Load an inventory, choosing the reader from the file extension (.csv or .json)."""
    suffix = Path(path).suffix.lower()
    if suffix == ".csv":
        return load_csv(path)
    if suffix == ".json":
        return load_json(path)
    raise ValueError(f"Unsupported inventory format {suffix!r}; use .csv or .json.")
