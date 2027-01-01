"""whr-potential: screening of industrial waste-heat streams.

Quantifies, stream by stream, the recoverable heat, the thermal exergy
(maximum work), an electric-output estimate from a user-supplied second-law
efficiency, and ranks the streams.  See the README for equations and limits.
"""

from __future__ import annotations

__version__ = "0.1.0"

from .analysis import (
    DEFAULT_ETA_II_ILLUSTRATIVE,
    DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE,
    StreamResult,
    WasteHeatStream,
    analyze_inventory,
    analyze_stream,
    temperature_grade,
    totals,
)
from .combustion import (
    air_fuel_ratio,
    excess_air_from_o2,
    flue_gas_composition,
    flue_gas_moles,
)
from .exergy import (
    carnot_factor,
    mean_thermodynamic_temperature,
    specific_exergy_change,
    specific_flow_exergy,
)
from .fluids import (
    ConstantCpFluid,
    Fluid,
    IdealGasMixture,
    Water,
    air,
    flue_gas,
    normal_volume_to_mass_flow,
    steam,
    water,
)
from .io import load_csv, load_inventory, load_json
from .report import format_table, markdown_report

__all__ = [
    "DEFAULT_ETA_II_ILLUSTRATIVE",
    "DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE",
    "ConstantCpFluid",
    "Fluid",
    "IdealGasMixture",
    "StreamResult",
    "WasteHeatStream",
    "Water",
    "air",
    "air_fuel_ratio",
    "analyze_inventory",
    "analyze_stream",
    "carnot_factor",
    "excess_air_from_o2",
    "flue_gas",
    "flue_gas_composition",
    "flue_gas_moles",
    "format_table",
    "load_csv",
    "load_inventory",
    "load_json",
    "markdown_report",
    "mean_thermodynamic_temperature",
    "normal_volume_to_mass_flow",
    "specific_exergy_change",
    "specific_flow_exergy",
    "steam",
    "temperature_grade",
    "totals",
    "water",
]
