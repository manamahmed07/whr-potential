"""Complete-combustion stoichiometry of hydrocarbon fuels CxHy in dry air.

Dry air is taken as ``O2 + 3.76 N2`` (molar), the usual textbook idealisation
(21 % O2, 79 % "atmospheric nitrogen").  For a fuel ``CxHy`` burned with an
excess-air fraction ``e`` (``e = 0.2`` means 20 % excess air, i.e. an air
ratio lambda = 1.2) the complete-combustion reaction is::

    CxHy + (1 + e) a (O2 + 3.76 N2)
        -> x CO2 + (y/2) H2O + e a O2 + 3.76 (1 + e) a N2,     a = x + y/4

``a`` is the stoichiometric O2 demand in mol O2 per mol fuel.

Not modelled: incomplete combustion (CO, soot), fuel-bound N/S/O, inert
species in the fuel (CO2, N2 in natural gas), moisture in the combustion air,
dissociation at high temperature.
"""

from __future__ import annotations

import re
from typing import Union

#: Molar N2 : O2 ratio of the idealised dry air, mol N2 per mol O2.
N2_PER_O2 = 3.76

# Molar masses, kg/mol (used only for the air-fuel mass ratio).
_M_C = 12.011e-3
_M_H = 1.008e-3
_M_O2 = 31.998e-3
_M_N2 = 28.0134e-3

#: Named fuels -> (x, y) in CxHy.
FUELS: dict[str, tuple[float, float]] = {
    "methane": (1.0, 4.0),
    "ethane": (2.0, 6.0),
    "propane": (3.0, 8.0),
    "butane": (4.0, 10.0),
    "hydrogen": (0.0, 2.0),
}

FuelSpec = Union[str, tuple[float, float]]

_FORMULA = re.compile(r"^(?:C(\d*\.?\d*))?(?:H(\d*\.?\d*))?$")


def parse_fuel(fuel: FuelSpec) -> tuple[float, float]:
    """Return ``(x, y)`` of a fuel ``CxHy``.

    Parameters
    ----------
    fuel
        A name from :data:`FUELS` (``"methane"``), a formula string
        (``"CH4"``, ``"C3H8"``, ``"H2"``, ``"C"``) or a tuple ``(x, y)``.
    """
    if isinstance(fuel, str):
        key = fuel.strip()
        if key.lower() in FUELS:
            return FUELS[key.lower()]
        match = _FORMULA.match(key.upper())
        if not key or match is None:
            raise ValueError(
                f"Unknown fuel {fuel!r}: use one of {sorted(FUELS)} or a formula such as 'C3H8'."
            )
        c_txt, h_txt = match.group(1), match.group(2)
        try:
            x = 0.0 if c_txt is None else (1.0 if c_txt == "" else float(c_txt))
            y = 0.0 if h_txt is None else (1.0 if h_txt == "" else float(h_txt))
        except ValueError as exc:
            raise ValueError(f"Cannot parse fuel formula {fuel!r}.") from exc
    else:
        try:
            x, y = (float(v) for v in fuel)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Fuel must be a name, a formula or an (x, y) tuple, got {fuel!r}.") from exc
    if x < 0.0 or y < 0.0 or (x + y) <= 0.0:
        raise ValueError(f"Invalid fuel CxHy with x={x}, y={y}.")
    return x, y


def stoichiometric_o2(fuel: FuelSpec) -> float:
    """Stoichiometric oxygen demand ``a = x + y/4`` [mol O2 / mol fuel]."""
    x, y = parse_fuel(fuel)
    return x + y / 4.0


def flue_gas_moles(fuel: FuelSpec = "methane", excess_air: float = 0.0) -> dict[str, float]:
    """Moles of each flue-gas species per mole of fuel (complete combustion).

    Parameters
    ----------
    fuel
        Fuel specification, see :func:`parse_fuel`.
    excess_air
        Excess-air fraction ``e >= 0`` [-] (0.2 = 20 % excess air).

    Returns
    -------
    dict
        ``{"CO2": x, "H2O": y/2, "O2": e a, "N2": 3.76 (1 + e) a}`` in
        mol per mol fuel, with ``a = x + y/4``.
    """
    if excess_air < 0.0:
        raise ValueError("excess_air must be >= 0 (fuel-rich combustion is not modelled).")
    x, y = parse_fuel(fuel)
    a = x + y / 4.0
    return {
        "CO2": x,
        "H2O": y / 2.0,
        "O2": excess_air * a,
        "N2": N2_PER_O2 * (1.0 + excess_air) * a,
    }


def flue_gas_composition(
    fuel: FuelSpec = "methane", excess_air: float = 0.0, basis: str = "wet"
) -> dict[str, float]:
    """Flue-gas mole fractions for complete combustion of ``CxHy`` in dry air.

    Parameters
    ----------
    fuel
        Fuel specification, see :func:`parse_fuel`.
    excess_air
        Excess-air fraction [-].
    basis
        ``"wet"`` (all species) or ``"dry"`` (H2O removed, as reported by most
        flue-gas analysers).

    Returns
    -------
    dict
        Mole fractions summing to 1.  Species with zero amount are omitted.
    """
    moles = flue_gas_moles(fuel, excess_air)
    if basis == "dry":
        moles.pop("H2O")
    elif basis != "wet":
        raise ValueError("basis must be 'wet' or 'dry'.")
    total = sum(moles.values())
    return {sp: n / total for sp, n in moles.items() if n > 0.0}


def excess_air_from_o2(fuel: FuelSpec, o2_fraction: float, basis: str = "dry") -> float:
    """Excess-air fraction from a measured flue-gas O2 mole fraction.

    Inverts the stoichiometry above.  With ``a = x + y/4`` and ``o`` the O2
    mole fraction,

    * dry basis:  ``e = o (x + 3.76 a) / (a (1 - 4.76 o))``
    * wet basis:  ``e = o (x + y/2 + 3.76 a) / (a (1 - 4.76 o))``

    Parameters
    ----------
    fuel
        Fuel specification, see :func:`parse_fuel`.
    o2_fraction
        Measured O2 mole fraction [-] (0.03 for 3 vol-% O2).
    basis
        ``"dry"`` or ``"wet"``.
    """
    x, y = parse_fuel(fuel)
    a = x + y / 4.0
    limit = 1.0 / (1.0 + N2_PER_O2)
    if not 0.0 <= o2_fraction < limit:
        raise ValueError(f"o2_fraction must be in [0, {limit:.4f}) (O2 content of air).")
    if basis == "dry":
        products = x + N2_PER_O2 * a
    elif basis == "wet":
        products = x + y / 2.0 + N2_PER_O2 * a
    else:
        raise ValueError("basis must be 'wet' or 'dry'.")
    return o2_fraction * products / (a * (1.0 - (1.0 + N2_PER_O2) * o2_fraction))


def air_fuel_ratio(fuel: FuelSpec = "methane", excess_air: float = 0.0) -> float:
    """Air-fuel mass ratio [kg dry air / kg fuel].

    ``AF = (1 + e) a (M_O2 + 3.76 M_N2) / (x M_C + y M_H)``
    """
    if excess_air < 0.0:
        raise ValueError("excess_air must be >= 0.")
    x, y = parse_fuel(fuel)
    a = x + y / 4.0
    return (1.0 + excess_air) * a * (_M_O2 + N2_PER_O2 * _M_N2) / (x * _M_C + y * _M_H)
