"""Thermal (physical) flow exergy of a stream cooled along its isobar.

All temperatures in kelvin, specific quantities in J/kg.

Definitions, with ``T0`` the ambient (dead-state) temperature and the dead
state taken at the stream pressure:

* specific flow exergy::

      ex(T) = [h(T) - h(T0)] - T0 [s(T) - s(T0)]

* exergy released when the stream is cooled from ``T_hot`` to ``T_cold``::

      dex = [h(T_hot) - h(T_cold)] - T0 [s(T_hot) - s(T_cold)]

* thermodynamic mean temperature of the heat released between the two
  states::

      T_m = [h(T_hot) - h(T_cold)] / [s(T_hot) - s(T_cold)]

  so that ``dex = q (1 - T0 / T_m)`` with ``q = h(T_hot) - h(T_cold)``.

* Carnot factor ``1 - T0 / T``.

Kinetic, potential, pressure and chemical exergy are not included.
"""

from __future__ import annotations

from .fluids import Fluid


def carnot_factor(temperature: float, t0: float) -> float:
    """Carnot factor ``1 - T0 / T`` [-] for heat available at ``temperature`` [K]."""
    if temperature <= 0.0 or t0 <= 0.0:
        raise ValueError("Absolute temperatures must be positive.")
    return 1.0 - t0 / temperature


def specific_heat_release(fluid: Fluid, t_hot: float, t_cold: float) -> float:
    """Heat released per kg when cooled isobarically, ``h(T_hot) - h(T_cold)`` [J/kg]."""
    return float(fluid.h(t_hot)) - float(fluid.h(t_cold))


def specific_exergy_change(fluid: Fluid, t_hot: float, t_cold: float, t0: float) -> float:
    """Exergy released between two temperatures [J/kg].

    ``[h(T_hot) - h(T_cold)] - T0 [s(T_hot) - s(T_cold)]``
    """
    dh = float(fluid.h(t_hot)) - float(fluid.h(t_cold))
    ds = float(fluid.s(t_hot)) - float(fluid.s(t_cold))
    return dh - t0 * ds


def specific_flow_exergy(fluid: Fluid, temperature: float, t0: float) -> float:
    """Specific thermal flow exergy relative to ``T0`` [J/kg].

    ``ex = [h(T) - h(T0)] - T0 [s(T) - s(T0)]``; zero at ``T = T0`` and
    positive for any ``T != T0``.
    """
    if temperature == t0:
        return 0.0
    return specific_exergy_change(fluid, temperature, t0, t0)


def mean_thermodynamic_temperature(fluid: Fluid, t_hot: float, t_cold: float) -> float:
    """Thermodynamic mean temperature ``T_m = dh / ds`` [K] between two states.

    Returns ``t_hot`` when the two temperatures coincide (limit of the ratio
    for a single-phase fluid).
    """
    if t_hot == t_cold:
        return float(t_hot)
    dh = float(fluid.h(t_hot)) - float(fluid.h(t_cold))
    ds = float(fluid.s(t_hot)) - float(fluid.s(t_cold))
    return dh / ds
