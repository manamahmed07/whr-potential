"""Fluid models for waste-heat streams.

Every fluid exposes specific enthalpy ``h(T)`` [J/kg], specific entropy
``s(T)`` [J/(kg K)] and isobaric heat capacity ``cp(T)`` [J/(kg K)] **along
the isobar of the stream**.  Only differences of ``h`` and ``s`` between two
temperatures are meaningful; the reference state is arbitrary.

Three models are provided:

:class:`IdealGasMixture`
    Ideal-gas mixture of N2, O2, CO2, H2O and Ar.  Species ideal-gas heat
    capacities ``cp0_i(T)`` are taken from CoolProp and integrated
    numerically::

        h_i(T) - h_i(T_ref) = int_{T_ref}^{T} cp0_i(T') dT'          [J/mol]
        s_i(T) - s_i(T_ref) = int_{T_ref}^{T} cp0_i(T') / T' dT'     [J/(mol K)]

    and mixed on a molar basis, ``h = sum_i x_i h_i / M`` with
    ``M = sum_i x_i M_i``.  At constant pressure and composition the
    pressure and mixing terms of the entropy cancel in any difference, so
    they are omitted.

:class:`Water`
    Liquid water or steam along an isobar, real-fluid properties from
    CoolProp (IAPWS-95).

:class:`ConstantCpFluid`
    Hypothetical fluid with constant ``cp``; closed-form ``h`` and ``s``.
    Intended for testing and for quick estimates of other fluids (thermal
    oil, process liquids) over narrow temperature ranges.
"""

from __future__ import annotations

import abc
import math
from functools import lru_cache
from typing import Mapping, Union

import numpy as np
from scipy.interpolate import CubicSpline

import CoolProp
from CoolProp import AbstractState
from CoolProp.CoolProp import PropsSI

from .combustion import FuelSpec, flue_gas_composition

ArrayLike = Union[float, np.ndarray]

#: Universal gas constant [J/(mol K)].
R_UNIVERSAL = 8.314462618
#: Reference temperature at which h and s of the gas models are zero [K].
T_REF = 298.15
#: Standard atmospheric pressure [Pa].
P_ATM = 101325.0
#: Validity range of the ideal-gas mixture model [K].
T_MIN_GAS = 200.0
T_MAX_GAS = 2000.0
#: Normal conditions used for "Nm3" volumetric flows: 0 degC, 101.325 kPa.
T_NORMAL = 273.15
P_NORMAL = 101325.0

_TABLE_STEP = 1.0  # K, spacing of the cp0 tabulation

#: Supported gas species -> CoolProp fluid name.
SPECIES: dict[str, str] = {
    "N2": "Nitrogen",
    "O2": "Oxygen",
    "CO2": "CarbonDioxide",
    "H2O": "Water",
    "Ar": "Argon",
}

_ALIASES = {
    "N2": "N2", "NITROGEN": "N2",
    "O2": "O2", "OXYGEN": "O2",
    "CO2": "CO2", "CARBONDIOXIDE": "CO2", "CARBON DIOXIDE": "CO2",
    "H2O": "H2O", "WATER": "H2O", "STEAM": "H2O",
    "AR": "Ar", "ARGON": "Ar",
}

#: Dry-air mole fractions used by the "air" preset.
DRY_AIR = {"N2": 0.78084, "O2": 0.20946, "Ar": 0.00934, "CO2": 0.00036}


def normalise_species(name: str) -> str:
    """Map a species label (``"n2"``, ``"Argon"``, ``"h2o"`` ...) to its canonical key."""
    try:
        return _ALIASES[name.strip().upper()]
    except KeyError:
        raise ValueError(f"Unsupported species {name!r}; supported: {sorted(SPECIES)}.") from None


def _as_output(value: np.ndarray) -> ArrayLike:
    """Return a Python float for 0-d results, otherwise the array."""
    return float(value) if np.ndim(value) == 0 else value


# --------------------------------------------------------------------------
# Species ideal-gas data
# --------------------------------------------------------------------------

@lru_cache(maxsize=None)
def _gas_state(species: str) -> AbstractState:
    state = AbstractState("HEOS", SPECIES[species])
    # Force the gas phase so that no phase-envelope / melting-line checks are
    # made; only the ideal-gas part of the Helmholtz energy is used below.
    state.specify_phase(CoolProp.iphase_gas)
    return state


def molar_mass(species: str) -> float:
    """Molar mass of a species [kg/mol] (CoolProp)."""
    return _gas_state(normalise_species(species)).molar_mass()


def cp0_molar(species: str, temperature: float) -> float:
    """Ideal-gas molar heat capacity ``cp0(T)`` of a species [J/(mol K)].

    Direct CoolProp evaluation (``CP0MOLAR``).  ``temperature`` in K.
    """
    state = _gas_state(normalise_species(species))
    state.update(CoolProp.DmolarT_INPUTS, 1.0e-8, float(temperature))
    return state.cp0molar()


@lru_cache(maxsize=None)
def _species_table(species: str) -> tuple[CubicSpline, object, object]:
    """Tabulate cp0(T) once per species and integrate it numerically.

    ``cp0`` is sampled every 1 K between ``T_MIN_GAS`` and ``T_MAX_GAS`` and
    interpolated with a cubic spline; the enthalpy and entropy integrals are
    the exact antiderivatives of the splines of ``cp0`` and ``cp0 / T``.
    Against adaptive quadrature of the direct CoolProp calls the relative
    difference is below 1e-9 (see ``tests/test_fluids.py``).
    """
    n = int(round((T_MAX_GAS - T_MIN_GAS) / _TABLE_STEP)) + 1
    temps = np.linspace(T_MIN_GAS, T_MAX_GAS, n)
    cp = np.array([cp0_molar(species, t) for t in temps])
    cp_spline = CubicSpline(temps, cp)
    h_int = cp_spline.antiderivative()
    s_int = CubicSpline(temps, cp / temps).antiderivative()
    return cp_spline, h_int, s_int


def _check_gas_range(temperature: np.ndarray) -> None:
    if np.any(temperature < T_MIN_GAS) or np.any(temperature > T_MAX_GAS):
        raise ValueError(
            f"Temperature outside the ideal-gas model range "
            f"[{T_MIN_GAS:.0f}, {T_MAX_GAS:.0f}] K: {temperature}."
        )


def species_enthalpy_molar(species: str, temperature: ArrayLike) -> ArrayLike:
    """``h_i(T) - h_i(T_REF) = int cp0_i dT`` [J/mol]."""
    t = np.asarray(temperature, dtype=float)
    _check_gas_range(t)
    _, h_int, _ = _species_table(normalise_species(species))
    return _as_output(h_int(t) - h_int(T_REF))


def species_entropy_molar(species: str, temperature: ArrayLike) -> ArrayLike:
    """``int_{T_REF}^{T} cp0_i / T' dT'`` [J/(mol K)] (temperature part of the entropy)."""
    t = np.asarray(temperature, dtype=float)
    _check_gas_range(t)
    _, _, s_int = _species_table(normalise_species(species))
    return _as_output(s_int(t) - s_int(T_REF))


# --------------------------------------------------------------------------
# Fluid classes
# --------------------------------------------------------------------------

class Fluid(abc.ABC):
    """Interface of a stream fluid: properties along the stream isobar."""

    name: str = "fluid"

    @abc.abstractmethod
    def h(self, temperature: ArrayLike) -> ArrayLike:
        """Specific enthalpy [J/kg] at ``temperature`` [K] (arbitrary reference)."""

    @abc.abstractmethod
    def s(self, temperature: ArrayLike) -> ArrayLike:
        """Specific entropy [J/(kg K)] at ``temperature`` [K] on the stream isobar."""

    @abc.abstractmethod
    def cp(self, temperature: ArrayLike) -> ArrayLike:
        """Isobaric specific heat capacity [J/(kg K)] at ``temperature`` [K]."""

    def __repr__(self) -> str:
        return f"<{type(self).__name__} {self.name!r}>"


class ConstantCpFluid(Fluid):
    """Hypothetical fluid with constant isobaric heat capacity.

    ``h(T) = cp (T - T_REF)``, ``s(T) = cp ln(T / T_REF)``.

    Parameters
    ----------
    cp
        Specific heat capacity [J/(kg K)], > 0.
    name
        Label used in reports.
    """

    def __init__(self, cp: float, name: str = "constant-cp fluid") -> None:
        if not cp > 0.0:
            raise ValueError("cp must be positive.")
        self._cp = float(cp)
        self.name = name

    def h(self, temperature: ArrayLike) -> ArrayLike:
        t = np.asarray(temperature, dtype=float)
        return _as_output(self._cp * (t - T_REF))

    def s(self, temperature: ArrayLike) -> ArrayLike:
        t = np.asarray(temperature, dtype=float)
        if np.any(t <= 0.0):
            raise ValueError("Absolute temperature must be positive.")
        return _as_output(self._cp * np.log(t / T_REF))

    def cp(self, temperature: ArrayLike) -> ArrayLike:
        t = np.asarray(temperature, dtype=float)
        return _as_output(np.full_like(t, self._cp))


class IdealGasMixture(Fluid):
    """Ideal-gas mixture of N2, O2, CO2, H2O and Ar.

    Parameters
    ----------
    mole_fractions
        Mapping species -> mole fraction.  Keys are case-insensitive
        (``"N2"``, ``"o2"``, ``"CO2"``, ``"H2O"``, ``"Ar"``).  The fractions
        must sum to 1 within 2 % and are then normalised exactly.
    name
        Label used in reports.

    Notes
    -----
    Valid for 200 K <= T <= 2000 K.  Water is treated as an ideal gas at all
    temperatures: condensation below the water dew point (see
    :meth:`water_dew_point`) and its latent heat are **not** modelled.
    """

    def __init__(self, mole_fractions: Mapping[str, float], name: str = "gas mixture") -> None:
        fractions: dict[str, float] = {}
        for key, value in mole_fractions.items():
            value = float(value)
            if value < 0.0 or not math.isfinite(value):
                raise ValueError(f"Mole fraction of {key} must be finite and >= 0.")
            sp = normalise_species(key)
            fractions[sp] = fractions.get(sp, 0.0) + value
        total = sum(fractions.values())
        if not fractions or abs(total - 1.0) > 0.02:
            raise ValueError(
                f"Mole fractions must sum to 1 within 2 % (got {total:.4f}); "
                "give fractions, not percentages."
            )
        self.mole_fractions: dict[str, float] = {
            sp: x / total for sp, x in fractions.items() if x > 0.0
        }
        self.molar_mass: float = sum(x * molar_mass(sp) for sp, x in self.mole_fractions.items())
        self.name = name

    @classmethod
    def from_mass_fractions(cls, mass_fractions: Mapping[str, float], name: str = "gas mixture") -> "IdealGasMixture":
        """Build a mixture from mass fractions ``w_i`` (``x_i ~ w_i / M_i``)."""
        moles = {sp: float(w) / molar_mass(sp) for sp, w in mass_fractions.items()}
        total = sum(moles.values())
        if total <= 0.0:
            raise ValueError("Mass fractions must be positive.")
        w_total = sum(float(w) for w in mass_fractions.values())
        if abs(w_total - 1.0) > 0.02:
            raise ValueError(f"Mass fractions must sum to 1 within 2 % (got {w_total:.4f}).")
        return cls({sp: n / total for sp, n in moles.items()}, name=name)

    @property
    def mass_fractions(self) -> dict[str, float]:
        """Mass fractions ``w_i = x_i M_i / M`` [-]."""
        return {sp: x * molar_mass(sp) / self.molar_mass for sp, x in self.mole_fractions.items()}

    @property
    def gas_constant(self) -> float:
        """Specific gas constant ``R / M`` [J/(kg K)]."""
        return R_UNIVERSAL / self.molar_mass

    def h(self, temperature: ArrayLike) -> ArrayLike:
        """``h(T) = (1/M) sum_i x_i int_{T_REF}^{T} cp0_i dT`` [J/kg]."""
        t = np.asarray(temperature, dtype=float)
        _check_gas_range(t)
        total = np.zeros_like(t)
        for sp, x in self.mole_fractions.items():
            _, h_int, _ = _species_table(sp)
            total = total + x * (h_int(t) - h_int(T_REF))
        return _as_output(total / self.molar_mass)

    def s(self, temperature: ArrayLike) -> ArrayLike:
        """``s(T) = (1/M) sum_i x_i int_{T_REF}^{T} cp0_i / T' dT'`` [J/(kg K)].

        Temperature-dependent part only; the pressure and mixing terms are
        constant along an isobar at fixed composition.
        """
        t = np.asarray(temperature, dtype=float)
        _check_gas_range(t)
        total = np.zeros_like(t)
        for sp, x in self.mole_fractions.items():
            _, _, s_int = _species_table(sp)
            total = total + x * (s_int(t) - s_int(T_REF))
        return _as_output(total / self.molar_mass)

    def cp(self, temperature: ArrayLike) -> ArrayLike:
        """``cp(T) = (1/M) sum_i x_i cp0_i(T)`` [J/(kg K)]."""
        t = np.asarray(temperature, dtype=float)
        _check_gas_range(t)
        total = np.zeros_like(t)
        for sp, x in self.mole_fractions.items():
            cp_spline, _, _ = _species_table(sp)
            total = total + x * cp_spline(t)
        return _as_output(total / self.molar_mass)

    def density(self, temperature: float, pressure: float = P_ATM) -> float:
        """Ideal-gas density ``rho = p M / (R T)`` [kg/m3]."""
        return pressure * self.molar_mass / (R_UNIVERSAL * temperature)

    def water_dew_point(self, pressure: float = P_ATM) -> float | None:
        """Water dew-point temperature [K] at total ``pressure`` [Pa].

        Saturation temperature of pure water at the H2O partial pressure
        ``x_H2O p`` (Dalton's law).  Returns ``None`` if the mixture is dry or
        the partial pressure is below the triple-point pressure of water.
        """
        x_h2o = self.mole_fractions.get("H2O", 0.0)
        p_h2o = x_h2o * pressure
        if p_h2o <= 611.655:
            return None
        if p_h2o >= 22.064e6:
            return None
        return float(PropsSI("T", "P", p_h2o, "Q", 1.0, "Water"))


class Water(Fluid):
    """Liquid water (or, optionally, steam) along an isobar (CoolProp, IAPWS-95).

    Parameters
    ----------
    pressure
        Stream pressure [Pa].  Defaults to 101 325 Pa.  Hot-water circuits
        above 100 degC need their actual (higher) pressure.
    allow_steam
        If ``False`` (default) the fluid is liquid water only and a
        temperature above the saturation temperature at ``pressure`` raises
        ``ValueError``; this catches a pressurised hot-water stream entered
        without its pressure, which would otherwise be evaluated as steam.
        If ``True`` vapour states are accepted.
    name
        Label used in reports.

    Notes
    -----
    ``h`` and ``s`` are state functions, so with ``allow_steam=True`` an
    isobaric path that crosses the saturation temperature (steam condensing
    to liquid) is handled and the latent heat is included.  The state exactly
    at the saturation temperature is two-phase and undefined from (T, p)
    alone; it raises ``ValueError``.  Valid for 273.16 K <= T <= 2000 K.
    """

    def __init__(self, pressure: float = P_ATM, allow_steam: bool = False, name: str | None = None) -> None:
        if not pressure > 0.0:
            raise ValueError("pressure must be positive.")
        self.pressure = float(pressure)
        self.allow_steam = bool(allow_steam)
        self._state = AbstractState("HEOS", "Water")
        p_crit = self._state.p_critical()
        #: Saturation temperature at the stream pressure [K], or None if supercritical.
        self.t_sat: float | None = (
            float(PropsSI("T", "P", self.pressure, "Q", 0.0, "Water")) if self.pressure < p_crit else None
        )
        label = "steam/water" if self.allow_steam else "water"
        self.name = name or f"{label} ({self.pressure / 1e3:.1f} kPa)"

    def _point(self, temperature: float, prop: str) -> float:
        if not self.allow_steam and self.t_sat is not None and temperature >= self.t_sat:
            raise ValueError(
                f"Liquid water at T = {temperature:.2f} K is at or above the saturation "
                f"temperature {self.t_sat:.2f} K at p = {self.pressure:.0f} Pa. "
                "Give the actual circuit pressure, or use the steam model (allow_steam=True)."
            )
        try:
            self._state.update(CoolProp.PT_INPUTS, self.pressure, temperature)
        except ValueError as exc:
            raise ValueError(
                f"Water state not defined at T = {temperature:.2f} K, "
                f"p = {self.pressure:.0f} Pa ({exc})."
            ) from exc
        return getattr(self._state, prop)()

    def _evaluate(self, temperature: ArrayLike, prop: str) -> ArrayLike:
        t = np.asarray(temperature, dtype=float)
        values = np.array([self._point(float(v), prop) for v in t.ravel()])
        return _as_output(values.reshape(t.shape))

    def h(self, temperature: ArrayLike) -> ArrayLike:
        return self._evaluate(temperature, "hmass")

    def s(self, temperature: ArrayLike) -> ArrayLike:
        return self._evaluate(temperature, "smass")

    def cp(self, temperature: ArrayLike) -> ArrayLike:
        return self._evaluate(temperature, "cpmass")

    def phase(self, temperature: float) -> str:
        """``"liquid"``, ``"vapour"`` or ``"supercritical"`` at ``temperature`` [K]."""
        if self.t_sat is None:
            return "supercritical"
        return "liquid" if temperature < self.t_sat else "vapour"


# --------------------------------------------------------------------------
# Presets
# --------------------------------------------------------------------------

def air() -> IdealGasMixture:
    """Dry air as an ideal-gas mixture (N2 78.084 %, O2 20.946 %, Ar 0.934 %, CO2 0.036 % by mole)."""
    return IdealGasMixture(DRY_AIR, name="air")


def water(pressure: float = P_ATM) -> Water:
    """Liquid water at ``pressure`` [Pa]."""
    return Water(pressure)


def steam(pressure: float = P_ATM) -> Water:
    """Steam (condensing to liquid water if cooled below saturation) at ``pressure`` [Pa]."""
    return Water(pressure, allow_steam=True)


def flue_gas(fuel: FuelSpec = "methane", excess_air: float = 0.15) -> IdealGasMixture:
    """Wet flue gas from complete combustion of ``fuel`` (CxHy) with ``excess_air`` [-].

    Composition from :func:`whrpotential.combustion.flue_gas_composition`.
    """
    label = fuel if isinstance(fuel, str) else f"C{fuel[0]:g}H{fuel[1]:g}"
    return IdealGasMixture(
        flue_gas_composition(fuel, excess_air, basis="wet"),
        name=f"flue gas ({label}, {100.0 * excess_air:.0f}% excess air)",
    )


def normal_volume_to_mass_flow(fluid: IdealGasMixture, flow_nm3_h: float) -> float:
    """Convert a gas flow in normal cubic metres per hour to kg/s.

    Normal conditions are 0 degC and 101.325 kPa:
    ``m = V_n p_n M / (R T_n) / 3600``.
    """
    if not isinstance(fluid, IdealGasMixture):
        raise TypeError("Normal-volume flows are only defined for ideal-gas mixtures.")
    return flow_nm3_h * fluid.density(T_NORMAL, P_NORMAL) / 3600.0
