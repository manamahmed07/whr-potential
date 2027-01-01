"""Stream-by-stream waste-heat screening: heat, exergy, electric estimate, ranking.

For a stream of mass flow ``m`` [kg/s] entering at ``T_in`` and allowed to be
cooled to ``T_out = max(T_min, T0)``:

===========================  ==================================================
heat recoverable             ``Q_rec = m [h(T_in) - h(T_out)]``
heat content (rel. ambient)  ``Q_0   = m [h(T_in) - h(T0)]``
exergy content               ``Ex_0  = m {[h(T_in) - h(T0)] - T0 [s(T_in) - s(T0)]}``
exergy recoverable           ``Ex_rec = m {[h(T_in) - h(T_out)] - T0 [s(T_in) - s(T_out)]}``
mean thermodynamic temp.     ``T_m = [h(T_in) - h(T_out)] / [s(T_in) - s(T_out)]``
Carnot factor                ``1 - T0 / T_m``  (so ``Ex_rec = Q_rec (1 - T0/T_m)``)
electric output estimate     ``P_el = eta_II Ex_rec``
annual electricity           ``E_el = P_el * hours_per_year``
avoided CO2                  ``E_el * grid emission factor``
===========================  ==================================================

``eta_II`` is the second-law (exergetic) efficiency of the conversion
technology, i.e. net electric power divided by the exergy taken from the heat
source.  It is an input.  The default below is an **illustrative assumption**
and not a measured or guaranteed figure for any product; the same holds for
the default grid emission factor.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Iterable, Sequence

from .exergy import carnot_factor, mean_thermodynamic_temperature
from .fluids import Fluid, IdealGasMixture, P_ATM, Water

#: 0 degC in kelvin.
ZERO_CELSIUS = 273.15

#: ILLUSTRATIVE ASSUMPTION - default second-law (exergetic) efficiency [-] of
#: the heat-to-power conversion.  Not a measured value; replace it with a
#: figure appropriate to the technology and size under consideration.
DEFAULT_ETA_II_ILLUSTRATIVE = 0.40

#: ILLUSTRATIVE ASSUMPTION - default grid emission factor [kg CO2 / kWh] used
#: for the avoided-emission estimate.  Not data for any specific grid or year;
#: replace it with the factor of the grid the plant is connected to.
DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE = 0.40

#: Temperature-grade band edges [degC] after U.S. DOE (2008): low below 450 degF
#: (232 degC), medium 450-1200 degF (232-649 degC), high above 1200 degF (649 degC).
GRADE_LOW_MAX_C = 232.0
GRADE_MEDIUM_MAX_C = 649.0

_SORT_KEYS = {
    "electric": "electric_mwh",
    "exergy": "exergy_recoverable_kw",
    "heat": "heat_recoverable_kw",
}


def temperature_grade(t_celsius: float) -> str:
    """Temperature grade of a waste-heat source after U.S. DOE (2008).

    * ``"low"``    : T < 232 degC (450 degF)
    * ``"medium"`` : 232 degC <= T <= 649 degC (450-1200 degF)
    * ``"high"``   : T > 649 degC (1200 degF)

    The band edges themselves (232 and 649 degC) are assigned to "medium".
    """
    if t_celsius < GRADE_LOW_MAX_C:
        return "low"
    if t_celsius <= GRADE_MEDIUM_MAX_C:
        return "medium"
    return "high"


@dataclass(frozen=True)
class WasteHeatStream:
    """One waste-heat stream of the plant inventory.

    Parameters
    ----------
    name
        Stream label.
    fluid
        Fluid model (:class:`~whrpotential.fluids.IdealGasMixture`,
        :class:`~whrpotential.fluids.Water` or
        :class:`~whrpotential.fluids.ConstantCpFluid`).
    mass_flow
        Mass flow rate [kg/s].
    t_in
        Temperature at which the stream is available [K].
    t_min
        Minimum allowable outlet temperature [K], e.g. the acid dew-point
        limit of a flue gas or a process return-temperature limit.
    hours_per_year
        Operating hours per year [h/a], 0 ... 8784.
    eta_ii
        Optional stream-specific second-law efficiency [-] overriding the
        value passed to :func:`analyze_stream`.
    notes
        Free text carried through to reports.
    """

    name: str
    fluid: Fluid
    mass_flow: float
    t_in: float
    t_min: float
    hours_per_year: float = 8000.0
    eta_ii: float | None = None
    notes: str = ""

    def __post_init__(self) -> None:
        if not self.mass_flow >= 0.0:
            raise ValueError(f"{self.name}: mass_flow must be >= 0 kg/s.")
        if not (self.t_in > 0.0 and self.t_min > 0.0):
            raise ValueError(f"{self.name}: temperatures must be absolute (K) and positive.")
        if not 0.0 <= self.hours_per_year <= 8784.0:
            raise ValueError(f"{self.name}: hours_per_year must be within 0 ... 8784.")
        if self.eta_ii is not None and not 0.0 <= self.eta_ii <= 1.0:
            raise ValueError(f"{self.name}: eta_ii must be within 0 ... 1.")

    @classmethod
    def from_celsius(
        cls,
        name: str,
        fluid: Fluid,
        mass_flow: float,
        t_in_c: float,
        t_min_c: float,
        hours_per_year: float = 8000.0,
        eta_ii: float | None = None,
        notes: str = "",
    ) -> "WasteHeatStream":
        """Same as the constructor with temperatures in degC."""
        return cls(
            name=name,
            fluid=fluid,
            mass_flow=mass_flow,
            t_in=t_in_c + ZERO_CELSIUS,
            t_min=t_min_c + ZERO_CELSIUS,
            hours_per_year=hours_per_year,
            eta_ii=eta_ii,
            notes=notes,
        )


@dataclass(frozen=True)
class StreamResult:
    """Screening result of one stream.  Rates in kW, temperatures in K.

    Attributes
    ----------
    t_out
        Effective outlet temperature ``max(T_min, T0)``, limited to ``T_in`` [K].
    heat_recoverable_kw
        ``m [h(T_in) - h(T_out)]`` [kW].
    heat_content_kw
        ``m [h(T_in) - h(T0)]`` [kW]; sensible heat only for gas mixtures.
    exergy_content_kw
        Flow exergy rate relative to ``T0`` [kW].
    exergy_recoverable_kw
        Exergy released between ``T_in`` and ``T_out`` [kW].
    exergy_unrecovered_kw
        Exergy left in the stream at ``T_out`` [kW];
        ``exergy_content_kw = exergy_recoverable_kw + exergy_unrecovered_kw``.
    t_mean
        Thermodynamic mean temperature of the recoverable heat [K].
    carnot_factor_mean
        ``1 - T0 / T_m`` [-].
    carnot_factor_inlet
        ``1 - T0 / T_in`` [-] (upper bound of the mean factor).
    eta_ii
        Second-law efficiency applied [-].
    electric_kw
        ``eta_II * exergy_recoverable_kw`` [kW].
    first_law_efficiency
        Implied heat-to-power efficiency ``electric_kw / heat_recoverable_kw`` [-].
    heat_recoverable_mwh, electric_mwh
        Annual energies [MWh/a].
    co2_avoided_t
        Avoided emissions [t CO2 / a].
    water_dew_point
        Water dew point of a humid gas mixture at 101.325 kPa [K], else ``None``.
    rank
        Position in the ranked inventory (1 = best), 0 if not ranked.
    """

    name: str
    fluid_name: str
    grade: str
    mass_flow: float
    t_in: float
    t_min: float
    t_out: float
    t0: float
    heat_recoverable_kw: float
    heat_content_kw: float
    recovery_fraction: float
    exergy_content_kw: float
    exergy_recoverable_kw: float
    exergy_unrecovered_kw: float
    t_mean: float
    carnot_factor_mean: float
    carnot_factor_inlet: float
    eta_ii: float
    electric_kw: float
    first_law_efficiency: float
    hours_per_year: float
    heat_recoverable_mwh: float
    electric_mwh: float
    co2_avoided_t: float
    water_dew_point: float | None = None
    notes: tuple[str, ...] = field(default_factory=tuple)
    rank: int = 0

    @property
    def t_in_c(self) -> float:
        """Inlet temperature [degC]."""
        return self.t_in - ZERO_CELSIUS

    @property
    def t_out_c(self) -> float:
        """Effective outlet temperature [degC]."""
        return self.t_out - ZERO_CELSIUS

    @property
    def t_mean_c(self) -> float:
        """Thermodynamic mean temperature [degC]."""
        return self.t_mean - ZERO_CELSIUS


def analyze_stream(
    stream: WasteHeatStream,
    t0: float = 298.15,
    eta_ii: float = DEFAULT_ETA_II_ILLUSTRATIVE,
    grid_emission_factor: float = DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE,
) -> StreamResult:
    """Evaluate one stream (equations in the module docstring).

    Parameters
    ----------
    stream
        The stream to evaluate.
    t0
        Ambient / dead-state temperature [K].
    eta_ii
        Second-law efficiency of the conversion technology [-], used unless
        the stream carries its own ``eta_ii``.  The default is an
        illustrative assumption.
    grid_emission_factor
        Emission factor of the displaced grid electricity [kg CO2 / kWh].
        The default is an illustrative assumption.

    Raises
    ------
    ValueError
        If ``T_in < T0`` (the stream is not a heat source) or an input is out
        of range.
    """
    if not t0 > 0.0:
        raise ValueError("t0 must be an absolute temperature > 0 K.")
    if not 0.0 <= eta_ii <= 1.0:
        raise ValueError("eta_ii must be within 0 ... 1.")
    if grid_emission_factor < 0.0:
        raise ValueError("grid_emission_factor must be >= 0.")
    if stream.t_in < t0:
        raise ValueError(
            f"{stream.name}: inlet temperature {stream.t_in:.2f} K is below the ambient "
            f"temperature {t0:.2f} K; not a waste-heat source."
        )

    fluid = stream.fluid
    notes: list[str] = []
    t_in = stream.t_in
    t_out = stream.t_min
    if t_out < t0:
        t_out = t0
        notes.append("T_min below ambient; outlet limited to T0")
    if t_out > t_in:
        t_out = t_in
        notes.append("T_min above inlet temperature; nothing recoverable")

    m = stream.mass_flow
    h_in, h_out, h_0 = (float(fluid.h(t)) for t in (t_in, t_out, t0))
    s_in, s_out, s_0 = (float(fluid.s(t)) for t in (t_in, t_out, t0))

    q_rec = m * (h_in - h_out) / 1e3
    q_0 = m * (h_in - h_0) / 1e3
    ex_rec = m * ((h_in - h_out) - t0 * (s_in - s_out)) / 1e3
    ex_left = m * ((h_out - h_0) - t0 * (s_out - s_0)) / 1e3
    ex_0 = m * ((h_in - h_0) - t0 * (s_in - s_0)) / 1e3

    t_mean = mean_thermodynamic_temperature(fluid, t_in, t_out)
    eta = stream.eta_ii if stream.eta_ii is not None else eta_ii
    p_el = eta * ex_rec
    hours = stream.hours_per_year
    e_el = p_el * hours / 1e3

    dew_point = None
    if isinstance(fluid, IdealGasMixture):
        dew_point = fluid.water_dew_point(P_ATM)
        if dew_point is not None and t_out < dew_point:
            notes.append(
                f"outlet below water dew point ({dew_point - ZERO_CELSIUS:.0f} degC at 101.325 kPa); "
                "condensation and latent heat not modelled"
            )
    elif isinstance(fluid, Water) and fluid.t_sat is not None:
        if t_out < fluid.t_sat < t_in:
            notes.append(
                f"steam condenses at {fluid.t_sat - ZERO_CELSIUS:.0f} degC; latent heat included"
            )
    if stream.notes:
        notes.append(stream.notes)

    return StreamResult(
        name=stream.name,
        fluid_name=fluid.name,
        grade=temperature_grade(t_in - ZERO_CELSIUS),
        mass_flow=m,
        t_in=t_in,
        t_min=stream.t_min,
        t_out=t_out,
        t0=t0,
        heat_recoverable_kw=q_rec,
        heat_content_kw=q_0,
        recovery_fraction=q_rec / q_0 if q_0 > 0.0 else 0.0,
        exergy_content_kw=ex_0,
        exergy_recoverable_kw=ex_rec,
        exergy_unrecovered_kw=ex_left,
        t_mean=t_mean,
        carnot_factor_mean=carnot_factor(t_mean, t0),
        carnot_factor_inlet=carnot_factor(t_in, t0),
        eta_ii=eta,
        electric_kw=p_el,
        first_law_efficiency=p_el / q_rec if q_rec > 0.0 else 0.0,
        hours_per_year=hours,
        heat_recoverable_mwh=q_rec * hours / 1e3,
        electric_mwh=e_el,
        co2_avoided_t=e_el * grid_emission_factor,
        water_dew_point=dew_point,
        notes=tuple(notes),
    )


def analyze_inventory(
    streams: Iterable[WasteHeatStream],
    t0: float = 298.15,
    eta_ii: float = DEFAULT_ETA_II_ILLUSTRATIVE,
    grid_emission_factor: float = DEFAULT_GRID_EMISSION_FACTOR_ILLUSTRATIVE,
    sort_by: str = "electric",
) -> list[StreamResult]:
    """Evaluate all streams and return them ranked, best first.

    Parameters
    ----------
    streams
        The inventory.
    t0, eta_ii, grid_emission_factor
        See :func:`analyze_stream`.
    sort_by
        Ranking criterion: ``"electric"`` (annual electricity, MWh/a;
        default), ``"exergy"`` (recoverable exergy rate, kW) or ``"heat"``
        (recoverable heat rate, kW).

    Returns
    -------
    list of StreamResult
        Sorted in descending order of the criterion, with ``rank`` set from 1.
    """
    try:
        key = _SORT_KEYS[sort_by]
    except KeyError:
        raise ValueError(f"sort_by must be one of {sorted(_SORT_KEYS)}.") from None
    results = [analyze_stream(s, t0, eta_ii, grid_emission_factor) for s in streams]
    results.sort(key=lambda r: getattr(r, key), reverse=True)
    return [replace(r, rank=i) for i, r in enumerate(results, start=1)]


def totals(results: Sequence[StreamResult]) -> dict[str, float]:
    """Sum the additive quantities over an inventory.

    Returns a dict with ``heat_recoverable_kw``, ``heat_content_kw``,
    ``exergy_content_kw``, ``exergy_recoverable_kw``, ``electric_kw``,
    ``heat_recoverable_mwh``, ``electric_mwh`` and ``co2_avoided_t``.
    """
    keys = (
        "heat_recoverable_kw",
        "heat_content_kw",
        "exergy_content_kw",
        "exergy_recoverable_kw",
        "electric_kw",
        "heat_recoverable_mwh",
        "electric_mwh",
        "co2_avoided_t",
    )
    return {k: float(sum(getattr(r, k) for r in results)) for k in keys}
