"""Evaporator and suction-pressure alignment for recuperative cycles."""

from __future__ import annotations

from typing import TYPE_CHECKING

from ...common import CycleFailure
from ._discharge_pressure import solve_at_minimum_discharge_pressure
from ._finite_source import finite_source_inlet_offset, uses_finite_source

if TYPE_CHECKING:
    from ...common import BaseHeatPump

__all__ = [
    "align_evaporator_inlet_temperature",
    "evaporator_inlet_temperature_offset",
    "validate_initial_evaporator_outlet",
]


def evaporator_inlet_temperature_offset(hp: BaseHeatPump) -> float:
    """Return how far the refrigerant is above its limit; positive means lower the suction pressure.

    Isothermal source: simulated minus maximum evaporator inlet temperature. Finite source: dTmin_evap minus the
    minimum internal source-to-refrigerant approach.
    """
    if uses_finite_source(hp):
        return finite_source_inlet_offset(hp)
    return hp.evaporator.sink_in.temperature - hp.Tref_evap_inlet


def validate_initial_evaporator_outlet(hp: BaseHeatPump) -> CycleFailure | None:
    """Validate an explicitly supplied evaporator outlet against the superheater."""
    return _superheater_reversal_failure(hp, hp.Tref_evap_outlet)


def align_evaporator_inlet_temperature(hp: BaseHeatPump) -> CycleFailure | None:
    """Maximise suction pressure without exceeding the evaporator inlet target."""
    if uses_finite_source(hp):
        return _align_to_finite_source(hp)
    tolerance = _alignment_tolerance(hp)
    maximum_temperature = _maximum_evaporator_outlet_temperature(hp)
    maximum_feasible_temperature = (
        maximum_temperature - tolerance
        if maximum_temperature is not None
        else None
    )
    for _ in range(25):
        offset = evaporator_inlet_temperature_offset(hp)
        if abs(offset) <= tolerance:
            hp.Tref_evap_outlet = hp.evaporator.sink_out.temperature
            return None
        if (
            offset < 0.0
            and maximum_feasible_temperature is not None
            and hp.evaporator.sink_out.temperature
            >= maximum_feasible_temperature - tolerance
        ):
            hp.Tref_evap_outlet = hp.evaporator.sink_out.temperature
            return None

        proposed_temperature = hp.evaporator.sink_out.temperature - offset
        if maximum_feasible_temperature is not None:
            proposed_temperature = min(
                proposed_temperature,
                maximum_feasible_temperature,
            )
        failure = _superheater_reversal_failure(hp, proposed_temperature)
        if failure is not None:
            return failure

        hp.evaporator.sink_out.props_in_ab("TQ", proposed_temperature, 1.0)
        hp.Tref_evap_outlet = hp.evaporator.sink_out.temperature
        hp.comp_discharge.pressure_bnds = None
        failure = solve_at_minimum_discharge_pressure(hp)
        if failure is not None:
            return failure

    return CycleFailure(
        "Evaporator inlet temperature correction failed to converge.",
        {},
    )


def _align_to_finite_source(hp: BaseHeatPump) -> CycleFailure | None:
    """Secant search on the dew temperature for the finite-source pinch (offset zero), capped by the superheater."""
    tolerance = _alignment_tolerance(hp)
    superheat_cap = getattr(hp, "dT_superheat_max", None)
    if superheat_cap is not None:  # the superheater outlet follows the dew point; its ceiling is the source limit
        maximum_temperature = hp.T_source_in - hp.dTmin_evap
    else:
        maximum_temperature = _maximum_evaporator_outlet_temperature(hp)
    maximum_feasible_temperature = (
        maximum_temperature - tolerance if maximum_temperature is not None else None
    )
    previous = None
    for _ in range(25):
        temperature = hp.evaporator.sink_out.temperature
        offset = evaporator_inlet_temperature_offset(hp)
        if abs(offset) <= tolerance:
            hp.Tref_evap_outlet = temperature
            return None
        if (
            offset < 0.0
            and maximum_feasible_temperature is not None
            and temperature >= maximum_feasible_temperature - tolerance
        ):
            hp.Tref_evap_outlet = temperature
            return None
        step = -offset
        if previous is not None and previous[1] != offset:
            secant = -offset * (temperature - previous[0]) / (offset - previous[1])
            if 0.0 < secant / step < 5.0:  # same direction and not wild: accept the secant step
                step = secant
        previous = (temperature, offset)
        proposed_temperature = temperature + max(-20.0, min(20.0, step))
        if maximum_feasible_temperature is not None:
            proposed_temperature = min(proposed_temperature, maximum_feasible_temperature)
        if superheat_cap is None:
            failure = _superheater_reversal_failure(hp, proposed_temperature)
            if failure is not None:
                return failure
        hp.evaporator.sink_out.props_in_ab("TQ", proposed_temperature, 1.0)
        hp.Tref_evap_outlet = hp.evaporator.sink_out.temperature
        if superheat_cap is not None:
            hp.evap_sup.sink_out.props_in_ab(
                "PT",
                hp.evaporator.sink_out.pressure,
                min(maximum_temperature, hp.evaporator.sink_out.temperature + float(superheat_cap)),
            )
        hp.comp_discharge.pressure_bnds = None
        failure = solve_at_minimum_discharge_pressure(hp)
        if failure is not None:
            return failure

    return CycleFailure(
        "Evaporator approach to the finite source failed to converge.",
        {},
    )


def _superheater_reversal_failure(
    hp: BaseHeatPump,
    evaporator_outlet_temperature: float,
) -> CycleFailure | None:
    maximum_temperature = _maximum_evaporator_outlet_temperature(hp)
    if maximum_temperature is None:
        return None
    violation = max(0.0, evaporator_outlet_temperature - maximum_temperature)
    if violation <= _alignment_tolerance(hp):
        return None
    return CycleFailure(
        "Evaporator outlet temperature would reverse superheater heat transfer.",
        {"superheater_temperature_reversal": violation},
    )


def _maximum_evaporator_outlet_temperature(hp: BaseHeatPump) -> float | None:
    try:
        return float(hp.evap_sup.sink_out.temperature)
    except AttributeError:
        return None


def _alignment_tolerance(hp: BaseHeatPump) -> float:
    return max(hp.tol, 1e-4)
