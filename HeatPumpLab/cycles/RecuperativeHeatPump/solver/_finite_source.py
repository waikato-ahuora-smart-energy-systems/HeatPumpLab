"""Finite-flow heat source for recuperative cycles.

With ``T_source_out`` set, the source (water by default) is cooled from ``T_source_in`` to ``T_source_out`` in counter-flow,
first through the superheater and then through the evaporator. Its mass flow follows from the combined duty. The
suction pressure is the highest one at which both limits hold: the evaporator inlet temperature is at most
``Tref_evap_inlet`` (as for the isothermal source, so a pure fluid evaporates at ``Tref_evap_inlet``), and the
source-to-refrigerant approach is at least ``dTmin_evap``. The superheater outlet is fixed at ``T_source_in - dTmin_evap``, so its hot terminal approach equals ``dTmin_evap`` by
construction; the superheated vapour and the liquid source are both close to linear in duty between the dew point and
that terminal, so the pinch test covers the evaporator from its inlet to the dew point. With ``dT_superheat_max`` set, the
superheater outlet is instead at most that many kelvin above the dew point, which only widens its hot terminal approach.

With ``T_source_out`` None (the default) the legacy isothermal source and fixed evaporator inlet temperature apply.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ....components import Stream

if TYPE_CHECKING:
    from ...common import BaseHeatPump

__all__ = [
    "uses_finite_source",
    "finite_source_profile",
    "finite_source_inlet_offset",
    "finalise_finite_source",
]

SOURCE_PRESSURE = 0.5  # MPa, as for the legacy source streams
EVAPORATOR_DIVISIONS = 20
SUPERHEATER_DIVISIONS = 5


def uses_finite_source(hp: BaseHeatPump) -> bool:
    """Return whether the source is a finite stream with an outlet temperature."""
    return getattr(hp, "T_source_out", None) is not None


def _source_enthalpies(hp: BaseHeatPump) -> tuple[float, float]:
    cached = getattr(hp, "_finite_source_enthalpies", None)
    if cached is None:
        states = []
        for temperature in (hp.T_source_in, hp.T_source_out):
            s = Stream(name="source probe", fluid=hp.source, pp_instance="src")
            s.props_in_ab("PT", SOURCE_PRESSURE, temperature)
            states.append(s.enthalpy)
        cached = (states[0], states[1])
        hp._finite_source_enthalpies = cached
    return cached


def _refrigerant_temperature(template: Stream, enthalpy: float) -> float:
    s = Stream(name="evaporator probe", fluid=template.fluid, pp_instance=template.pp_instance,
               pressure=template.pressure, enthalpy=enthalpy, mass_flow=template.mass_flow)
    s.props_in_mPH()
    return float(s.temperature)


def finite_source_profile(hp: BaseHeatPump) -> tuple[float, float, list[tuple[float, float, float]]]:
    """Return (source mass flow, minimum internal approach, [(Q, T_source, T_refrigerant)]).

    Q runs from the evaporator inlet (cold end, facing the source outlet) to the superheater outlet. The source
    temperature is linear in its enthalpy between the two end states, which is exact to within 0.01 K for liquid
    water over 20 K (cp varies by under 0.1 %).
    """
    ref_in, ref_dew, ref_out = hp.evaporator.sink_in, hp.evaporator.sink_out, hp.evap_sup.sink_out
    m_ref = ref_in.mass_flow or 1.0
    h_src_in, h_src_out = _source_enthalpies(hp)
    duty = m_ref * (ref_out.enthalpy - ref_in.enthalpy)
    m_src = duty / (h_src_in - h_src_out)
    enthalpies = [ref_in.enthalpy + (ref_dew.enthalpy - ref_in.enthalpy) * k / EVAPORATOR_DIVISIONS
                  for k in range(EVAPORATOR_DIVISIONS + 1)]
    enthalpies += [ref_dew.enthalpy + (ref_out.enthalpy - ref_dew.enthalpy) * k / SUPERHEATER_DIVISIONS
                   for k in range(1, SUPERHEATER_DIVISIONS + 1)]
    known = {0: ref_in.temperature, EVAPORATOR_DIVISIONS: ref_dew.temperature, len(enthalpies) - 1: ref_out.temperature}
    profile = []
    for k, h in enumerate(enthalpies):
        t_ref = float(known[k]) if k in known else _refrigerant_temperature(ref_in, h)
        q = m_ref * (h - ref_in.enthalpy)
        fraction = q / duty if duty > 0 else 0.0
        t_src = hp.T_source_out + (hp.T_source_in - hp.T_source_out) * fraction
        profile.append((q, t_src, t_ref))
    internal = profile[:EVAPORATOR_DIVISIONS + 1]  # evaporator inlet to dew point
    minimum = min(t_src - t_ref for _, t_src, t_ref in internal)
    return m_src, minimum, profile


def finite_source_inlet_offset(hp: BaseHeatPump) -> float:
    """Positive when the refrigerant is too warm: the larger violation of the inlet cap and the source approach."""
    _, minimum, _ = finite_source_profile(hp)
    return max(hp.evaporator.sink_in.temperature - hp.Tref_evap_inlet, hp.dTmin_evap - minimum)


def finalise_finite_source(hp: BaseHeatPump) -> None:
    """Set the source states and mass flow on the superheater and evaporator after the cycle solve."""
    m_src, minimum, _ = finite_source_profile(hp)
    h_src_in, h_src_out = _source_enthalpies(hp)
    m_ref = hp.evaporator.sink_in.mass_flow or 1.0
    superheater_duty = m_ref * (hp.evap_sup.sink_out.enthalpy - hp.evaporator.sink_out.enthalpy)
    h_mid = h_src_in - superheater_duty / m_src
    hp.evap_sup.source_in.props_in_ab("PH", SOURCE_PRESSURE, h_src_in, mass_flow=m_src)
    hp.evap_sup.source_out.props_in_ab("PH", SOURCE_PRESSURE, h_mid, mass_flow=m_src)
    hp.evaporator.source_in.props_in_ab("PH", SOURCE_PRESSURE, h_mid, mass_flow=m_src)
    hp.evaporator.source_out.props_in_ab("PH", SOURCE_PRESSURE, h_src_out, mass_flow=m_src)
    for exchanger in (hp.evap_sup, hp.evaporator):
        exchanger.delta_entropy_src = abs(exchanger.source_in.entropy - exchanger.source_out.entropy) * m_src
    hp.m_source = m_src
    hp.evap_min_approach = minimum
