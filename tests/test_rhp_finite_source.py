"""Finite-flow heat source for the recuperative heat pump (T_source_out)."""

import pytest

from HeatPumpLab.cycles.RecuperativeHeatPump.solver._finite_source import finite_source_profile

FINITE = {"T_source_out": 15.0, "dTmin_evap": 5.0}
DESIGN = {"T_air_tar": 150.0, "dT_rhx1_cold": 0.0, "dT_rhx2_cold": 40.0, "comp2_power_frac": 0.5}


def _evaporator_duty(hp):
    return sum(e.duty for e in hp.evaporators)


def test_default_keeps_isothermal_source(solve_recuperative_case, assert_successful_cycle):
    hp = solve_recuperative_case("Propane", **DESIGN)
    assert_successful_cycle(hp)
    assert hp.get_report()["T_source_out"] is None
    assert hp.evaporator.sink_in.temperature == pytest.approx(hp.Tref_evap_inlet, abs=0.1)
    assert hp.evaporator.source_in.mass_flow == pytest.approx(1e6)


def test_pure_fluid_evaporates_at_the_inlet_cap(solve_recuperative_case):
    hp = solve_recuperative_case("Propane", **DESIGN, **FINITE)
    assert hp.converged, hp.solve_error
    # Inlet cap (10 C) and cold-end approach to the 15 C source outlet (5 K) bind together.
    assert hp.evaporator.sink_in.temperature == pytest.approx(hp.Tref_evap_inlet, abs=0.1)
    assert hp.evaporator.sink_out.temperature == pytest.approx(hp.Tref_evap_inlet, abs=0.1)
    assert hp.evap_sup.sink_out.temperature == pytest.approx(35.0, abs=1e-6)
    assert hp.evap_min_approach == pytest.approx(5.0, abs=0.1)
    # Source in series: superheater first, then the evaporator, from 40 to 15 C.
    assert hp.evap_sup.source_in.temperature == pytest.approx(40.0, abs=1e-6)
    assert hp.evaporator.source_in.temperature == pytest.approx(hp.evap_sup.source_out.temperature, abs=1e-9)
    assert hp.evaporator.source_out.temperature == pytest.approx(15.0, abs=1e-6)
    m = hp.m_source
    source_duty = m * (hp.evap_sup.source_in.enthalpy - hp.evaporator.source_out.enthalpy)
    assert source_duty == pytest.approx(_evaporator_duty(hp), rel=1e-6)
    report = hp.get_report()
    assert report["m_source"] == pytest.approx(m)
    assert report["T_evap_inlet_actual"] == pytest.approx(hp.evaporator.sink_in.temperature)


def test_pure_fluid_cycle_matches_the_isothermal_source(solve_recuperative_case):
    legacy = solve_recuperative_case("Propane", **DESIGN)
    finite = solve_recuperative_case("Propane", **DESIGN, **FINITE)
    assert finite.converged and legacy.converged
    # Same refrigerant states: only the source side differs.
    assert finite.COP == pytest.approx(legacy.COP, rel=1e-6)
    assert finite.comp_discharge.pressure == pytest.approx(legacy.comp_discharge.pressure, rel=1e-6)


def test_zeotrope_approach_is_never_below_the_minimum(solve_recuperative_case):
    hp = solve_recuperative_case("Propane;Pentane|0.5;0.5|mass", **DESIGN, **FINITE)
    assert hp.converged, hp.solve_error
    _, minimum, profile = finite_source_profile(hp)
    # Both limits hold and at least one binds.
    assert minimum >= 5.0 - 0.1
    assert hp.evaporator.sink_in.temperature <= hp.Tref_evap_inlet + 0.1
    assert (abs(minimum - 5.0) <= 0.1 or abs(hp.evaporator.sink_in.temperature - hp.Tref_evap_inlet) <= 0.1
            or hp.evaporator.sink_out.temperature >= hp.evap_sup.sink_out.temperature - 0.1)
    assert min(t_src - t_ref for _, t_src, t_ref in profile) >= 5.0 - 0.1
    # The glide lifts the dew point above the pure-fluid evaporating temperature.
    assert hp.evaporator.sink_out.temperature > hp.Tref_evap_inlet + 5.0


def test_glide_wider_than_the_source_is_limited_by_the_approach(solve_recuperative_case):
    # A glide wider than the 25 K source glide: the approach limits the suction pressure.
    hp = solve_recuperative_case("Propane;Pentane|0.3;0.7|mass", **DESIGN, **FINITE)
    assert hp.converged, hp.solve_error
    assert hp.evap_min_approach >= 5.0 - 0.1


@pytest.mark.parametrize("outlet", [40.0, 45.0])
def test_source_outlet_must_be_below_inlet(hpl, base_rhp_args, outlet):
    hp = hpl.RecuperativeHP(**(base_rhp_args | DESIGN | {"refrigerant": "Propane", "T_source_out": outlet}))
    assert not hp.feasible


def test_superheat_cap_limits_the_superheater_outlet(solve_recuperative_case):
    hp = solve_recuperative_case("Propane", **DESIGN, **FINITE, dT_superheat_max=10.0)
    assert hp.converged, hp.solve_error
    # Pure fluid: dew point at the 10 C inlet cap, so the outlet is 20 C rather than 35 C.
    assert hp.evap_sup.sink_out.temperature == pytest.approx(hp.evaporator.sink_out.temperature + 10.0, abs=1e-6)
    assert hp.evap_sup.sink_out.temperature < 35.0 - 1.0
    assert hp.evap_min_approach >= 5.0 - 0.1


def test_superheat_cap_follows_a_zeotrope_dew_point(solve_recuperative_case):
    uncapped = solve_recuperative_case("Propane;Pentane|0.5;0.5|mass", **DESIGN, **FINITE)
    capped = solve_recuperative_case("Propane;Pentane|0.5;0.5|mass", **DESIGN, **FINITE, dT_superheat_max=5.0)
    assert uncapped.converged and capped.converged, capped.solve_error
    superheat = capped.evap_sup.sink_out.temperature - capped.evaporator.sink_out.temperature
    assert superheat == pytest.approx(min(5.0, 35.0 - capped.evaporator.sink_out.temperature), abs=1e-6)
    assert capped.evap_min_approach >= 5.0 - 0.1
