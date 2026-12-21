"""High-level Recuperative Heat Pump cycle definition."""

from ...components import (
    Compressor,
    CustomRelationship,
    Evaporator,
    ExpansionValve,
    GasCooler,
    PlateHeatExchanger,
    SetRelationship,
    Stream,
)
from ..common.charge import ChargeEstimate, estimate_rhp_charge
from ..common.heatPump import BaseHeatPump

from .rhp_helpers import set_rhp_model
from ._refrigerant import normalise_refrigerant_input
from .solver import solve_heat_pump_cycle
from .utils import (
    analyse_RHP_case,
    get_RHP_case_list_to_solve,
    get_unsolved_RHP_case_list_to_resolve,
)


def _superheat_margin(stream) -> float | None:
    """Return T minus the dew temperature at the stream pressure, in K.

    Negative inside the two-phase region. Above the critical pressure the
    stream's pseudo-saturation temperature (at critical density) is used, which
    keeps the margin continuous. None when the property call fails.
    """
    try:
        margin = float(stream.temperature) - float(stream.get_Tsat(1.0))
    except Exception:
        return None
    return margin if margin == margin and abs(margin) != float("inf") else None


class RecuperativeHP(BaseHeatPump):
    """Transcritical recuperative heat pump comprised of cascaded components."""

    ANAYLSE_CASE_FN = analyse_RHP_case
    CASE_LIST_FN = get_RHP_case_list_to_solve
    UNSOLVED_CASE_LIST_FN = get_unsolved_RHP_case_list_to_resolve

    n_comp: float = 2
    comp_PR_uniform: float = False
    comp1_power_frac: float = 1.0
    comp2_power_frac: float = 0.0
    comp3_power_frac: float = 0.0

    dT_rhx1_cold: float = 0.0
    dT_rhx2_cold: float = 0.0
    dT_rhx3_cold: float = 0.0

    comp1: Compressor
    comp2: Compressor
    comp3: Compressor

    rhx1: PlateHeatExchanger
    rhx2: PlateHeatExchanger
    rhx3: PlateHeatExchanger

    gas_cooler1: GasCooler
    gas_cooler2: GasCooler
    gas_cooler3: GasCooler
    gas_cooler4: GasCooler

    ihx: PlateHeatExchanger
    exp_valve: ExpansionValve
    evaporator: Evaporator
    evap_sup: PlateHeatExchanger

    set_P_ints: CustomRelationship
    set_rhx1_dT_cold: SetRelationship
    set_gc2_hot_out: SetRelationship
    set_rhx2_dT_cold: SetRelationship
    set_gc3_hot_out: SetRelationship
    set_rhx3_dT_cold: SetRelationship
    set_gc4_hot_out: SetRelationship

    comp_discharge: Stream

    def __init__(self, **d_args):
        """Construct the heat pump, applying provided design parameters."""
        d_args = dict(d_args)
        if "refrigerant" in d_args:
            d_args["refrigerant"] = normalise_refrigerant_input(
                d_args["refrigerant"]
            ).format()
        self.args = d_args
        for key, value in d_args.items():
            setattr(self, key, value)

        set_rhp_model(self)

    def solve(self) -> "RecuperativeHP":
        """Solve the configured heat pump cycle and return ``self``."""
        if self.feasible:
            solve_heat_pump_cycle(self)
        return self

    def estimate_charge(self, **kwargs) -> ChargeEstimate:
        """Screening range for the refrigerant charge; see ``cycles/common/charge.py``."""
        return estimate_rhp_charge(self, **kwargs)

    def get_model_parameters(self) -> dict[str, float | bool]:
        """Return a snapshot of decision variables defining the configuration."""
        return {
            "refrigerant": self.refrigerant,
            "refrigerant_component_count": normalise_refrigerant_input(
                self.refrigerant
            ).component_count,
            "dT_GC_min_tar": self.dT_GC_min_tar,
            "T_air_tar": self.T_air_tar,
            "T_air_inlet": self.T_air_inlet,
            "T_source_in": self.T_source_in,
            "n_comp": self.n_comp,
            "dT_rhx1_cold": self.dT_rhx1_cold,
            "dT_rhx2_cold": self.dT_rhx2_cold,
            "dT_rhx3_cold": self.dT_rhx3_cold,
            "comp2_power_frac": self.comp2_power_frac,
            "comp3_power_frac": self.comp3_power_frac,
            "comp_PR_uniform": self.comp_PR_uniform,
        }

    def get_report(self, dt=0) -> dict[str, float | bool]:
        """Collect key performance indicators for reporting and export."""
        self.output = {
            # Headline results
            "cycle_type": self.cycle_type,
            "COP": self.COP,
            "SEC": self.SEC,
            "VHC": self.VHC,
            "eDTL": self.eDTL,
            "SLE": self.SLE,
            "dQ_per_dW": self.dQdW,
            "LMTD_gcs": self.LMTD_gcs,
            "metric_errors": getattr(self, "metric_errors", {}),
            "numerical_retries": getattr(self, "numerical_retries", []),
            "solve_error": getattr(self, "solve_error", None),
            "solve_failure_kind": getattr(self, "solve_failure_kind", None),
            "solve_error_stage": getattr(self, "solve_error_stage", None),
            "property_failure_context": getattr(self, "property_failure_context", None),
            "Pmax": self.comp_discharge.pressure * 1000,
            "gc_pinch_active": getattr(self, "gc_pinch_active", None),
            "gc_minimum_approach": getattr(self, "gc_minimum_approach", None),
            "gc_approaches": list(getattr(self, "gc_approaches", []) or []),
            "converged": self.converged,
            # Parameters
            "refrigerant": self.refrigerant,
            "refrigerant_component_count": normalise_refrigerant_input(
                self.refrigerant
            ).component_count,
            "n_comp": self.n_comp,
            "T_source_in": self.T_source_in,
            "dT_GC_min_tar": self.dT_GC_min_tar,
            "T_air_inlet": self.T_air_inlet,
            "T_air_tar": self.T_air_tar,
            "comp_PR_uniform": self.comp_PR_uniform,
            "Tref_evap_inlet": self.Tref_evap_inlet,
            "T_source_out": getattr(self, "T_source_out", None),
            "dTmin_evap": getattr(self, "dTmin_evap", None),
            "m_source": getattr(self, "m_source", None),
            "evap_min_approach": getattr(self, "evap_min_approach", None),
            "T_evap_inlet_actual": self.evaporator.sink_in.temperature,
            "dTmin_rhx": self.dTmin_rhx,
            "ihx_on": self.ihx_on,
            "comp_model_index": self.comp_model_index,
            "motor_eff": self.motor_eff,
            "sink": self.sink,
            "source": self.source,
            # Optmisation variables
            "dT_rhx1_cold": self.dT_rhx1_cold,
            "dT_rhx2_cold": self.dT_rhx2_cold,
            "dT_rhx3_cold": self.dT_rhx3_cold,
            "dT_rhx_cold_sum": self.dT_rhx1_cold
            + self.dT_rhx2_cold
            + self.dT_rhx3_cold,
            "comp1_power_frac": self.comp1_power_frac,
            "comp2_power_frac": self.comp2_power_frac,
            "comp3_power_frac": self.comp3_power_frac,
            "dT_gc_out_min_offset": self.dT_gc_out_min_offset,
            # Additional results
            "T_comp_discharge": self.comp_discharge.temperature,
            "T_gc_out": self.T_gc_out,
            "Tref_evap_outlet": self.Tref_evap_outlet,
            "P_evap_sink_in": self.evaporator.sink_in.pressure * 1000,
            "Comp_1_P_out": self.comp1.flow_out.pressure * 1000,
            "Comp_2_P_out": self.comp2.flow_out.pressure * 1000
            if self.n_comp > 1
            else self.comp_discharge.pressure * 1000,
            "Comp_3_P_out": self.comp_discharge.pressure * 1000,
            "PR_1": self.comp1.pressure_ratio,
            "PR_2": self.comp2.pressure_ratio if self.n_comp > 1 else 1.0,
            "PR_3": self.comp3.pressure_ratio if self.n_comp > 2 else 1.0,
            "Overall_PR": self.comp_discharge.pressure
            / self.evaporator.sink_in.pressure,
            "Comp_1_T_out": self.comp1.flow_out.temperature,
            "Comp_2_T_out": self.comp2.flow_out.temperature
            if self.n_comp > 1
            else self.comp_discharge.temperature,
            "Comp_3_T_out": self.comp_discharge.temperature,
            "n_is_1": self.comp1.isentropic_eff,
            "n_is_2": self.comp2.isentropic_eff if self.n_comp > 1 else 1.0,
            "n_is_3": self.comp3.isentropic_eff if self.n_comp > 2 else 1.0,
            "n_vol_1": self.comp1.volume_eff,
            "n_vol_2": self.comp2.volume_eff if self.n_comp > 1 else 1.0,
            "n_vol_3": self.comp3.volume_eff if self.n_comp > 2 else 1.0,
            "Solve time": dt,
        }
        for stage, compressor in enumerate(self.compressors, start=1):
            for end, stream in (("in", compressor.flow_in), ("out", compressor.flow_out)):
                self.output[f"Comp_{stage}_q_refprop_{end}"] = stream.refprop_quality
                self.output[f"Comp_{stage}_phase_{end}"] = stream.phase
                self.output[f"Comp_{stage}_dT_sh_{end}"] = _superheat_margin(stream)
        return self.output

    def get_components_sets_to_graph(self) -> list:
        """Return component groupings used by the graphing utilities."""
        cycle_ls: list[list[str, str]]
        sink_ls: list[list[str, str]]

        cycle_ls = [
            ["self.ihx", "source"],
            ["self.exp_valve", "siso"],
            ["self.evaporator", "sink"],
            ["self.evap_sup", "sink"],
            ["self.ihx", "sink"],
            ["self.rhx1", "sink"],
            ["self.comp1", "siso"],
            ["self.rhx2", "sink"],
            ["self.comp2", "siso"],
            ["self.rhx3", "sink"],
            ["self.comp3", "siso"],
            ["self.gas_cooler4", "source"],
            ["self.rhx3", "source"],
            ["self.gas_cooler3", "source"],
            ["self.rhx2", "source"],
            ["self.gas_cooler2", "source"],
            ["self.rhx1", "source"],
            ["self.gas_cooler1", "source"],
        ]

        sink_ls = [
            ["self.gas_cooler4", "sink"],
            ["self.gas_cooler3", "sink"],
            ["self.gas_cooler2", "sink"],
            ["self.gas_cooler1", "sink"],
        ]

        return [self._get_component_objs_for_graphing(ls) for ls in [cycle_ls, sink_ls]]

    def _get_component_objs_for_graphing(self, ls: list) -> list:
        """Resolve the component instances that should be rendered for a graph."""
        obj_ls: list = []
        obj_id: list[str, str]
        obj_name: str
        att_name: str
        component: object

        for obj_id in ls:
            obj_name, att_name = obj_id[0].split(".")
            if hasattr(locals()[obj_name], att_name):
                component = getattr(locals()[obj_name], att_name)
                if component.converged:
                    obj_ls.append([component, obj_id[1]])
        return obj_ls
