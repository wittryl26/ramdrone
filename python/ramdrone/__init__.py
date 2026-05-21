"""Ram-drone model-based-design library (Python port).

Modules
-------
params         - Single source of truth for all inputs.
atmosphere     - Atmospheric properties at altitude.
geometry       - Wetted areas, slant lengths, reference areas.
aerodynamics   - Drag breakdown vs. Mach.
propulsion     - Thrust -> power -> fuel flow via SFC.
mission        - Cruise design point.
"""

from .params import ramdrone_params, Params
from .atmosphere import atmosphere_model, Atmosphere
from .geometry import geometry_model, Geometry
from .aerodynamics import aerodynamics_model, Aero
from .propulsion import propulsion_model, Propulsion
from .thrust import thrust_model, Thrust
from .engine import engine_state, EngineState, inlet_recovery
from .stability import stability_state, StabilityState
from .envelope import feasibility_envelope, Envelope, REGIMES
from .matching import (
    mass_flow_match, MatchingState, inlet_recovery_gaussian,
    design_throat_schedule,
)
from .compressibility import (
    compressibility_state, CompressibilityState,
    stability_curve, StabilityCurve,
    mach_from_area_ratio, mach_distribution, normal_shock,
)
from .solver import (
    feasibility_objective, FeasibilityScore,
    solve_throat_area, ThroatScan,
)
from .inverse import (
    inverse_design, apply_inverse_design,
    DesignTargets, InverseDesign,
)
from .inlets import (
    oblique_shock, oblique_beta, theta_max,
    mixed_compression_inlet, design_optimum_ramps, inlet_recovery_curve,
    InletDesign,
)
from .mass import mass_breakdown, MassBreakdown
from .design_space import (
    generate_population, vector_to_params as design_vector_to_params,
    Candidate, DesignPopulation, HardConstraints, SamplingBounds,
    DESIGN_NAMES,
)
from .pareto import (
    pareto_front, cluster_designs, ClusterReport, CLUSTER_LEGEND,
)
from .closure import (
    closure_state, closure_residual_summary,
    ClosureState, ClosureLimits,
)
from .geometry_basis import (
    BasisGeometry, STATION_FRACTIONS, STATION_NAMES,
    from_seed as basis_from_seed, smoothness_score, tuned_seed, tuned_seed_v2, tuned_seed_v3,
)
from .capture import (
    CaptureModel, capture_fraction, phi_capture, A_capture, A_spill,
    spillage_drag_N, beta_bypass, split_area,
    M_start_from_sigma, sigma_comp_from_ramps,
    eta_bypass_from_geometry, calibrate_capture,
)
from .geometry_solver import (
    ParetoTarget, InverseWeights, InverseSolution, InverseEval,
    forward_eval, solve_from_pareto, decode as decode_basis_vector,
    DESIGN_BOUNDS as BASIS_DESIGN_BOUNDS,
)
from .system_solver import (
    SystemState, ResidualReport, LMResult, SweepResult,
    STATE_NAMES, STATE_BOUNDS,
    unpack as unpack_state, project_bounds,
    system_residuals, solve_lm, pareto_sweep,
)
from .segments import (
    segment_state, segment_sweep, SegmentState, CombustorLimits,
    SEGMENT_FRACTIONS, STATION_X_FRAC, STATION_LABELS,
)
from .internals import (
    internal_layout, InternalLayout, Component, MaterialProps,
)
from .thermal import (
    thermal_state, ThermalState, WallMaterial, ThermalLimits,
)
from .thermal_zones import (
    HeatBudget, ZoneThermalLimits, heat_budget,
)
from .closure_audit import (
    PowerBalance, MassFlowClosure, DragAudit, ClosureReport,
    power_balance, mass_flow_closure, drag_audit,
    closure_report, closure_sweep,
)
from .cowl import (
    CowlSchedule, CowlState, solve_cowl, cowl_sweep,
    A_throat_downstream_min, A_capture_geom, psi_choke,
    beta_profile, beta_envelope_M,
)
from .vehicle import (
    VehicleSystem, VehicleSnapshot,
    GeometryIO, PropulsionIO, FuelIO, ThermalIO, StructureIO, StabilityIO,
    geometry_module, propulsion_module, fuel_module,
    thermal_module, structure_module, stability_module,
)
from .sweeps import (
    mach_grid, run_all_sweeps, SweepBundle,
    sweep_A_thrust_corridor, sweep_B_choking, sweep_C_thermal,
    sweep_D_combustion, sweep_E_mixing, sweep_F_stability,
    sweep_G_full_system, sweep_H_high_mach_cruise, sweep_I_rocket_boost,
)
from .optimize import (
    optimise_design, evaluate_design,
    Weights, ObjectiveBreakdown, OptimResult,
    vector_to_params, default_bounds, DESIGN_VAR_NAMES,
)
from .dynamics import accelerate, Trajectory
from .mission import mission_model, Mission
from .cp_model import (
    FinSet, CPContribution, CPState,
    body_contribution, inlet_contribution, inlet_subcontribs,
    fin_contribution, base_contribution,
    cg_position, cp_state, cp_sweep,
    TrimPoint, ControlPoint, trim_state, control_state, trim_sweep,
)
from .dyn_stability import (
    DampingDerivs, LongModes, InletCoupling,
    damping_derivs, longitudinal_modes, inlet_shock_coupling, dynamics_sweep,
)
from .state_model import (
    State6DOF, Controls, Forces, TrimCache,
    build_trim_cache, forces_and_moments, derivatives,
    linearize, step_rk4, simulate,
)

__all__ = [
    "ramdrone_params", "Params",
    "atmosphere_model", "Atmosphere",
    "geometry_model", "Geometry",
    "aerodynamics_model", "Aero",
    "propulsion_model", "Propulsion",
    "thrust_model", "Thrust",
    "engine_state", "EngineState", "inlet_recovery",
    "stability_state", "StabilityState",
    "feasibility_envelope", "Envelope", "REGIMES",
    "mass_flow_match", "MatchingState", "inlet_recovery_gaussian",
    "design_throat_schedule",
    "compressibility_state", "CompressibilityState",
    "stability_curve", "StabilityCurve",
    "mach_from_area_ratio", "mach_distribution", "normal_shock",
    "feasibility_objective", "FeasibilityScore",
    "solve_throat_area", "ThroatScan",
    "inverse_design", "apply_inverse_design",
    "DesignTargets", "InverseDesign",
    "oblique_shock", "oblique_beta", "theta_max",
    "mixed_compression_inlet", "design_optimum_ramps", "inlet_recovery_curve",
    "InletDesign",
    "mass_breakdown", "MassBreakdown",
    "generate_population", "design_vector_to_params",
    "Candidate", "DesignPopulation", "HardConstraints", "SamplingBounds",
    "DESIGN_NAMES",
    "pareto_front", "cluster_designs", "ClusterReport", "CLUSTER_LEGEND",
    "closure_state", "closure_residual_summary",
    "ClosureState", "ClosureLimits",
    "BasisGeometry", "STATION_FRACTIONS", "STATION_NAMES",
    "basis_from_seed", "smoothness_score", "tuned_seed", "tuned_seed_v2", "tuned_seed_v3",
    "CaptureModel", "capture_fraction", "phi_capture",
    "A_capture", "A_spill", "spillage_drag_N",
    "beta_bypass", "split_area",
    "M_start_from_sigma", "sigma_comp_from_ramps",
    "eta_bypass_from_geometry", "calibrate_capture",
    "ParetoTarget", "InverseWeights", "InverseSolution", "InverseEval",
    "forward_eval", "solve_from_pareto", "decode_basis_vector",
    "BASIS_DESIGN_BOUNDS",
    "SystemState", "ResidualReport", "LMResult", "SweepResult",
    "STATE_NAMES", "STATE_BOUNDS",
    "unpack_state", "project_bounds",
    "system_residuals", "solve_lm", "pareto_sweep",
    "segment_state", "segment_sweep", "SegmentState", "CombustorLimits",
    "SEGMENT_FRACTIONS", "STATION_X_FRAC", "STATION_LABELS",
    "internal_layout", "InternalLayout", "Component", "MaterialProps",
    "thermal_state", "ThermalState", "WallMaterial", "ThermalLimits",
    "HeatBudget", "ZoneThermalLimits", "heat_budget",
    "PowerBalance", "MassFlowClosure", "DragAudit", "ClosureReport",
    "power_balance", "mass_flow_closure", "drag_audit",
    "closure_report", "closure_sweep",
    "CowlSchedule", "CowlState", "solve_cowl", "cowl_sweep",
    "A_throat_downstream_min", "A_capture_geom", "psi_choke",
    "beta_profile", "beta_envelope_M",
    "VehicleSystem", "VehicleSnapshot",
    "GeometryIO", "PropulsionIO", "FuelIO",
    "ThermalIO", "StructureIO", "StabilityIO",
    "geometry_module", "propulsion_module", "fuel_module",
    "thermal_module", "structure_module", "stability_module",
    "mach_grid", "run_all_sweeps", "SweepBundle",
    "sweep_A_thrust_corridor", "sweep_B_choking", "sweep_C_thermal",
    "sweep_D_combustion", "sweep_E_mixing", "sweep_F_stability",
    "sweep_G_full_system", "sweep_H_high_mach_cruise", "sweep_I_rocket_boost",
    "optimise_design", "evaluate_design",
    "Weights", "ObjectiveBreakdown", "OptimResult",
    "vector_to_params", "default_bounds", "DESIGN_VAR_NAMES",
    "accelerate", "Trajectory",
    "mission_model", "Mission",
]
