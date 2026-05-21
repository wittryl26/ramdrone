"""Tier 16b — `VehicleSystem` orchestrator with explicit interface contracts.

Six modules, each with strict typed I/O:

    Geometry    -> Propulsion, Thermal, Structure
    Propulsion  -> Fuel, Thermal, Stability
    Fuel        -> Structure, Stability
    Thermal     -> Structure, Propulsion (limits)
    Structure   -> Stability, Solver
    Stability   -> Solver acceptance/rejection

Each module is a pure function `module(io: ModuleInputs) -> ModuleOutputs`.
The top-level `VehicleSystem.evaluate(M_inf)` runs them in dependency
order and returns a `VehicleSnapshot` containing every output plus a
flat `R_system` residual vector that the LM solver consumes.
"""
from dataclasses import dataclass, field

import numpy as np

from .atmosphere import atmosphere_model
from .capture import CaptureModel
from .geometry_basis import BasisGeometry
from .internals import InternalLayout, MaterialProps, internal_layout
from .params import Params
from .segments import (CombustorLimits, SegmentState, SEGMENT_FRACTIONS,
                       segment_state)
from .stability import stability_state
from .thermal import (ThermalLimits, ThermalState, WallMaterial, thermal_state)
from .thermal_zones import HeatBudget, ZoneThermalLimits, heat_budget
from .cowl import CowlSchedule, CowlState, solve_cowl


# ===========================================================================
#                      INTERFACE DATACLASSES (CONTRACTS)
# ===========================================================================
@dataclass
class GeometryIO:
    bg:           BasisGeometry
    L_total_m:    float
    A_capture_m2: float
    A_throat_m2:  float
    A_exit_m2:    float
    R_nose_m:     float            # local radius at the nose (heating!)
    volume_total_m3: float
    curvature_max_per_m: float


@dataclass
class PropulsionIO:
    seg:           SegmentState
    mdot_air_kgps: float
    mdot_fuel_kgps:float
    F_thrust_N:    float
    T3_K:          float           # combustor exit static T
    P_exit_Pa:     float
    V_exit_mps:    float
    f_used:        float
    eta_mix:       float
    L_comb_m:      float
    tau_res_s:     float


@dataclass
class FuelIO:
    fuel_type:        str
    Q_J_per_kg:       float
    rho_fuel_kgpm3:   float
    mdot_fuel_kgps:   float
    m_fuel_kg:        float
    V_fuel_m3:        float
    V_fuel_capacity_m3: float
    energy_total_J:   float
    CG_fuel_m:        float


@dataclass
class ThermalIO:
    state:        ThermalState
    hot_spot_K:   float
    hot_spot_x_m: float
    T_max_K:      float
    budget:       HeatBudget | None = None    # Tier-21 3-zone heat budget


@dataclass
class StructureIO:
    layout:    InternalLayout
    m_total_kg:float
    m_dry_kg:  float
    CG_m:      float
    CG_frac:   float


@dataclass
class StabilityIO:
    SM:        float
    CP_m:      float
    CG_m:      float
    accepted:  bool


# ===========================================================================
#                            MODULE FUNCTIONS
# ===========================================================================
def geometry_module(bg: BasisGeometry) -> GeometryIO:
    L = bg.L_total_m
    x = np.linspace(0.0, L, 401)
    R = bg.R(x)
    A = np.pi * R ** 2
    # Volume of revolution
    V_total = float(np.pi * np.trapezoid(R ** 2, x))
    # Curvature max  (|d²R/dx²|)
    d2R = np.gradient(np.gradient(R, x), x)
    return GeometryIO(
        bg=bg, L_total_m=L,
        A_capture_m2=float(np.pi * bg.radii_m[1] ** 2),
        A_throat_m2=float(np.pi * bg.radii_m[3] ** 2),
        A_exit_m2=float(np.pi * bg.radii_m[5] ** 2),
        R_nose_m=float(bg.radii_m[0]),
        volume_total_m3=V_total,
        curvature_max_per_m=float(np.max(np.abs(d2R))),
    )


def propulsion_module(geom: GeometryIO, p: Params, M_inf: float,
                      f_request: float = 0.030,
                      n_ramps: int = 2,
                      limits: CombustorLimits | None = None,
                      capture: CaptureModel | None = None,
                      A_throat_override: float | None = None,
                      mdot_air_override: float | None = None,
                      spill_drag_override_N: float | None = None) -> PropulsionIO:
    seg = segment_state(geom.bg, p, M_inf=M_inf,
                        n_ramps=n_ramps, f_request=f_request, limits=limits,
                        capture=capture,
                        A_throat_override=A_throat_override,
                        mdot_air_override=mdot_air_override,
                        spill_drag_override_N=spill_drag_override_N)
    return PropulsionIO(
        seg=seg,
        mdot_air_kgps=seg.mdot_air_kgps,
        mdot_fuel_kgps=seg.mdot_fuel_kgps,
        F_thrust_N=seg.F_thrust_N,
        T3_K=float(seg.T_st_K[3]),
        P_exit_Pa=seg.P_exit_Pa,
        V_exit_mps=seg.V_exit_mps,
        f_used=seg.f, eta_mix=seg.eta_mix,
        L_comb_m=seg.L_comb_m, tau_res_s=seg.tau_res_s,
    )


def fuel_module(prop: PropulsionIO, p: Params, geom: GeometryIO,
                fuel_type: str = "Jet-A",
                t_mission_s: float | None = None,
                m_fuel_kg: float | None = None) -> FuelIO:
    if fuel_type.lower() in ("jet-a", "jeta", "kerosene"):
        Q   = 43.0e6
        rho = 800.0
    elif fuel_type.lower() in ("h2", "hydrogen"):
        Q   = 120.0e6
        rho = 71.0
    else:
        Q   = float(p.prop.LHV_J_per_kg)
        rho = 800.0

    if m_fuel_kg is None:
        if t_mission_s is None:
            t_mission_s = float(p.mass.burn_time_s)
        m_fuel_kg = prop.mdot_fuel_kgps * t_mission_s

    V_fuel = m_fuel_kg / max(rho, 1e-3)
    # Capacity from layout (annular tank around combustor)
    layout_tmp = internal_layout(geom.bg, p, m_fuel_kg=None,
                                 materials=MaterialProps(rho_fuel_kgpm3=rho))
    V_fuel_cap = layout_tmp.fuel_capacity_kg / max(rho, 1e-3)

    # CG of fuel = CG of fuel component (mid-combustor band)
    fc_lo, fc_hi = SEGMENT_FRACTIONS["combustor"]
    CG_fuel = 0.5 * (fc_lo + fc_hi) * geom.L_total_m

    return FuelIO(
        fuel_type=fuel_type, Q_J_per_kg=Q, rho_fuel_kgpm3=rho,
        mdot_fuel_kgps=prop.mdot_fuel_kgps,
        m_fuel_kg=m_fuel_kg, V_fuel_m3=V_fuel,
        V_fuel_capacity_m3=V_fuel_cap,
        energy_total_J=m_fuel_kg * Q,
        CG_fuel_m=CG_fuel,
    )


def thermal_module(geom: GeometryIO, prop: PropulsionIO, p: Params,
                   material: WallMaterial | None = None,
                   limits: ThermalLimits | None = None) -> ThermalIO:
    if material is None: material = WallMaterial()
    ts = thermal_state(geom.bg, p, prop.seg, material=material, limits=limits,
                       mdot_fuel_kgps=prop.mdot_fuel_kgps)
    return ThermalIO(
        state=ts, hot_spot_K=ts.hot_spot_K,
        hot_spot_x_m=ts.hot_spot_x_m, T_max_K=material.T_max_K,
    )


def structure_module(geom: GeometryIO, fuel: FuelIO, p: Params,
                     materials: MaterialProps | None = None) -> StructureIO:
    if materials is None:
        materials = MaterialProps(rho_fuel_kgpm3=fuel.rho_fuel_kgpm3)
    lay = internal_layout(geom.bg, p, m_fuel_kg=fuel.m_fuel_kg,
                          materials=materials)
    return StructureIO(
        layout=lay, m_total_kg=lay.m_total_kg, m_dry_kg=lay.m_dry_kg,
        CG_m=lay.CG_m, CG_frac=lay.CG_frac,
    )


def stability_module(struct: StructureIO, geom: GeometryIO, p: Params,
                     M_inf: float) -> StabilityIO:
    # Use existing stability_state with overridden CG from structure
    p2 = p
    try:
        st = stability_state(p2, M=np.array([M_inf]))
        SM = float(st.SM[0])
        CP = float(st.CP_m[0])
    except Exception:
        # Fallback: derive a static estimate
        CP = p.stab.cp_frac * geom.L_total_m
        SM = (CP - struct.CG_m) / geom.L_total_m
    SM_phys = (CP - struct.CG_m) / max(geom.L_total_m, 1e-3)
    accepted = (p.stab.sm_min <= SM_phys <= p.stab.sm_max)
    return StabilityIO(SM=SM_phys, CP_m=CP, CG_m=struct.CG_m, accepted=accepted)


# ===========================================================================
#                          TOP-LEVEL VEHICLE SYSTEM
# ===========================================================================
@dataclass
class VehicleSnapshot:
    M_inf:      float
    geometry:   GeometryIO
    propulsion: PropulsionIO
    fuel:       FuelIO
    thermal:    ThermalIO
    structure:  StructureIO
    stability:  StabilityIO
    R_system:   np.ndarray
    R_names:    tuple
    feasible:   bool
    fail_reasons: tuple
    cowl:       CowlState | None = None


@dataclass
class VehicleSystem:
    """Coupled Geometry/Propulsion/Fuel/Thermal/Structure/Stability orchestrator."""
    bg: BasisGeometry
    p:  Params
    fuel_type: str = "Jet-A"
    n_ramps:   int = 2
    f_request: float = 0.025          # Tier 21: lowered from 0.030
    material:  WallMaterial = field(default_factory=WallMaterial)
    materials_layout: MaterialProps = field(default_factory=MaterialProps)
    comb_limits: CombustorLimits = field(default_factory=CombustorLimits)
    therm_limits: ThermalLimits = field(default_factory=ThermalLimits)
    zone_limits:  ZoneThermalLimits = field(default_factory=ZoneThermalLimits)
    capture_model: CaptureModel = field(default_factory=lambda: CaptureModel())
    cowl_schedule: CowlSchedule | None = None    # Tier 23: translating-cowl scheduler
    t_mission_s: float | None = None
    m_fuel_kg:   float | None = None

    def evaluate(self, M_inf: float) -> VehicleSnapshot:
        # 1) Geometry
        geom = geometry_module(self.bg)
        # 1b) Translating-cowl schedule (Tier 23) — overrides A_throat & ṁ_air
        cowl: CowlState | None = None
        A_thr_ovr = mdot_ovr = D_spill_ovr = None
        if self.cowl_schedule is not None:
            cowl = solve_cowl(self.bg, self.p, M_inf,
                              sched=self.cowl_schedule,
                              capture_model=self.capture_model,
                              n_ramps=self.n_ramps)
            A_thr_ovr = cowl.A_throat_eff_m2
            mdot_ovr  = cowl.mdot_engine_kgps * cowl.eta_bleed   # bleed P_t penalty
            # Spillage drag: momentum loss of un-ingested stream-tube
            # (1.2× empirical for cowl-lip shock standoff). Use true a_∞.
            atm_cruise = atmosphere_model(self.p.mission.cruise_alt_m, self.p)
            V_inf = M_inf * atm_cruise.a_mps
            D_spill_ovr = 1.2 * cowl.mdot_spill_kgps * V_inf
        # 2) Propulsion
        prop = propulsion_module(geom, self.p, M_inf,
                                 f_request=self.f_request,
                                 n_ramps=self.n_ramps,
                                 limits=self.comb_limits,
                                 capture=self.capture_model,
                                 A_throat_override=A_thr_ovr,
                                 mdot_air_override=mdot_ovr,
                                 spill_drag_override_N=D_spill_ovr)
        # 3) Fuel (depends on Propulsion + Geometry)
        fuel = fuel_module(prop, self.p, geom,
                           fuel_type=self.fuel_type,
                           t_mission_s=self.t_mission_s,
                           m_fuel_kg=self.m_fuel_kg)
        # 4) Thermal (depends on Geometry + Propulsion)
        therm = thermal_module(geom, prop, self.p,
                               material=self.material,
                               limits=self.therm_limits)
        # 4b) 3-zone heat budget (Tier 21) — partition aero vs combustion vs nozzle
        therm.budget = heat_budget(self.bg, self.p, prop.seg,
                                   limits=self.zone_limits)
        # 5) Structure (depends on Geometry + Fuel)
        struct = structure_module(geom, fuel, self.p,
                                  materials=self.materials_layout)
        # 6) Stability (depends on Structure + Geometry)
        stab = stability_module(struct, geom, self.p, M_inf)

        # ---------- Coupled residual vector ----------------------------
        R_seg = prop.seg.R_segments
        R_seg_names = list(prop.seg.R_segments_names)

        # Fuel feasibility: V_fuel ≤ capacity
        R_fuel_vol = max(fuel.V_fuel_m3 - fuel.V_fuel_capacity_m3, 0.0) \
                     / max(fuel.V_fuel_capacity_m3, 1e-6)

        # Thermal feasibility: hot-spot ≤ T_max
        R_therm = float(therm.state.R_thermal.max())
        # Regen feasibility: fuel coking limit
        R_coke  = float(getattr(therm.state, 'R_fuel_coke', 0.0))
        # Tier-21 3-zone budget feasibility
        R_zone_cap = max(therm.budget.R_thermal - 1.0, 0.0)
        eta_min_NperW = self.zone_limits.eta_min * 1e-3
        R_eta_thermal = max(eta_min_NperW - therm.budget.eta_thermal, 0.0) / max(eta_min_NperW, 1e-9)

        # Stability: SM in band
        R_sm_lo = max(self.p.stab.sm_min - stab.SM, 0.0) / max(self.p.stab.sm_min, 1e-3)
        R_sm_hi = max(stab.SM - self.p.stab.sm_max, 0.0) / max(self.p.stab.sm_max, 1e-3)

        # Structure: total mass non-negative & finite (sanity)
        R_mass = 0.0 if np.isfinite(struct.m_total_kg) and struct.m_total_kg > 0 else 1.0

        R_extra = np.array([R_fuel_vol, R_therm, R_sm_lo, R_sm_hi, R_mass, R_coke,
                            R_zone_cap, R_eta_thermal])
        R_extra_names = ["fuel_volume", "thermal_hotspot",
                         "SM_low", "SM_high", "structure_sane",
                         "fuel_coking",
                         "zone_capacity", "eta_thermal"]

        R_system = np.concatenate([R_seg, R_extra])
        R_names  = tuple(R_seg_names + R_extra_names)

        fails = [n for n, r in zip(R_names, R_system) if r > 0]
        return VehicleSnapshot(
            M_inf=M_inf, geometry=geom, propulsion=prop, fuel=fuel,
            thermal=therm, structure=struct, stability=stab,
            R_system=R_system, R_names=R_names,
            feasible=(len(fails) == 0), fail_reasons=tuple(fails),
            cowl=cowl,
        )

    # ------------------------------------------------------------------
    def sweep(self, M_grid):
        return [self.evaluate(float(M)) for M in M_grid]
