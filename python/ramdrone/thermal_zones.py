"""Tier 21 — 3-zone heat-load + cooling-capacity thermal model.

Replaces the lumped wall-temperature scalar with a partitioned heat
budget that separates aerodynamic heating from combustion energy,
honouring the principle that *most* combustion energy leaves as exhaust
enthalpy and only a small fraction `χ` becomes structural load.

Heat zones
----------
* **Inlet**     — aerodynamic stagnation heating, fuel-independent
                  Q_inlet = η_stag · ½·ρ_∞·V_∞³ · A_wet,inlet
* **Combustor** — fuel-driven core, only χ ≈ 0.2–0.5 reaches the wall
                  Q_comb = ṁ_fuel · LHV · η_comb
                  Q_struct,comb = χ · Q_comb
* **Nozzle**    — expansion + shear (small unless overexpanded)
                  Q_nozzle = η_nozzle · ½·ρ_e·V_e³ · A_wet,nozzle

Total structural heat:
    Q_struct = Q_inlet + χ·Q_comb + Q_nozzle

Cooling capacity (geometry-aware):
    Q_allowable = h_cooling · A_wet_total · ΔT_max

Feasibility:
    R_thermal = Q_struct / Q_allowable  (must be ≤ 1)
    η_thermal = T_thrust / Q_struct     (must be ≥ η_min)
"""
from dataclasses import dataclass

import numpy as np

from .geometry_basis import BasisGeometry, STATION_FRACTIONS
from .params import Params


@dataclass
class HeatBudget:
    """Per-zone heat-load + cooling-capacity feasibility result."""
    Q_inlet_W:     float
    Q_comb_W:      float            # raw combustion enthalpy release
    Q_struct_comb_W: float          # χ · Q_comb
    Q_nozzle_W:    float
    Q_struct_W:    float            # total structural heat load
    Q_allowable_W: float            # cooling capacity
    A_wet_inlet_m2:    float
    A_wet_combustor_m2: float
    A_wet_nozzle_m2:    float
    A_wet_total_m2:     float
    R_thermal:     float            # Q_struct / Q_allowable, ≤ 1 → OK
    eta_thermal:   float            # T_thrust / Q_struct
    feasible:      bool
    fail_reasons:  tuple


@dataclass
class ZoneThermalLimits:
    """Tunable parameters for the 3-zone heat budget.

    Note: `eta_stag` and `eta_nozzle` are *effective Stanton numbers* —
    they multiply the kinetic-energy flux ½ρV³·A_wet to give wall heat
    flux. Realistic values are O(1e-3), not O(0.3) as a literal “fraction”
    interpretation would suggest. The named exposure follows the original
    spec form to keep equations recognisable.
    """
    eta_stag:    float = 2.0e-3     # effective Stanton, inlet (1e-3..5e-3)
    chi_struct:  float = 0.30       # combustor heat fraction reaching wall (0.2–0.5)
    eta_nozzle:  float = 1.5e-3     # effective Stanton, nozzle (1e-3..3e-3)
    eta_comb:    float = 0.95       # combustion efficiency
    h_cooling:   float = 8000.0     # W/m²K — film+convective cooling
    dT_max_K:    float = 800.0      # max wall–coolant ΔT
    eta_min:     float = 0.5        # min thrust-per-structural-watt (N/kW)


def _zone_x_bounds(L: float) -> dict:
    """x-bands for inlet / combustor / nozzle zones along the body."""
    return {
        "inlet":     (0.00 * L, 0.30 * L),    # nose → diffuser exit
        "combustor": (0.30 * L, 0.60 * L),
        "nozzle":    (0.60 * L, 1.00 * L),    # throat → exit
    }


def _wetted_area(bg: BasisGeometry, x_lo: float, x_hi: float, n: int = 81) -> float:
    """Surface area of revolution between x_lo and x_hi (lateral wall)."""
    x = np.linspace(x_lo, x_hi, n)
    R = bg.R(x)
    dRdx = np.gradient(R, x)
    ds = np.sqrt(1.0 + dRdx ** 2)
    return float(2.0 * np.pi * np.trapezoid(R * ds, x))


def heat_budget(bg: BasisGeometry, p: Params, seg, *,
                limits: ZoneThermalLimits | None = None) -> HeatBudget:
    """Compute the 3-zone structural heat load + cooling-capacity check.

    `seg` is a `SegmentState` from `segments.segment_state`.
    """
    if limits is None: limits = ZoneThermalLimits()
    L = bg.L_total_m
    bands = _zone_x_bounds(L)

    A_in  = _wetted_area(bg, *bands["inlet"])
    A_cb  = _wetted_area(bg, *bands["combustor"])
    A_nz  = _wetted_area(bg, *bands["nozzle"])
    A_tot = A_in + A_cb + A_nz

    rho_inf = float(seg.rho_st_kgpm3[0])
    V_inf   = float(seg.V_st_mps[0])
    rho_e   = float(seg.rho_st_kgpm3[-1])
    V_e     = float(seg.V_st_mps[-1])
    mdot_f  = float(seg.mdot_fuel_kgps)
    LHV     = float(p.prop.LHV_J_per_kg)

    # 1) Inlet — stagnation/aero heating, fuel-independent
    Q_inlet  = limits.eta_stag   * 0.5 * rho_inf * V_inf ** 3 * A_in
    # 2) Combustor — fuel-driven, χ reaches wall
    Q_comb        = mdot_f * LHV * limits.eta_comb
    Q_struct_comb = limits.chi_struct * Q_comb
    # 3) Nozzle — expansion + shear
    Q_nozzle = limits.eta_nozzle * 0.5 * rho_e * V_e ** 3 * A_nz

    Q_struct    = Q_inlet + Q_struct_comb + Q_nozzle
    Q_allowable = limits.h_cooling * A_tot * limits.dT_max_K

    F_thrust = float(seg.F_thrust_N)
    eta_thermal = (F_thrust / max(Q_struct, 1.0))   # N per W ≈ s/m

    R_thermal = Q_struct / max(Q_allowable, 1e-6)
    fails = []
    if R_thermal > 1.0:           fails.append("Q_struct_exceeds_capacity")
    if eta_thermal < limits.eta_min * 1e-3:  # eta_min is in N/kW; compare to N/W
        fails.append("eta_thermal_low")
    feasible = (len(fails) == 0)

    return HeatBudget(
        Q_inlet_W=Q_inlet,
        Q_comb_W=Q_comb,
        Q_struct_comb_W=Q_struct_comb,
        Q_nozzle_W=Q_nozzle,
        Q_struct_W=Q_struct,
        Q_allowable_W=Q_allowable,
        A_wet_inlet_m2=A_in,
        A_wet_combustor_m2=A_cb,
        A_wet_nozzle_m2=A_nz,
        A_wet_total_m2=A_tot,
        R_thermal=R_thermal,
        eta_thermal=eta_thermal,
        feasible=feasible,
        fail_reasons=tuple(fails),
    )
