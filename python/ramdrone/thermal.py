"""Tier 16a — 1D wall thermal model.

Steady-state wall energy balance per axial station:

    q̇_ext(x) + q̇_int(x)  =  k·(T_wall − T_inner)/t_wall
                            + ε·σ·(T_wall^4 − T_env^4)

External heating is hypersonic-stagnation-style:
    q̇_ext ≈ C_h · ρ(x) · V(x)^3 · √(1 / R_local)

Internal (combustor / hot duct) heating is convective:
    q̇_int = h_conv · (T_gas − T_wall)

Solved per-station via bisection on T_wall (monotone in T_wall).
"""
from dataclasses import dataclass

import numpy as np

from .geometry_basis import BasisGeometry
from .params import Params
from .segments import SEGMENT_FRACTIONS, SegmentState

SIGMA_SB = 5.670374419e-8       # Stefan-Boltzmann constant [W/m²K⁴]


@dataclass
class WallMaterial:
    """High-temperature wall material (Inconel-class baseline)."""
    name:       str   = "Inconel-718"
    rho_kgpm3:  float = 8200.0
    cp_JpkgK:   float = 460.0
    k_WpmK:     float = 11.4         # thermal conductivity
    emissivity: float = 0.85
    T_max_K:    float = 1400.0       # material limit


@dataclass
class ThermalLimits:
    h_int_combustor_Wpm2K: float = 1200.0   # forced-convection in combustor
    h_int_duct_Wpm2K:      float = 250.0    # diffuser / nozzle
    C_h_external:          float = 1.83e-4  # Sutton-Graves-ish constant
    T_inner_K:             float = 400.0    # backside coolant / soak temp
    T_env_K:               float = 250.0    # radiative sink (sky)
    # --- regenerative cooling (fuel-as-coolant) ---
    regen_enabled:         bool  = False
    cp_fuel_JpkgK:         float = 2100.0   # kerosene liquid cp
    T_fuel_in_K:           float = 300.0    # tank-side fuel temp
    T_fuel_max_K:          float = 600.0    # coking limit (Jet-A ~ 550 K)
    eta_regen:             float = 0.7      # heat-pickup efficiency in jacket


@dataclass
class ThermalState:
    x_m:           np.ndarray       # axial sample positions
    R_m:           np.ndarray       # local outer radius
    t_wall_m:      np.ndarray       # local wall thickness
    rho_local:     np.ndarray       # local flow density (gas-side)
    V_local:       np.ndarray       # local flow velocity
    T_gas_K:       np.ndarray       # local gas static temperature
    T_wall_K:      np.ndarray       # solved wall temperature
    q_ext_Wpm2:    np.ndarray
    q_int_Wpm2:    np.ndarray
    q_total_Wpm2:  np.ndarray
    q_cond_Wpm2:   np.ndarray
    q_rad_Wpm2:    np.ndarray
    R_thermal:     np.ndarray       # residual: max(T_wall - T_max, 0)/T_max
    feasible:      bool
    hot_spot_K:    float
    hot_spot_x_m:  float
    # regen cooling diagnostics
    regen_enabled:    bool       = False
    q_regen_Wpm2:     np.ndarray = None    # heat extracted by fuel jacket
    Q_regen_total_W:  float      = 0.0     # integrated jacket pickup
    T_fuel_out_K:     float      = 0.0     # fuel temperature leaving jacket
    R_fuel_coke:      float      = 0.0     # residual: T_fuel_out > T_fuel_max


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _interp_to_x(x_target, x_known, y_known):
    return np.interp(x_target, x_known, y_known)


def _solve_T_wall(q_in, t_wall, k, eps, T_inner, T_env,
                  T_lo=200.0, T_hi=3500.0, tol=0.5):
    """Bisect T_wall on residual q_in − q_cond − q_rad = 0."""
    def res(T):
        q_cond = k * (T - T_inner) / max(t_wall, 1e-5)
        q_rad  = eps * SIGMA_SB * (T ** 4 - T_env ** 4)
        return q_in - q_cond - q_rad

    f_lo, f_hi = res(T_lo), res(T_hi)
    if f_lo * f_hi > 0:
        # heating exceeds even 3500 K dissipation → cap at hi for residual signalling
        return T_hi if f_lo > 0 else T_lo
    for _ in range(60):
        Tm = 0.5 * (T_lo + T_hi)
        fm = res(Tm)
        if abs(fm) < tol or (T_hi - T_lo) < 0.1:
            return Tm
        if f_lo * fm < 0:
            T_hi, f_hi = Tm, fm
        else:
            T_lo, f_lo = Tm, fm
    return 0.5 * (T_lo + T_hi)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def thermal_state(
    bg: BasisGeometry,
    p: Params,
    seg: SegmentState,
    material: WallMaterial | None = None,
    limits: ThermalLimits | None = None,
    n: int = 81,
    k_struct_t_per_R: float = 0.012,
    mdot_fuel_kgps: float | None = None,
) -> ThermalState:
    """Compute steady-state wall temperature along the body."""
    if material is None: material = WallMaterial()
    if limits   is None: limits   = ThermalLimits()
    L = bg.L_total_m
    x = np.linspace(0.0, L, n)
    R = bg.R(x)
    t_wall = np.maximum(k_struct_t_per_R * R, 5e-4)

    # Station x-locations from segment state
    from .segments import STATION_X_FRAC
    x_st = np.array(STATION_X_FRAC) * L

    # Interpolate gas state along x from the 5 stations
    rho_gas = _interp_to_x(x, x_st, seg.rho_st_kgpm3)
    V_gas   = _interp_to_x(x, x_st, seg.V_st_mps)
    T_gas   = _interp_to_x(x, x_st, seg.T_st_K)

    # External heating: stagnation-like, scales with √(1/R) (sharp = hot)
    R_eff = np.maximum(R, 5e-3)              # avoid singular nose tip
    q_ext = limits.C_h_external * rho_gas * V_gas ** 3 * np.sqrt(1.0 / R_eff)

    # Internal convective heating: high inside combustor, lower in duct
    fc_lo, fc_hi = SEGMENT_FRACTIONS["combustor"]
    in_comb = (x >= fc_lo * L) & (x <= fc_hi * L)
    h_int = np.where(in_comb, limits.h_int_combustor_Wpm2K, limits.h_int_duct_Wpm2K)

    # --- Regenerative cooling: fuel jacket lowers effective backside T ---
    # Fuel flows counter to gas through annular jacket; T_inner rises along x.
    if limits.regen_enabled and mdot_fuel_kgps is None:
        mdot_fuel_kgps = float(seg.mdot_fuel_kgps)
    T_inner_arr = np.full_like(x, limits.T_inner_K)
    if limits.regen_enabled and mdot_fuel_kgps and mdot_fuel_kgps > 1e-6:
        # Distribute heat pickup uniformly along combustor + nozzle jacket.
        in_jacket = (x >= fc_lo * L)
        # Jacket inner-wall temperature ≈ T_fuel + small offset; assume T_inner
        # tracks the running fuel temperature (stable under-relaxation).
        # Single-pass: estimate using gas-side q from a flat T_inner first,
        # then re-walk fuel temperature.
        T_inner_arr = np.where(in_jacket, limits.T_fuel_in_K + 50.0,
                               limits.T_inner_K)
    # Pre-compute via one bisection per station (T_gas constant for solve)
    T_wall = np.zeros_like(x)
    q_int  = np.zeros_like(x)
    for i in range(x.size):
        T_in_i = float(T_inner_arr[i])
        # Build augmented residual: q_in(T) − q_out(T) = 0
        def res(Tw, T_in_i=T_in_i, i=i):
            qi = h_int[i] * (T_gas[i] - Tw)
            q_in = q_ext[i] + qi
            q_cond = material.k_WpmK * (Tw - T_in_i) / max(t_wall[i], 1e-5)
            q_rad  = material.emissivity * SIGMA_SB * (Tw ** 4 - limits.T_env_K ** 4)
            return q_in - q_cond - q_rad
        T_lo, T_hi = 200.0, 3500.0
        f_lo, f_hi = res(T_lo), res(T_hi)
        if f_lo * f_hi > 0:
            Tw = T_hi if f_lo > 0 else T_lo
        else:
            for _ in range(80):
                Tm = 0.5 * (T_lo + T_hi)
                fm = res(Tm)
                if abs(fm) < 0.5 or (T_hi - T_lo) < 0.05:
                    Tw = Tm; break
                if f_lo * fm < 0:
                    T_hi, f_hi = Tm, fm
                else:
                    T_lo, f_lo = Tm, fm
            else:
                Tw = 0.5 * (T_lo + T_hi)
        T_wall[i] = Tw
        q_int[i]  = h_int[i] * (T_gas[i] - Tw)

    q_total = q_ext + q_int
    q_cond = material.k_WpmK * (T_wall - T_inner_arr) / np.maximum(t_wall, 1e-5)
    q_rad  = material.emissivity * SIGMA_SB * (T_wall ** 4 - limits.T_env_K ** 4)

    # --- Regen heat balance on the fuel side ---
    q_regen = np.zeros_like(x)
    Q_regen_total = 0.0
    T_fuel_out = limits.T_fuel_in_K
    R_fuel_coke = 0.0
    if limits.regen_enabled and mdot_fuel_kgps and mdot_fuel_kgps > 1e-6:
        in_jacket = (x >= SEGMENT_FRACTIONS["combustor"][0] * L)
        # Heat picked up by jacket = eta_regen * q_cond on jacketed sections
        q_regen = np.where(in_jacket, limits.eta_regen * q_cond, 0.0)
        # Wetted area per unit x ≈ 2πR; integrate to total W
        dQ_dx = q_regen * 2.0 * np.pi * R
        Q_regen_total = float(np.trapezoid(dQ_dx, x))
        # Fuel ΔT from energy balance
        dT_fuel = Q_regen_total / max(mdot_fuel_kgps * limits.cp_fuel_JpkgK, 1e-6)
        T_fuel_out = float(limits.T_fuel_in_K + dT_fuel)
        R_fuel_coke = max(T_fuel_out - limits.T_fuel_max_K, 0.0) / limits.T_fuel_max_K

    R_thermal = np.maximum(T_wall - material.T_max_K, 0.0) / material.T_max_K
    hot_idx = int(np.argmax(T_wall))

    return ThermalState(
        x_m=x, R_m=R, t_wall_m=t_wall,
        rho_local=rho_gas, V_local=V_gas, T_gas_K=T_gas,
        T_wall_K=T_wall,
        q_ext_Wpm2=q_ext, q_int_Wpm2=q_int, q_total_Wpm2=q_total,
        q_cond_Wpm2=q_cond, q_rad_Wpm2=q_rad,
        R_thermal=R_thermal,
        feasible=bool(R_thermal.max() <= 1e-9 and R_fuel_coke <= 1e-9),
        hot_spot_K=float(T_wall[hot_idx]),
        hot_spot_x_m=float(x[hot_idx]),
        regen_enabled=bool(limits.regen_enabled),
        q_regen_Wpm2=q_regen,
        Q_regen_total_W=Q_regen_total,
        T_fuel_out_K=T_fuel_out,
        R_fuel_coke=R_fuel_coke,
    )
