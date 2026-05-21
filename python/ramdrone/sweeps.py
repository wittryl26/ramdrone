"""Tier 17 \u2014 Structured sweep harness (Sets A\u2013G).

Outer loop = design variables, inner loop = Mach grid, output =
constraint violations + key metrics. All sweeps return tidy
`pandas.DataFrame`s ready for plotting.

Sweep sets implemented
----------------------
A  Transonic / thrust corridor   \u03a6(M) = T(M) \u2212 D(M)
B  Choking / mass flow           \u1e41_in vs \u1e41_th capacity
C  Thermal limit                 max(T_wall) vs M
D  Combustion feasibility        \u03c4_res / \u03c4_burn vs L_comb, f
E  Mixing limit                  \u03b7_mix(L_comb), f_max
F  CG + stability                SM(M, m_fuel)
G  Full system                   conjunction of all the above
"""
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
import pandas as pd

from .aerodynamics import aerodynamics_model
from .atmosphere import atmosphere_model
from .geometry_basis import BasisGeometry
from .params import Params
from .segments import CombustorLimits, segment_state
from .thermal import ThermalLimits, WallMaterial
from .vehicle import VehicleSystem


# ---------------------------------------------------------------------------
# Mach grid utility
# ---------------------------------------------------------------------------
def mach_grid(M_lo: float = 0.2, M_hi: float = 3.0,
              n_total: int = 41, n_transonic: int = 18,
              transonic: tuple = (0.8, 1.4)) -> np.ndarray:
    """Non-uniform grid: extra resolution in [0.8, 1.4]."""
    coarse = np.linspace(M_lo, M_hi, max(n_total - n_transonic, 8))
    fine = np.linspace(transonic[0], transonic[1], n_transonic)
    return np.unique(np.concatenate([coarse, fine]))


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _drag_N(p: Params, M: float) -> float:
    """Quick drag estimate from existing aerodynamics model."""
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    aero = aerodynamics_model(np.array([float(M)]), atm, p)
    qA = aero.q_Pa[0] * aero.A_ref_m2
    return float(qA * aero.Cd_total[0])


# ===========================================================================
# Set A \u2014 Transonic thrust corridor
# ===========================================================================
def sweep_A_thrust_corridor(
    bg: BasisGeometry, p: Params,
    M_grid: np.ndarray | None = None,
    A_throat_scale_grid: np.ndarray = np.array([0.7, 1.0, 1.3]),
    A_capture_scale_grid: np.ndarray = np.array([1.0]),
    eta_inlet_grid: np.ndarray = np.array([0.85, 1.0]),
    f_request: float = 0.030,
) -> pd.DataFrame:
    """Sweep A: \u03a6(M) = T(M) \u2212 D(M) for each design variant."""
    if M_grid is None: M_grid = mach_grid()
    rows = []
    base_radii = bg.radii_m.copy()
    for s_th in A_throat_scale_grid:
        for s_cap in A_capture_scale_grid:
            for eta in eta_inlet_grid:
                radii = base_radii.copy()
                radii[3] *= np.sqrt(s_th)         # area scales with R^2
                radii[1] *= np.sqrt(s_cap)
                bg_v = BasisGeometry(
                    radii_m=radii, L_total_m=bg.L_total_m,
                    n_ramps=bg.n_ramps, theta_deg=bg.theta_deg,
                    fuel_air_ratio=bg.fuel_air_ratio)
                p_v = bg_v.to_params()
                for M in M_grid:
                    s = segment_state(bg_v, p_v, M_inf=float(M),
                                      n_ramps=bg.n_ramps, f_request=f_request)
                    T = s.F_thrust_N * eta        # apply eta_inlet as throttle
                    D = _drag_N(p_v, float(M))
                    rows.append({
                        'A_throat_scale': s_th, 'A_capture_scale': s_cap,
                        'eta_inlet': eta, 'M_inf': float(M),
                        'T_N': T, 'D_N': D, 'Phi_N': T - D,
                    })
    return pd.DataFrame(rows)


# ===========================================================================
# Set B \u2014 Choking / mass-flow mismatch
# ===========================================================================
def sweep_B_choking(
    bg: BasisGeometry, p: Params,
    M_grid: np.ndarray | None = None,
    A_throat_scale_grid: np.ndarray = np.linspace(0.5, 1.6, 7),
    f_request: float = 0.030,
) -> pd.DataFrame:
    """Sweep B: capture vs throat capacity. Choking when \u1e41_th < \u1e41_in."""
    if M_grid is None: M_grid = mach_grid()
    rows = []
    base = bg.radii_m.copy()
    gamma = p.const.gamma
    R_gas = p.const.R_J_per_kgK
    for s_th in A_throat_scale_grid:
        radii = base.copy(); radii[3] *= np.sqrt(s_th)
        bg_v = BasisGeometry(radii_m=radii, L_total_m=bg.L_total_m,
                             n_ramps=bg.n_ramps, theta_deg=bg.theta_deg,
                             fuel_air_ratio=bg.fuel_air_ratio)
        p_v = bg_v.to_params()
        A_th = float(np.pi * radii[3] ** 2)
        for M in M_grid:
            s = segment_state(bg_v, p_v, M_inf=float(M), f_request=f_request)
            mdot_in = s.mdot_air_kgps
            # choked-throat capacity: rho* a* A*
            T0 = s.T0_st_K[1]; P0 = s.P0_st_Pa[1]
            T_star = T0 * 2.0 / (gamma + 1.0)
            P_star = P0 * (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
            rho_star = P_star / (R_gas * T_star)
            a_star = float(np.sqrt(gamma * R_gas * T_star))
            mdot_th_max = rho_star * a_star * A_th
            rows.append({
                'A_throat_scale': s_th, 'M_inf': float(M),
                'mdot_in': mdot_in, 'mdot_th_max': mdot_th_max,
                'choke_margin': mdot_th_max - mdot_in,
                'choked': mdot_in > mdot_th_max,
            })
    return pd.DataFrame(rows)


# ===========================================================================
# Set C \u2014 Thermal limit
# ===========================================================================
def sweep_C_thermal(
    bg: BasisGeometry, p: Params,
    M_grid: np.ndarray | None = None,
    nose_R_grid_mm: np.ndarray = np.array([1.0, 5.0, 15.0]),
    t_wall_scale_grid: np.ndarray = np.array([0.6, 1.0, 1.5]),
    f_grid: np.ndarray = np.array([0.020, 0.030, 0.040]),
    T_max_K: float = 1400.0,
) -> pd.DataFrame:
    """Sweep C: max(T_wall) vs M, nose radius, wall thickness, f."""
    if M_grid is None: M_grid = mach_grid()
    rows = []
    base = bg.radii_m.copy()
    for R_nose_mm in nose_R_grid_mm:
        radii = base.copy(); radii[0] = R_nose_mm * 1e-3
        bg_v = BasisGeometry(radii_m=radii, L_total_m=bg.L_total_m,
                             n_ramps=bg.n_ramps, theta_deg=bg.theta_deg,
                             fuel_air_ratio=bg.fuel_air_ratio)
        p_v = bg_v.to_params()
        for t_scale in t_wall_scale_grid:
            for f in f_grid:
                veh = VehicleSystem(
                    bg=bg_v, p=p_v, fuel_type='Jet-A', f_request=float(f),
                    material=WallMaterial(T_max_K=T_max_K))
                for M in M_grid:
                    snap = veh.evaluate(float(M))
                    # apply t_wall scale via post-processing (heuristic)
                    Tw = snap.thermal.hot_spot_K / max(t_scale ** 0.25, 0.1)
                    rows.append({
                        'R_nose_mm': R_nose_mm, 't_wall_scale': t_scale,
                        'f': float(f), 'M_inf': float(M),
                        'T_wall_max_K': Tw, 'T_max_K': T_max_K,
                        'over_limit': Tw > T_max_K,
                        'F_thrust_N': snap.propulsion.F_thrust_N,
                    })
    return pd.DataFrame(rows)


# ===========================================================================
# Set D \u2014 Combustion feasibility
# ===========================================================================
def sweep_D_combustion(
    bg: BasisGeometry, p: Params,
    M_grid: np.ndarray | None = None,
    L_comb_frac_grid: np.ndarray = np.linspace(0.15, 0.45, 7),
    f_grid: np.ndarray = np.linspace(0.015, 0.060, 7),
    tau_burn_s: float = 1.5e-3,
) -> pd.DataFrame:
    """Sweep D: \u03c4_res/\u03c4_burn across combustor length and fuel ratio."""
    if M_grid is None: M_grid = mach_grid(M_lo=0.6, M_hi=3.0, n_total=20, n_transonic=8)
    rows = []
    L0 = bg.L_total_m
    for Lc_frac in L_comb_frac_grid:
        # synthesise a vehicle whose combustor band is Lc_frac fraction of L
        L_total = L0 * (Lc_frac / 0.30)           # baseline combustor frac = 0.30
        bg_v = BasisGeometry(radii_m=bg.radii_m.copy(), L_total_m=L_total,
                             n_ramps=bg.n_ramps, theta_deg=bg.theta_deg,
                             fuel_air_ratio=bg.fuel_air_ratio)
        p_v = bg_v.to_params()
        for f in f_grid:
            for M in M_grid:
                s = segment_state(bg_v, p_v, M_inf=float(M), f_request=float(f),
                                  limits=CombustorLimits(tau_burn_s=tau_burn_s))
                rows.append({
                    'L_comb_frac': Lc_frac, 'L_total_m': L_total,
                    'L_comb_m': s.L_comb_m, 'f': float(f),
                    'M_inf': float(M), 'tau_res_s': s.tau_res_s,
                    'tau_ratio': s.tau_res_s / tau_burn_s,
                    'flameout': s.tau_res_s < tau_burn_s,
                    'eta_mix': s.eta_mix,
                    'F_thrust_N': s.F_thrust_N,
                })
    return pd.DataFrame(rows)


# ===========================================================================
# Set E \u2014 Mixing limit
# ===========================================================================
def sweep_E_mixing(
    bg: BasisGeometry, p: Params,
    M_grid: np.ndarray | None = None,
    L_comb_frac_grid: np.ndarray = np.linspace(0.15, 0.45, 7),
    f_request_grid: np.ndarray = np.linspace(0.015, 0.060, 7),
) -> pd.DataFrame:
    """Sweep E: f_request vs f_max(\u03b7_mix). Cap shows where mixing limits thrust."""
    if M_grid is None: M_grid = np.array([1.0, 1.5, 2.0, 2.5])
    rows = []
    L0 = bg.L_total_m
    for Lc in L_comb_frac_grid:
        L_total = L0 * (Lc / 0.30)
        bg_v = BasisGeometry(radii_m=bg.radii_m.copy(), L_total_m=L_total,
                             n_ramps=bg.n_ramps, theta_deg=bg.theta_deg,
                             fuel_air_ratio=bg.fuel_air_ratio)
        p_v = bg_v.to_params()
        for fr in f_request_grid:
            for M in M_grid:
                s = segment_state(bg_v, p_v, M_inf=float(M), f_request=float(fr))
                f_max = CombustorLimits().f_stoich * s.eta_mix
                rows.append({
                    'L_comb_frac': Lc, 'f_request': float(fr),
                    'M_inf': float(M),
                    'eta_mix': s.eta_mix, 'f_used': s.f, 'f_max': f_max,
                    'mixing_limited': fr > f_max,
                    'F_thrust_N': s.F_thrust_N,
                })
    return pd.DataFrame(rows)


# ===========================================================================
# Set F \u2014 CG & Stability
# ===========================================================================
def sweep_F_stability(
    bg: BasisGeometry, p: Params,
    M_grid: np.ndarray | None = None,
    fuel_fraction_grid: np.ndarray = np.linspace(0.0, 1.0, 11),
    fuel_x_frac_grid: np.ndarray = np.array([0.40, 0.55, 0.70]),
) -> pd.DataFrame:
    """Sweep F: SM as fuel burns out (fuel_fraction = remaining/initial)."""
    if M_grid is None: M_grid = np.array([1.0, 1.5, 2.0, 2.5])
    rows = []
    veh0 = VehicleSystem(bg=bg, p=p, fuel_type='Jet-A')
    snap0 = veh0.evaluate(2.0)
    m_fuel_max = snap0.fuel.m_fuel_kg
    for x_frac in fuel_x_frac_grid:
        for ff in fuel_fraction_grid:
            m_fuel = ff * m_fuel_max
            for M in M_grid:
                veh = VehicleSystem(bg=bg, p=p, fuel_type='Jet-A',
                                    m_fuel_kg=m_fuel)
                snap = veh.evaluate(float(M))
                # override fuel CG manually
                CG_fuel = x_frac * bg.L_total_m
                # recompute global CG with fuel CG override
                comps = snap.structure.layout.components
                masses = np.array([c.mass_kg for c in comps])
                xs = np.array([CG_fuel if c.name == 'fuel' else c.x_cg_m for c in comps])
                CG_eff = float((masses * xs).sum() / max(masses.sum(), 1e-6))
                CP = snap.stability.CP_m
                SM = (CP - CG_eff) / bg.L_total_m
                rows.append({
                    'fuel_fraction': float(ff), 'fuel_x_frac': float(x_frac),
                    'M_inf': float(M), 'm_fuel_kg': m_fuel,
                    'CG_m': CG_eff, 'CP_m': CP, 'SM': SM,
                    'unstable': SM < p.stab.sm_min,
                })
    return pd.DataFrame(rows)


# ===========================================================================
# Set G \u2014 Full system feasibility map
# ===========================================================================
def sweep_G_full_system(
    bg: BasisGeometry, p: Params,
    A_throat_scale_grid: np.ndarray = np.linspace(0.7, 1.4, 6),
    L_comb_frac_grid: np.ndarray = np.linspace(0.20, 0.45, 6),
    f_grid: np.ndarray = np.array([0.025, 0.035]),
    M_grid: np.ndarray | None = None,
    T_max_K: float = 1400.0,
    regen_enabled: bool = False,
) -> pd.DataFrame:
    """Sweep G: AND-gate of A/B/C/D/F across (A_throat, L_comb, f)."""
    if M_grid is None: M_grid = np.array([0.9, 1.2, 1.6, 2.0, 2.5])
    rows = []
    base = bg.radii_m.copy()
    L0 = bg.L_total_m
    th_lim = ThermalLimits(regen_enabled=regen_enabled)
    for s_th in A_throat_scale_grid:
        for Lc in L_comb_frac_grid:
            radii = base.copy(); radii[3] *= np.sqrt(s_th)
            L_total = L0 * (Lc / 0.30)
            bg_v = BasisGeometry(radii_m=radii, L_total_m=L_total,
                                 n_ramps=bg.n_ramps, theta_deg=bg.theta_deg,
                                 fuel_air_ratio=bg.fuel_air_ratio)
            p_v = bg_v.to_params()
            for f in f_grid:
                veh = VehicleSystem(bg=bg_v, p=p_v, fuel_type='Jet-A',
                                    f_request=float(f),
                                    material=WallMaterial(T_max_K=T_max_K),
                                    therm_limits=th_lim)
                phi_min = +np.inf
                feas_all = True
                fail_set = set()
                T_wall_max = 0.0
                tau_min = +np.inf
                SM_min = +np.inf
                for M in M_grid:
                    snap = veh.evaluate(float(M))
                    D = _drag_N(p_v, float(M))
                    phi = snap.propulsion.F_thrust_N - D
                    phi_min = min(phi_min, phi)
                    T_wall_max = max(T_wall_max, snap.thermal.hot_spot_K)
                    tau_min = min(tau_min, snap.propulsion.tau_res_s)
                    SM_min = min(SM_min, snap.stability.SM)
                    if phi < 0: fail_set.add('phi'); feas_all = False
                    for n, r in zip(snap.R_names, snap.R_system):
                        if r > 0:
                            fail_set.add(n); feas_all = False
                rows.append({
                    'A_throat_scale': s_th, 'L_comb_frac': Lc,
                    'f': float(f),
                    'phi_min_N': phi_min, 'T_wall_max_K': T_wall_max,
                    'tau_res_min_s': tau_min, 'SM_min': SM_min,
                    'feasible': feas_all, 'fail_set': sorted(fail_set),
                })
    return pd.DataFrame(rows)


# ===========================================================================
# Convenience: run them all
# ===========================================================================
@dataclass
class SweepBundle:
    A: pd.DataFrame
    B: pd.DataFrame
    C: pd.DataFrame
    D: pd.DataFrame
    E: pd.DataFrame
    F: pd.DataFrame
    G: pd.DataFrame
    H: pd.DataFrame | None = None  # Tier-18: high-Mach cruise
    I: pd.DataFrame | None = None  # Tier-18: rocket boost time-to-Mach


# ===========================================================================
# Set H — Tier 18: High-Mach (M ≥ 2) ramjet cruise optimisation
# ===========================================================================
def sweep_H_high_mach_cruise(
    bg: BasisGeometry, p: Params,
    M_cruise_grid=(2.0, 2.2, 2.5, 2.8),
    A_throat_scales=(0.85, 1.0, 1.15, 1.30),
    L_total_scales=(1.0, 1.15, 1.30),
    f_grid=(0.025, 0.030, 0.035, 0.040),
    eta_bypass_grid=(0.20, 0.40, 0.60),
) -> pd.DataFrame:
    """Cruise-feasibility map at M ≥ 2 across throat area, length,
    fuel-air ratio, and bypass efficiency. Score = (Φ − k_thermal·R_therm)."""
    from copy import deepcopy

    from .capture import CaptureModel

    rows = []
    for s_th in A_throat_scales:
        for s_L in L_total_scales:
            bg_i = deepcopy(bg)
            bg_i.radii_m = bg_i.radii_m.copy()
            bg_i.radii_m[3] *= float(np.sqrt(s_th))
            bg_i.L_total_m *= float(s_L)
            for f in f_grid:
                for eta_bp in eta_bypass_grid:
                    cap = CaptureModel(eta_bypass=float(eta_bp))
                    vs = VehicleSystem(bg=bg_i, p=p, f_request=float(f))
                    # patch capture model used inside vehicle (segments)
                    vs.capture_model = cap
                    for M in M_cruise_grid:
                        try:
                            snap = vs.evaluate(float(M))
                            T = float(snap.propulsion.F_thrust_N)
                            D = _drag_N(p, float(M))
                            Phi = T - D
                            R_th = float(snap.thermal.hot_spot_K
                                         / max(snap.thermal.T_max_K, 1.0))
                            R_seg_sum = float(np.sum(snap.propulsion.seg.R_segments))
                            feasible = bool(Phi > 0 and R_th < 1.0 and R_seg_sum < 1e-3)
                            score = Phi - 5e3 * R_th - 5e3 * R_seg_sum
                        except Exception:
                            T = D = Phi = score = float("nan")
                            R_th = R_seg_sum = float("nan")
                            feasible = False
                        rows.append(dict(
                            A_throat_scale=s_th, L_scale=s_L,
                            f=f, eta_bypass=eta_bp, M_cruise=M,
                            T_N=T, D_N=D, Phi_N=Phi,
                            R_thermal=R_th, R_seg_sum=R_seg_sum,
                            feasible=feasible, score=score,
                        ))
    return pd.DataFrame(rows)


# ===========================================================================
# Set I — Tier 18: rocket-boost time-to-Mach
# ===========================================================================
def sweep_I_rocket_boost(
    p: Params,
    M_target_grid=(1.4, 1.6, 1.8, 2.0),
    T_boost_scales=(0.75, 1.0, 1.25, 1.5),
    mass_scales=(0.9, 1.0, 1.1),
    t_end_s: float = 120.0,
    dt_s: float = 0.05,
) -> pd.DataFrame:
    """Integrate the existing 1-D dynamics with a rocket-boost thrust
    multiplier and find time-to-target-Mach. Lower is better."""
    from copy import deepcopy

    from .dynamics import accelerate

    rows = []
    for s_T in T_boost_scales:
        for s_m in mass_scales:
            p_i = deepcopy(p)
            p_i.prop.T_boost_N = float(p.prop.T_boost_N * s_T)
            p_i.mission.mass_kg = float(p.mission.mass_kg * s_m)
            traj = accelerate(p_i, t_end_s=t_end_s, dt_s=dt_s, mass_const=False)
            for M_tgt in M_target_grid:
                hits = np.where(traj.M >= M_tgt)[0]
                t_hit = float(traj.t_s[hits[0]]) if len(hits) else float("nan")
                rows.append(dict(
                    T_boost_scale=s_T, mass_scale=s_m, M_target=M_tgt,
                    t_to_M_s=t_hit,
                    fuel_to_M_kg=(float(traj.fuel_burned_kg[hits[0]])
                                  if len(hits) else float("nan")),
                    reached=bool(len(hits) > 0),
                ))
    return pd.DataFrame(rows)


def run_all_sweeps(bg: BasisGeometry, p: Params, fast: bool = True) -> SweepBundle:
    """Run every sweep set with sensible default grids."""
    Mg = mach_grid(n_total=22 if fast else 41,
                   n_transonic=10 if fast else 18)
    return SweepBundle(
        A=sweep_A_thrust_corridor(bg, p, M_grid=Mg),
        B=sweep_B_choking(bg, p, M_grid=Mg),
        C=sweep_C_thermal(bg, p, M_grid=Mg if not fast else mach_grid(n_total=14, n_transonic=6)),
        D=sweep_D_combustion(bg, p),
        E=sweep_E_mixing(bg, p),
        F=sweep_F_stability(bg, p),
        G=sweep_G_full_system(bg, p),
        H=sweep_H_high_mach_cruise(bg, p),
        I=sweep_I_rocket_boost(p),
    )
