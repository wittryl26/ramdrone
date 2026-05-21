"""Full thermodynamic ramjet engine model (station-by-station).

Stations
--------
0  freestream
1  inlet exit  (after recovery loss)
4  combustor exit  (after heat addition + ΔP loss)
e  nozzle exit

Equations (registry / standard ramjet)::

    T0_inf   = T · (1 + (γ−1)/2 · M²)
    P0_inf   = P · (1 + (γ−1)/2 · M²)^(γ/(γ−1))
    η_in(M)  = 0.98                          (M < 1)
               1 − 0.075·(M − 1)^1.35        (M ≥ 1)
    P0_in    = P0_inf · η_in(M)
    T0_in    = T0_inf                        (adiabatic inlet)

    T0_out   = T0_in + η_comb · f · LHV / (cp · (1 + f))
    T0_out  ← min(T0_out, T_max)             (thermal limit)
    P0_out   = P0_in · (1 − ΔP_comb)

    A_capture = π · R1_inlet²
    ṁ_in      = ρ · V · A_capture · η_in
    K         = √(γ/R) · (2/(γ+1))^((γ+1)/(2(γ−1)))
    ṁ_max     = A_throat · P0_out · K / √T0_out          (choked-throat limit)
    ṁ_engine  = min(ṁ_in, ṁ_max)
    ṁ_fuel    = f · ṁ_engine

    P_exit    = P_∞                          (ideal expansion assumption)
    V_exit    = √[ 2 cp T0_out (1 − (P_exit/P0_out)^((γ−1)/γ)) ]

    T_core    = ṁ_engine · (V_exit − V0)     (pressure-matched)
    T(M)      = T_boost          if M < M_takeover
                T_core(M)        otherwise
    T0_thrust = T · (1 + (γ−1)/2 M²)         (stagnation thrust, reported)

    spillage   C_D,spill = k · (1 − ṁ_engine / ṁ_in)
"""
from dataclasses import dataclass

import numpy as np

from .atmosphere import Atmosphere
from .params import Params


def _A_throat(p: Params) -> float:
    return p.prop.A_throat_m2 if p.prop.A_throat_m2 > 0 else np.pi * p.geom.R1_nozzle_m ** 2


def _A_exit(p: Params) -> float:
    return p.prop.A_exit_m2 if p.prop.A_exit_m2 > 0 else np.pi * p.geom.R2_nozzle_m ** 2


def inlet_recovery(M, p: Params) -> np.ndarray:
    """η_in(M): 0.98 subsonic, 1 − 0.075·(M−1)^1.35 supersonic (mil-spec curve)."""
    M = np.atleast_1d(np.asarray(M, dtype=float))
    eta = np.where(M < 1.0, 0.98, 1.0 - 0.075 * np.maximum(M - 1.0, 0.0) ** 1.35)
    return np.clip(eta, 0.0, 1.0)


@dataclass
class EngineState:
    M: np.ndarray
    V0_mps: np.ndarray
    # Freestream stagnation
    T0_inf_K: np.ndarray
    P0_inf_Pa: np.ndarray
    # Inlet exit
    eta_inlet: np.ndarray
    T0_in_K: np.ndarray
    P0_in_Pa: np.ndarray
    # Combustor exit
    f: float
    f_actual: np.ndarray            # zero in boost mode
    T0_out_K: np.ndarray
    P0_out_Pa: np.ndarray
    T_limited: np.ndarray           # bool, T_max clipped
    # Mass flow
    A_capture_m2: float
    A_throat_m2: float
    A_exit_m2: float
    K_choke: float
    mdot_in_kgps: np.ndarray
    mdot_max_kgps: np.ndarray
    mdot_engine_kgps: np.ndarray
    mdot_fuel_kgps: np.ndarray
    choked: np.ndarray              # bool
    spillage_frac: np.ndarray       # (mdot_in − mdot_engine) / mdot_in
    # Nozzle / thrust
    V_exit_mps: np.ndarray
    T_core_N: np.ndarray
    T_N: np.ndarray
    T0_thrust_N: np.ndarray
    mode: np.ndarray                # 0=boost, 1=ramjet
    # Energy consistency
    P_thrust_W: np.ndarray
    P_fuel_W: np.ndarray
    eta_overall: np.ndarray


def engine_state(M, atm: Atmosphere, p: Params) -> EngineState:
    M = np.atleast_1d(np.asarray(M, dtype=float))
    g, cp, R = p.const.gamma, p.const.cp_J_per_kgK, p.const.R_J_per_kgK
    V0 = M * atm.a_mps
    T_inf, P_inf, rho = atm.T_inf_K, atm.p_inf_Pa, atm.rho_kgpm3

    # ---- freestream stagnation ----
    factor = 1.0 + 0.5 * (g - 1.0) * M ** 2
    T0_inf = T_inf * factor
    P0_inf = P_inf * factor ** (g / (g - 1.0))

    # ---- inlet ----
    eta_in = inlet_recovery(M, p)
    P0_in = P0_inf * eta_in
    T0_in = T0_inf

    # ---- combustor ----
    f = p.prop.fuel_air_ratio
    dT_comb = p.prop.eta_comb * f * p.prop.LHV_J_per_kg / (cp * (1.0 + f))
    T0_out_unlim = T0_in + dT_comb
    T0_out = np.minimum(T0_out_unlim, p.prop.T_max_K)
    T_limited = T0_out_unlim > p.prop.T_max_K
    P0_out = P0_in * (1.0 - p.prop.dP_comb)

    # ---- mass flow ----
    A_cap = np.pi * p.geom.R1_inlet_m ** 2
    A_th  = _A_throat(p)
    A_ex  = _A_exit(p)
    mdot_in = rho * V0 * A_cap * eta_in
    K = np.sqrt(g / R) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
    mdot_max = A_th * P0_out * K / np.sqrt(np.maximum(T0_out, 1.0))
    mdot_eng = np.minimum(mdot_in, mdot_max)
    choked   = mdot_max < mdot_in
    spill    = np.where(mdot_in > 0, 1.0 - mdot_eng / mdot_in, 0.0)
    mdot_fuel_ramjet = f * mdot_eng

    # ---- nozzle (ideal expansion, P_exit = P_∞) ----
    pr = np.clip(P_inf / np.maximum(P0_out, 1.0), 0.0, 1.0)
    V_exit = np.sqrt(np.maximum(2.0 * cp * T0_out * (1.0 - pr ** ((g - 1.0) / g)), 0.0))

    T_core = mdot_eng * (V_exit - V0)

    # ---- piecewise boost vs ramjet ----
    boost = M < p.prop.M_takeover
    T_thrust = np.where(boost, p.prop.T_boost_N, T_core)
    mode = np.where(boost, 0, 1)
    mdot_fuel = np.where(boost, 0.0, mdot_fuel_ramjet)
    f_actual = np.where(boost, 0.0, f)

    T0_thrust = T_thrust * factor

    # ---- energy consistency ----
    P_thr  = T_thrust * V0
    P_fuel = mdot_fuel * p.prop.LHV_J_per_kg
    with np.errstate(divide="ignore", invalid="ignore"):
        eta_overall = np.where(P_fuel > 0, P_thr / np.where(P_fuel > 0, P_fuel, 1.0), 0.0)

    return EngineState(
        M=M, V0_mps=V0,
        T0_inf_K=T0_inf, P0_inf_Pa=P0_inf,
        eta_inlet=eta_in, T0_in_K=T0_in, P0_in_Pa=P0_in,
        f=f, f_actual=f_actual,
        T0_out_K=T0_out, P0_out_Pa=P0_out, T_limited=T_limited,
        A_capture_m2=float(A_cap), A_throat_m2=float(A_th), A_exit_m2=float(A_ex),
        K_choke=float(K),
        mdot_in_kgps=mdot_in, mdot_max_kgps=mdot_max, mdot_engine_kgps=mdot_eng,
        mdot_fuel_kgps=mdot_fuel, choked=choked, spillage_frac=spill,
        V_exit_mps=V_exit, T_core_N=T_core, T_N=T_thrust, T0_thrust_N=T0_thrust,
        mode=mode,
        P_thrust_W=P_thr, P_fuel_W=P_fuel, eta_overall=eta_overall,
    )
