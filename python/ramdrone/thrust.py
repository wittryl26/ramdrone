"""Ramjet thrust model.

Equations (registry / standard ramjet relations):

    A_capture   = π · R1_inlet²
    η_inlet(M)  = max(0, η_peak − k · (M − 1)²)            [η_peak=0.9, k=0.2]
    ṁ_air       = ρ · V0 · A_capture · η_inlet(M)
    f           = ṁ_fuel / ṁ_air                          (≈ 0.02 – 0.05)
    V_exit      = √( V0² + 2 · η_comb · f · LHV )
    T_ramjet    = ṁ_air · (V_exit − V0)            (pressure-matched: P_exit = P_∞)
    T_boost     = const                            (rocket / sled, used below M_takeover)
    T(M)        = T_boost                if M < M_takeover
                  T_ramjet(M)            otherwise
    T0          = T · (1 + (γ−1)/2 · M²)           (stagnation thrust, reported only)
"""
from dataclasses import dataclass

import numpy as np

from .atmosphere import Atmosphere
from .params import Params


@dataclass
class Thrust:
    M: np.ndarray
    V0_mps: np.ndarray
    A_capture_m2: float
    eta_inlet: np.ndarray
    mdot_air_kgps: np.ndarray
    mdot_fuel_kgps: np.ndarray
    V_exit_mps: np.ndarray
    T_ramjet_N: np.ndarray
    T_N: np.ndarray            # piecewise: boost below M_takeover, ramjet above
    T0_N: np.ndarray           # stagnation thrust (reported)
    mode: np.ndarray           # 0 = boost, 1 = ramjet


def thrust_model(M, atm: Atmosphere, p: Params, gamma: float = 1.4) -> Thrust:
    M = np.atleast_1d(np.asarray(M, dtype=float))
    V0 = M * atm.a_mps

    A_cap = np.pi * p.geom.R1_inlet_m ** 2
    eta_inlet = np.maximum(
        0.0,
        p.prop.inlet_eta_peak - p.prop.inlet_eta_k * (M - 1.0) ** 2,
    )

    mdot_air  = atm.rho_kgpm3 * V0 * A_cap * eta_inlet
    f         = p.prop.fuel_air_ratio
    mdot_fuel = f * mdot_air

    V_exit = np.sqrt(V0 ** 2 + 2.0 * p.prop.eta_comb * f * p.prop.LHV_J_per_kg)
    T_ramjet = mdot_air * (V_exit - V0)

    boost = M < p.prop.M_takeover
    T = np.where(boost, p.prop.T_boost_N, T_ramjet)
    mode = np.where(boost, 0, 1)

    T0 = T * (1.0 + (gamma - 1.0) / 2.0 * M ** 2)

    return Thrust(
        M=M, V0_mps=V0, A_capture_m2=float(A_cap),
        eta_inlet=eta_inlet, mdot_air_kgps=mdot_air, mdot_fuel_kgps=mdot_fuel,
        V_exit_mps=V_exit, T_ramjet_N=T_ramjet, T_N=T, T0_N=T0, mode=mode,
    )
