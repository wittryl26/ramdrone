"""Atmospheric model: CSV constants near 8 km, ISA troposphere otherwise."""
from dataclasses import dataclass
from typing import Optional

import numpy as np

from .params import Params, ramdrone_params


@dataclass
class Atmosphere:
    rho_kgpm3: float
    a_mps: float
    mu_kgpms: float
    p_inf_Pa: float
    T_inf_K: float


def atmosphere_model(altitude_m: float, p: Optional[Params] = None) -> Atmosphere:
    if p is None:
        p = ramdrone_params()

    if abs(altitude_m - p.mission.cruise_alt_m) < 50:
        return Atmosphere(
            rho_kgpm3=p.atmo.rho_kgpm3,
            a_mps=p.atmo.a_mps,
            mu_kgpms=p.atmo.mu_kgpms,
            p_inf_Pa=p.atmo.p_ambient_Pa,
            T_inf_K=p.atmo.T_ambient_K,
        )

    # ISA troposphere (h <= 11 000 m).
    T0, P0, L = 288.15, 101325.0, 0.0065
    R, gamma, g0 = 287.05, 1.4, 9.80665
    T = T0 - L * altitude_m
    P = P0 * (T / T0) ** (g0 / (R * L))
    rho = P / (R * T)
    a = np.sqrt(gamma * R * T)

    # Sutherland's law.
    mu_ref, T_ref, S = 1.716e-5, 273.15, 110.4
    mu = mu_ref * (T / T_ref) ** 1.5 * (T_ref + S) / (T + S)

    return Atmosphere(rho_kgpm3=float(rho), a_mps=float(a),
                      mu_kgpms=float(mu), p_inf_Pa=float(P),
                      T_inf_K=float(T))
