"""Propulsion: thrust -> power -> fuel flow via SFC."""
from dataclasses import dataclass

import numpy as np

from .params import Params


@dataclass
class Propulsion:
    T_required_N: np.ndarray
    V_mps: np.ndarray
    P_required_W: np.ndarray
    P_required_kW: np.ndarray
    mfuel_kg_per_hr: np.ndarray
    mfuel_kg_per_s: np.ndarray


def propulsion_model(thrust_required_N, V_mps, p: Params) -> Propulsion:
    T = np.atleast_1d(np.asarray(thrust_required_N, dtype=float))
    V = np.atleast_1d(np.asarray(V_mps, dtype=float))
    P_W = T * V
    mfuel_kgph = p.prop.SFC_kg_per_Nhr * T
    return Propulsion(
        T_required_N=T,
        V_mps=V,
        P_required_W=P_W,
        P_required_kW=P_W / 1000.0,
        mfuel_kg_per_hr=mfuel_kgph,
        mfuel_kg_per_s=mfuel_kgph / 3600.0,
    )
