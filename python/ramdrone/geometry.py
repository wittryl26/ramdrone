"""Geometry: piecewise diameter profile, surface areas, smoothness factor.

Implements the **Geometry Surface Parameters**, **Diameter Function D(x)**,
**Smoothed Area Function**, and **Smoothness Factor** sections of
`Ram-drone - Registry.csv`.
"""
from dataclasses import asdict, dataclass
from math import hypot, pi
from typing import Tuple

import numpy as np

from .params import Params


# ------------------------------------------------------------------ #
# Diameter & area profiles                                           #
# ------------------------------------------------------------------ #
def diameter_profile(x, p: Params) -> np.ndarray:
    """Piecewise D(x) from registry.

    Nose   0      → L_nose            : D_max · sqrt(x / L_nose)
    Inlet  L_nose → L_nose+L_inlet    : linear D_max → D_cyl
    Body   ...    → L_nose+L_inlet+L_cyl : D_cyl
    Nozzle ...    → L_total           : linear D_cyl → D_exit
    """
    g = p.geom
    x = np.atleast_1d(np.asarray(x, dtype=float))

    x_inlet = g.L_nose_m
    x_body  = g.L_nose_m + g.L_inlet_m
    x_noz   = g.L_nose_m + g.L_inlet_m + g.L_cyl_m
    x_end   = g.L_total_m

    D = np.empty_like(x)
    nose   = x <= x_inlet
    inlet  = (x > x_inlet) & (x <= x_body)
    body   = (x > x_body)  & (x <= x_noz)
    nozzle = x > x_noz

    D[nose]   = g.D_max_m * np.sqrt(np.clip(x[nose] / g.L_nose_m, 0.0, 1.0))
    D[inlet]  = g.D_max_m - (g.D_max_m - g.D_cyl_m) * (x[inlet] - x_inlet) / g.L_inlet_m
    D[body]   = g.D_cyl_m
    D[nozzle] = g.D_cyl_m + (g.D_exit_m - g.D_cyl_m) * (x[nozzle] - x_noz) / g.L_nozzle_m
    # Clamp final point exactly.
    D[x >= x_end] = g.D_exit_m
    return D


def area_actual(x, p: Params) -> np.ndarray:
    return pi * (diameter_profile(x, p) / 2.0) ** 2


def _smoothstep(s: np.ndarray) -> np.ndarray:
    s = np.clip(s, 0.0, 1.0)
    return 3 * s ** 2 - 2 * s ** 3


def area_smooth(x, p: Params) -> np.ndarray:
    """Piecewise smoothstep envelope from registry."""
    g = p.geom
    x = np.atleast_1d(np.asarray(x, dtype=float))

    A_max  = pi * (g.D_max_m  / 2) ** 2
    A_exit = pi * (g.D_exit_m / 2) ** 2

    x_mid = g.L_nose_m + g.L_inlet_m       # 0.75 by default
    L_aft = g.L_total_m - x_mid            # 1.05 by default

    A = np.empty_like(x)
    fwd = x <= x_mid
    aft = ~fwd

    s1 = x[fwd] / x_mid
    A[fwd] = A_max * _smoothstep(s1)

    s2 = (x[aft] - x_mid) / L_aft
    A[aft] = A_max - (A_max - A_exit) * _smoothstep(s2)
    return A


def smoothness_factor(p: Params, n: int = 1001) -> Tuple[float, float, float]:
    """Curvature-based smoothness, a proxy for area-rule shock penalty.

    Slope discontinuities in A(x) are exactly where a body radiates
    extra wave drag. We compare the integrated absolute curvature of
    the actual area distribution to that of its own smoothstep
    envelope (the gentlest A(x) that hits the same key diameters):

        S = ∫|d²A_smooth/dx²| dx  /  ∫|d²A_actual/dx²| dx,
            clamped to [0.5, 1.0]

    A body matching the envelope exactly → S = 1.
    A body with sharp corners or singular curvature → S < 1.

    Returns (S, curv_actual, curv_smooth).
    """
    x = np.linspace(0.0, p.geom.L_total_m, n)
    A_act = area_actual(x, p)
    A_smo = area_smooth(x, p)

    curv_act = float(np.trapezoid(np.abs(np.gradient(np.gradient(A_act, x), x)), x))
    curv_smo = float(np.trapezoid(np.abs(np.gradient(np.gradient(A_smo, x), x)), x))

    S_raw = curv_smo / curv_act if curv_act > 0 else 1.0
    S = float(np.clip(S_raw, 0.5, 1.0))
    return S, curv_act, curv_smo


# ------------------------------------------------------------------ #
# Surface areas (registry formulas, no end caps)                     #
# ------------------------------------------------------------------ #
@dataclass
class Geometry:
    Lslant_inlet_m: float
    Lslant_spike_m: float
    Lslant_nozzle_m: float
    S_cyl_m2: float
    S_nose_m2: float
    S_inlet_outer_m2: float
    S_spike_m2: float
    S_inlet_m2: float
    S_nozzle_m2: float
    S_wet_m2: float
    A_ref_m2: float
    A_base_m2: float
    LD_ratio: float
    smoothness_S: float

    def to_dict(self) -> dict:
        return asdict(self)


def geometry_model(p: Params) -> Geometry:
    g = p.geom

    # Slant lengths (registry).
    Lslant_inlet  = hypot(g.R1_inlet_m  - g.R2_inlet_m,  g.L_inlet_m)
    Lslant_spike  = hypot(g.R_base_m,                    g.L_spike_m)
    Lslant_nozzle = hypot(g.R1_nozzle_m - g.R2_nozzle_m, g.L_nozzle_m)

    # Surface areas (registry — no end caps).
    R_nose = g.D_max_m / 2.0
    S_cyl         = pi * g.D_cyl_m * g.L_cyl_m
    S_nose        = pi * R_nose * hypot(R_nose, g.L_nose_m)
    S_inlet_outer = pi * (g.R1_inlet_m + g.R2_inlet_m) * Lslant_inlet
    S_spike       = pi * g.R_base_m * Lslant_spike
    S_inlet       = S_inlet_outer + S_spike
    S_nozzle      = pi * (g.R1_nozzle_m + g.R2_nozzle_m) * Lslant_nozzle
    S_wet         = S_nose + S_inlet + S_cyl + S_nozzle

    A_ref  = pi / 4 * g.D_max_m ** 2
    A_base = pi * g.R_base_m ** 2
    LD     = g.L_total_m / g.D_max_m
    S, _, _ = smoothness_factor(p)

    return Geometry(
        Lslant_inlet_m=Lslant_inlet,
        Lslant_spike_m=Lslant_spike,
        Lslant_nozzle_m=Lslant_nozzle,
        S_cyl_m2=S_cyl,
        S_nose_m2=S_nose,
        S_inlet_outer_m2=S_inlet_outer,
        S_spike_m2=S_spike,
        S_inlet_m2=S_inlet,
        S_nozzle_m2=S_nozzle,
        S_wet_m2=S_wet,
        A_ref_m2=A_ref,
        A_base_m2=A_base,
        LD_ratio=LD,
        smoothness_S=S,
    )
