"""Compressibility-consistent area rule and inlet shock positioning.

This module couples geometry to compressible flow behaviour, replacing the
purely geometric "ΔA smoothness" metric with a Mach-aware rule.

1. Compressibility-corrected area function
------------------------------------------

For a quasi-1D isentropic stream, the local Mach M(x) along a duct of
area A(x) is the (subsonic or supersonic) root of the area–Mach relation::

    A(x) / A*  =  (1/M) · [ (2/(γ+1)) · (1 + (γ−1)/2 · M²) ]^((γ+1)/(2(γ−1)))

where A* is the sonic throat area. The compressibility-corrected area is::

    Φ_A(x) = A(x) · (1 + (γ−1)/2 · M(x)²)^(−(γ+1)/(2(γ−1)))

`d Φ_A / d x` smooth (no jumps, low |d²|) ⇒ no shock-seeding from geometry.

2. Normal-shock recovery
------------------------

Standing normal shock at upstream Mach M1::

    M2² = (1 + (γ−1)/2 · M1²) / (γ M1² − (γ−1)/2)
    P2/P1 = 1 + (2γ/(γ+1)) · (M1² − 1)
    P02/P01 = [ ((γ+1)M1²) / (2 + (γ−1)M1²) ]^(γ/(γ−1))
              · [ (γ+1) / (2γ M1² − (γ−1)) ]^(1/(γ−1))

The shock sits at the point along the inlet where the local supersonic
M(x) returns to 1 — for a converging inlet that is the throat. We
require ``η_recovery ≥ η_recovery_min``.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from .geometry import area_actual
from .params import Params


# ---------------------------------------------------------------------------
# Quasi-1D area–Mach relation
# ---------------------------------------------------------------------------
def _area_ratio(M: np.ndarray, gamma: float) -> np.ndarray:
    """A/A* for given local Mach (isentropic)."""
    M = np.maximum(np.asarray(M, dtype=float), 1e-6)
    g = gamma
    return (1.0 / M) * ((2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * M ** 2)) ** (
        (g + 1.0) / (2.0 * (g - 1.0))
    )


def mach_from_area_ratio(AoverAstar: float, gamma: float, supersonic: bool) -> float:
    """Invert A/A* = f(M). Returns subsonic root if supersonic=False."""
    AoverAstar = float(AoverAstar)
    if AoverAstar <= 1.0 + 1e-9:
        return 1.0
    f = lambda M: _area_ratio(M, gamma) - AoverAstar
    if supersonic:
        return float(brentq(f, 1.0 + 1e-6, 50.0))
    return float(brentq(f, 1e-4, 1.0 - 1e-6))


def mach_distribution(x: np.ndarray, A: np.ndarray, A_star: float,
                      gamma: float, branch: str = "subsonic") -> np.ndarray:
    """Solve M(x) along a duct given A(x), throat area A*, and branch."""
    M = np.empty_like(A, dtype=float)
    sup = (branch == "supersonic")
    for i, Ai in enumerate(A):
        ratio = max(Ai / A_star, 1.0)
        M[i] = mach_from_area_ratio(ratio, gamma, supersonic=sup)
    return M


# ---------------------------------------------------------------------------
# Normal-shock relations
# ---------------------------------------------------------------------------
def normal_shock(M1: float, gamma: float = 1.4):
    """Return (M2, P2/P1, T2/T1, P02/P01) for a normal shock at M1>1."""
    M1 = max(float(M1), 1.0 + 1e-6)
    g = gamma
    M2sq = (1.0 + 0.5 * (g - 1.0) * M1 ** 2) / (g * M1 ** 2 - 0.5 * (g - 1.0))
    M2 = float(np.sqrt(M2sq))
    P21 = 1.0 + (2.0 * g / (g + 1.0)) * (M1 ** 2 - 1.0)
    T21 = (1.0 + 0.5 * (g - 1.0) * M1 ** 2) * (2.0 * g * M1 ** 2 - (g - 1.0)) \
          / ((g + 1.0) ** 2 / 2.0 * M1 ** 2)
    P0_ratio = (((g + 1.0) * M1 ** 2) / (2.0 + (g - 1.0) * M1 ** 2)) ** (g / (g - 1.0)) \
               * ((g + 1.0) / (2.0 * g * M1 ** 2 - (g - 1.0))) ** (1.0 / (g - 1.0))
    return M2, float(P21), float(T21), float(P0_ratio)


# ---------------------------------------------------------------------------
# Compressibility state
# ---------------------------------------------------------------------------
@dataclass
class CompressibilityState:
    x: np.ndarray
    A: np.ndarray
    A_star: float
    branch: str
    M_local: np.ndarray
    p_over_p0: np.ndarray
    Phi_A: np.ndarray            # compressibility-corrected area
    dPhi_dx: np.ndarray
    d2Phi_dx2: np.ndarray
    smoothness_metric: float     # ∫|d²Φ_A/dx²| dx — lower is smoother
    # Shock data
    M_freestream: float
    M2_post_shock: float
    eta_recovery: float
    eta_recovery_min: float
    recovery_ok: bool
    x_shock_m: float             # location of M=1 along x (NaN if none)


def _local_pressure_ratio(M: np.ndarray, gamma: float) -> np.ndarray:
    """p/p0 isentropic."""
    return (1.0 + 0.5 * (gamma - 1.0) * M ** 2) ** (-gamma / (gamma - 1.0))


def compressibility_state(p: Params, M_inf: float, n: int = 401,
                          branch: str = "subsonic") -> CompressibilityState:
    """Compute compressibility-corrected area + shock recovery for a vehicle.

    The duct A(x) used here is the *external* area profile. We treat A_star
    as the smallest actual area along the body (the engine throat region of
    the contour).
    """
    g = p.const.gamma
    x = np.linspace(0.0, p.geom.L_total_m, n)
    A = area_actual(x, p)
    # A* = registry throat area (engine throat); minimum of A(x) is just the nose tip.
    A_star = float(np.pi * (p.geom.D_throat_m / 2.0) ** 2)
    # For the area-Mach inversion, floor A(x) at A* (the contour ahead of the
    # inlet has nothing to do with the engine streamtube — we just need a
    # consistent A(x)/A* curve).
    A_for_inv = np.maximum(A, A_star)
    M_local = mach_distribution(x, A_for_inv, A_star, g, branch=branch)
    p_p0 = _local_pressure_ratio(M_local, g)

    exp_pow = -(g + 1.0) / (2.0 * (g - 1.0))
    Phi = A * (1.0 + 0.5 * (g - 1.0) * M_local ** 2) ** exp_pow
    dPhi  = np.gradient(Phi, x)
    d2Phi = np.gradient(dPhi, x)
    smoothness = float(np.trapezoid(np.abs(d2Phi), x))

    # Normal-shock recovery for the freestream Mach
    if M_inf > 1.0:
        M2, _, _, P0_ratio = normal_shock(M_inf, g)
    else:
        M2, P0_ratio = float(M_inf), 1.0
    recovery_ok = P0_ratio >= p.stab.eta_recovery_min

    # Shock x-position: first x where supersonic root of M(x) returns to ~1
    if branch == "supersonic":
        crossing = np.where(np.diff(np.sign(M_local - 1.0)) != 0)[0]
        x_shock = float(x[crossing[0]]) if crossing.size else float("nan")
    else:
        # subsonic branch — shock implicitly at the contour throat
        x_shock = float(x[int(np.argmin(A))])

    return CompressibilityState(
        x=x, A=A, A_star=A_star, branch=branch,
        M_local=M_local, p_over_p0=p_p0,
        Phi_A=Phi, dPhi_dx=dPhi, d2Phi_dx2=d2Phi,
        smoothness_metric=smoothness,
        M_freestream=float(M_inf),
        M2_post_shock=M2,
        eta_recovery=P0_ratio,
        eta_recovery_min=float(p.stab.eta_recovery_min),
        recovery_ok=bool(recovery_ok),
        x_shock_m=x_shock,
    )


# ---------------------------------------------------------------------------
# Mach-dependent CP / CG / static margin
# ---------------------------------------------------------------------------
@dataclass
class StabilityCurve:
    M: np.ndarray
    CP_m: np.ndarray
    CG_m: np.ndarray
    SM: np.ndarray
    in_band: np.ndarray          # bool, sm_min ≤ SM ≤ sm_max
    sm_min: float
    sm_max: float


def stability_curve(p: Params, M_grid: np.ndarray | None = None,
                    fuel_remaining: float = 1.0) -> StabilityCurve:
    """CP(M) = (cp_frac + k1·M + k2·M²)·L,  CG(M) = (cg_frac + drift·(1−f))·L."""
    if M_grid is None:
        M_grid = np.linspace(0.05, 3.0, 200)
    M = np.atleast_1d(np.asarray(M_grid, dtype=float))
    L = p.geom.L_total_m
    s = p.stab
    CP = (s.cp_frac + s.cp_k1 * M + s.cp_k2 * M ** 2) * L
    CG = np.full_like(M, (s.cg_frac + s.cg_drift * (1.0 - fuel_remaining)) * L)
    SM = (CP - CG) / L
    in_band = (SM >= s.sm_min) & (SM <= s.sm_max)
    return StabilityCurve(M=M, CP_m=CP, CG_m=CG, SM=SM, in_band=in_band,
                          sm_min=s.sm_min, sm_max=s.sm_max)
