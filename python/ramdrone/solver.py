"""Unified flow-matched geometry evaluator.

Brings together:
  - propulsion (engine_state)
  - aerodynamics (aerodynamics_model)
  - mass-flow matching (mass_flow_match)
  - compressibility (compressibility_state)
  - stability  (stability_curve)

`feasibility_objective(p, M_grid)` evaluates the multi-condition objective::

    J = Σ_M [ (ṁ_in − ṁ_th)²
            + α_thrust · max(0, D − T)²
            + α_shock  · max(0, η_min − η_recovery)²
            + α_stab   · ( max(0, sm_min − SM)² + max(0, SM − sm_max)² ) ]

`solve_throat_area(p, M_grid)` performs a 1-D scan over `A_throat` and
returns the area minimising the matching residual over the envelope —
the simplest possible instance of the geometry-inversion idea.
"""
from dataclasses import dataclass

import numpy as np

from .aerodynamics import aerodynamics_model
from .atmosphere import atmosphere_model, Atmosphere
from .compressibility import compressibility_state, stability_curve
from .engine import engine_state
from .matching import mass_flow_match
from .params import Params


@dataclass
class FeasibilityScore:
    M: np.ndarray
    J: float                       # total objective
    J_match: float                 # mass-flow residual
    J_thrust: float                # T<D penalty
    J_shock: float                 # shock-recovery penalty
    J_stab: float                  # static-margin penalty
    # diagnostic vectors
    T_N: np.ndarray
    D_N: np.ndarray
    mdot_in: np.ndarray
    mdot_th: np.ndarray
    SM: np.ndarray
    eta_recovery: np.ndarray
    in_thrust: np.ndarray          # bool: T ≥ D
    in_stab: np.ndarray            # bool: SM in [sm_min, sm_max]
    in_shock: np.ndarray           # bool: η_recovery ≥ η_min
    feasible: np.ndarray           # all three


def feasibility_objective(
    p: Params,
    M_grid: np.ndarray | None = None,
    atm: Atmosphere | None = None,
    alpha_thrust: float = 1.0,
    alpha_shock: float  = 5e3,
    alpha_stab: float   = 5e3,
) -> FeasibilityScore:
    if atm is None:
        atm = atmosphere_model(p.mission.cruise_alt_m, p)
    if M_grid is None:
        M_grid = np.linspace(p.prop.M_match_lo, p.prop.M_match_hi, 80)
    M = np.atleast_1d(np.asarray(M_grid, dtype=float))

    # propulsion + spillage-aware drag
    eng = engine_state(M, atm, p)
    aer = aerodynamics_model(M, atm, p, spillage_frac=eng.spillage_frac)

    # matching residual
    ms = mass_flow_match(p, atm=atm, M_grid=M)
    match_residual = (ms.mdot_in_kgps - ms.mdot_th_kgps) / np.maximum(ms.mdot_in_kgps, 1e-6)
    J_match = float(np.sum(match_residual ** 2))

    # thrust deficit
    deficit = np.maximum(aer.D_N - eng.T_N, 0.0)
    J_thrust = float(alpha_thrust * np.sum((deficit / np.maximum(eng.T_N, 1.0)) ** 2))
    in_thrust = eng.T_N >= aer.D_N

    # shock recovery (per-Mach, normal-shock approximation)
    eta_rec = np.ones_like(M)
    for i, Mi in enumerate(M):
        if Mi > 1.0:
            cs = compressibility_state(p, float(Mi), n=51)
            eta_rec[i] = cs.eta_recovery
    in_shock = eta_rec >= p.stab.eta_recovery_min
    J_shock = float(alpha_shock * np.sum(np.maximum(p.stab.eta_recovery_min - eta_rec, 0.0) ** 2))

    # stability
    sc = stability_curve(p, M)
    SM = sc.SM
    sm_lo, sm_hi = p.stab.sm_min, p.stab.sm_max
    J_stab = float(alpha_stab * np.sum(
        np.maximum(sm_lo - SM, 0.0) ** 2 + np.maximum(SM - sm_hi, 0.0) ** 2
    ))
    in_stab = (SM >= sm_lo) & (SM <= sm_hi)

    feasible = in_thrust & in_shock & in_stab

    return FeasibilityScore(
        M=M, J=J_match + J_thrust + J_shock + J_stab,
        J_match=J_match, J_thrust=J_thrust, J_shock=J_shock, J_stab=J_stab,
        T_N=eng.T_N, D_N=aer.D_N,
        mdot_in=ms.mdot_in_kgps, mdot_th=ms.mdot_th_kgps,
        SM=SM, eta_recovery=eta_rec,
        in_thrust=in_thrust, in_stab=in_stab, in_shock=in_shock,
        feasible=feasible,
    )


@dataclass
class ThroatScan:
    A_throat_m2: np.ndarray
    J: np.ndarray
    J_match: np.ndarray
    J_thrust: np.ndarray
    n_feasible: np.ndarray
    A_best_m2: float
    J_best: float


def solve_throat_area(
    p: Params,
    A_throat_grid_m2: np.ndarray | None = None,
    M_grid: np.ndarray | None = None,
) -> ThroatScan:
    """Scan A_throat → pick the value that minimises J over `M_grid`.

    Pure search; no derivatives. Returns the best `A_throat` and the
    objective curve.
    """
    if A_throat_grid_m2 is None:
        A_throat_grid_m2 = np.pi * np.linspace(0.04, 0.12, 25) ** 2
    A_grid = np.asarray(A_throat_grid_m2, dtype=float)

    J = np.empty_like(A_grid)
    J_m = np.empty_like(A_grid); J_t = np.empty_like(A_grid); n_ok = np.zeros_like(A_grid)

    base = p
    A_throat_orig = base.prop.A_throat_m2
    try:
        for i, A in enumerate(A_grid):
            base.prop.A_throat_m2 = float(A)
            s = feasibility_objective(base, M_grid=M_grid)
            J[i]   = s.J
            J_m[i] = s.J_match
            J_t[i] = s.J_thrust
            n_ok[i] = int(s.feasible.sum())
    finally:
        base.prop.A_throat_m2 = A_throat_orig

    i_best = int(np.argmin(J))
    return ThroatScan(
        A_throat_m2=A_grid, J=J, J_match=J_m, J_thrust=J_t,
        n_feasible=n_ok,
        A_best_m2=float(A_grid[i_best]), J_best=float(J[i_best]),
    )
