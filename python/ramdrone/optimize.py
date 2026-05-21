"""Multi-objective design optimisation.

Design vector
-------------
    X = [ R_inlet, R_throat, R_exit, L_nose, L_inlet, L_cyl, L_nozzle,
          fuel_air_ratio, n_inlet_ramps ]

(`n_inlet_ramps` is rounded to int and used to index a precomputed
mixed-compression-recovery curve.)

Objective vector
----------------
    J1 = −∫ Φ(M) dM            (maximise integrated thrust margin)
    J2 = m_total                (minimise vehicle mass)
    J3 = ∫ (SM − SM_target)²    (stability deviation)
    J4 = ∫ (ṁ_in − ṁ_th)²       (flow-matching residual)
    J5 = ∫ (1 − η_in(M)) dM     (inlet shock loss)

Combined scalar objective:

    J = w1·J1 + w2·J2 + w3·J3 + w4·J4 + w5·J5

A `scipy.optimize.differential_evolution` search is used because the
objective has integer/threshold artefacts (number of inlet ramps,
choking flips) that gradient methods handle poorly.
"""
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import differential_evolution

from .aerodynamics import aerodynamics_model
from .atmosphere import atmosphere_model
from .compressibility import stability_curve
from .engine import engine_state
from .inlets import design_optimum_ramps
from .mass import mass_breakdown
from .matching import mass_flow_match
from .params import Params, ramdrone_params


# ---------------------------------------------------------------------------
# Objective evaluation
# ---------------------------------------------------------------------------
@dataclass
class Weights:
    w_perf:  float = 1.0e-2     # J1 (Φ integral)  — N·M units, scale down
    w_mass:  float = 1.0        # J2 (kg)
    w_stab:  float = 5.0e3
    w_match: float = 1.0e-1
    w_shock: float = 5.0e1


@dataclass
class ObjectiveBreakdown:
    J:        float
    J_perf:   float
    J_mass:   float
    J_stab:   float
    J_match:  float
    J_shock:  float
    m_total:  float
    Phi_int:  float
    eta_inlet_avg: float
    SM_rms:   float
    feasible_M_count: int


def evaluate_design(p: Params, M_grid: np.ndarray | None = None,
                    n_ramps: int = 2,
                    sm_target: float = 0.10,
                    weights: Weights = None) -> ObjectiveBreakdown:
    if weights is None:
        weights = Weights()
    if M_grid is None:
        M_grid = np.linspace(p.prop.M_match_lo, p.prop.M_match_hi, 30)

    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    eng = engine_state(M_grid, atm, p)
    aer = aerodynamics_model(M_grid, atm, p, spillage_frac=eng.spillage_frac)
    Phi = eng.T_N - aer.D_N
    Phi_int = float(np.trapezoid(Phi, M_grid))                  # J1

    mb = mass_breakdown(p)
    m_total = mb.m_total_kg                                      # J2

    sc = stability_curve(p, M_grid)
    sm_dev = np.trapezoid((sc.SM - sm_target) ** 2, M_grid)
    SM_rms = float(np.sqrt(np.mean((sc.SM - sm_target) ** 2)))   # J3

    ms = mass_flow_match(p, atm=atm, M_grid=M_grid)
    match_int = float(np.trapezoid(((ms.mdot_in_kgps - ms.mdot_th_kgps)
                                    / np.maximum(ms.mdot_in_kgps, 1e-6)) ** 2,
                                   M_grid))                      # J4

    # Inlet shock loss using mixed-compression recovery at this M
    eta = np.ones_like(M_grid)
    for i, M in enumerate(M_grid):
        d = design_optimum_ramps(float(M), n_ramps=n_ramps)
        eta[i] = d.eta_total
    shock_int = float(np.trapezoid(1.0 - eta, M_grid))           # J5

    J = (weights.w_perf  * (-Phi_int)
       + weights.w_mass  * m_total
       + weights.w_stab  * sm_dev
       + weights.w_match * match_int
       + weights.w_shock * shock_int)

    feasible = int(np.sum((Phi >= 0) & (sc.in_band) & (eta >= p.stab.eta_recovery_min)))
    return ObjectiveBreakdown(
        J=float(J),
        J_perf=float(weights.w_perf * (-Phi_int)),
        J_mass=float(weights.w_mass * m_total),
        J_stab=float(weights.w_stab * sm_dev),
        J_match=float(weights.w_match * match_int),
        J_shock=float(weights.w_shock * shock_int),
        m_total=float(m_total), Phi_int=float(Phi_int),
        eta_inlet_avg=float(eta.mean()),
        SM_rms=SM_rms,
        feasible_M_count=feasible,
    )


# ---------------------------------------------------------------------------
# Design vector ⇆ Params
# ---------------------------------------------------------------------------
DESIGN_VAR_NAMES = [
    "R_inlet", "R_throat", "R_exit",
    "L_nose", "L_inlet", "L_cyl", "L_nozzle",
    "fuel_air_ratio", "n_inlet_ramps",
]


def default_bounds():
    return [
        (0.05, 0.18),     # R_inlet
        (0.04, 0.12),     # R_throat
        (0.05, 0.13),     # R_exit
        (0.20, 0.50),     # L_nose
        (0.30, 0.70),     # L_inlet
        (0.30, 0.80),     # L_cyl
        (0.30, 0.80),     # L_nozzle
        (0.020, 0.045),   # f
        (1.0, 4.0),       # n_inlet_ramps (rounded)
    ]


def vector_to_params(x: np.ndarray, p_seed: Params | None = None) -> tuple:
    if p_seed is None:
        p_seed = ramdrone_params()
    p = ramdrone_params()
    p.geom.R1_inlet_m  = float(x[0])
    p.prop.A_throat_m2 = float(np.pi * x[1] ** 2)
    p.prop.A_exit_m2   = float(np.pi * x[2] ** 2)
    p.geom.R1_nozzle_m = float(x[1])
    p.geom.R2_nozzle_m = float(x[2])
    p.geom.L_nose_m    = float(x[3])
    p.geom.L_inlet_m   = float(x[4])
    p.geom.L_cyl_m     = float(x[5])
    p.geom.L_nozzle_m  = float(x[6])
    p.geom.L_total_m   = (p.geom.L_nose_m + p.geom.L_inlet_m
                          + p.geom.L_cyl_m + p.geom.L_nozzle_m)
    p.prop.fuel_air_ratio = float(x[7])
    n_ramps = int(round(float(x[8])))
    # Inlet complexity penalty: 1 + 0.4·(n−1)
    p.mass.k_inlet_complexity = 1.0 + 0.4 * max(n_ramps - 1, 0)
    return p, n_ramps


# ---------------------------------------------------------------------------
# Optimiser
# ---------------------------------------------------------------------------
@dataclass
class OptimResult:
    x_best: np.ndarray
    p_best: Params
    n_ramps: int
    breakdown: ObjectiveBreakdown
    history: list = field(default_factory=list)
    n_evals: int = 0


def optimise_design(
    weights: Weights | None = None,
    bounds=None,
    M_grid: np.ndarray | None = None,
    sm_target: float = 0.10,
    seed: int = 0,
    maxiter: int = 60,
    popsize: int = 12,
    tol: float = 1e-3,
    workers: int = 1,
) -> OptimResult:
    if weights is None:
        weights = Weights()
    if bounds is None:
        bounds = default_bounds()
    if M_grid is None:
        M_grid = np.linspace(0.5, 3.0, 25)

    history = []
    n = [0]

    def f(x):
        p, n_ramps = vector_to_params(x)
        try:
            br = evaluate_design(p, M_grid=M_grid, n_ramps=n_ramps,
                                 sm_target=sm_target, weights=weights)
        except Exception:
            return 1e9
        n[0] += 1
        history.append(br.J)
        return br.J

    res = differential_evolution(
        f, bounds=bounds, seed=seed, maxiter=maxiter, popsize=popsize,
        tol=tol, workers=workers, polish=False, updating="deferred",
    )

    p_best, n_ramps = vector_to_params(res.x)
    br = evaluate_design(p_best, M_grid=M_grid, n_ramps=n_ramps,
                         sm_target=sm_target, weights=weights)
    return OptimResult(
        x_best=res.x, p_best=p_best, n_ramps=n_ramps,
        breakdown=br, history=history, n_evals=n[0],
    )
