"""Inverse mapping  G : Y → X.

Given a target Pareto coordinate

    Y_target = (M_max, m_total, eta_propulsive, SM_variance, inlet_loss)

solve for the spline control radii X = (a₀, …, a₅, L, θ, f, n_ramps)
that produce a *closure-feasible* vehicle whose Pareto coordinates land
on Y_target.

We do **not** treat this as five independent equations and five
unknowns — there are too many ways to fail closure. We minimise the
weighted residual

    J(X) = ‖Y(X) − Y_target‖²
         + λ_F · ‖F_closure(X)‖²
         + λ_S · curvature_penalty(X)
         + λ_M · monotonicity_penalty(X)
         + λ_C · contraction_penalty(X)

with `scipy.optimize.differential_evolution` so the integer-rounded
n_ramps and the threshold flips inside `closure_state` don't trip up a
gradient method.
"""
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import differential_evolution

from .aerodynamics import aerodynamics_model
from .atmosphere import atmosphere_model
from .closure import closure_state
from .compressibility import stability_curve
from .engine import engine_state
from .geometry_basis import (
    STATION_FRACTIONS, BasisGeometry, smoothness_score,
)
from .mass import mass_breakdown


# ---------------------------------------------------------------------------
# Pareto target / weights
# ---------------------------------------------------------------------------
@dataclass
class ParetoTarget:
    M_max:          float = 2.0
    m_total_kg:     float = 30.0
    eta_propulsive: float = 0.40
    SM_target:      float = 0.10
    inlet_loss:     float = 0.10        # 1 − η_inlet


@dataclass
class InverseWeights:
    w_M:        float = 4.0
    w_mass:     float = 0.02            # mass is in kg, scale down
    w_eta:      float = 4.0
    w_SM:       float = 100.0
    w_inlet:    float = 4.0
    w_closure:  float = 1.0
    w_smooth:   float = 0.5
    w_monotone: float = 50.0
    w_contract: float = 5.0


# ---------------------------------------------------------------------------
# Decode design vector → BasisGeometry
# ---------------------------------------------------------------------------
DESIGN_BOUNDS = [
    (0.001, 0.010),    # a0  nose tip
    (0.060, 0.140),    # a1  cowl lip (capture radius)
    (0.040, 0.110),    # a2  throat-entry
    (0.035, 0.090),    # a3  throat
    (0.060, 0.130),    # a4  cyl-end
    (0.060, 0.130),    # a5  exit
    (1.00,  2.40),     # L_total_m
    (1.0,   3.99),     # n_ramps (rounded)
    (3.0,   12.0),     # theta_deg per ramp
    (0.020, 0.045),    # fuel_air_ratio
]


def decode(x: np.ndarray) -> BasisGeometry:
    radii = np.asarray(x[:6], dtype=float)
    return BasisGeometry(
        radii_m=radii,
        L_total_m=float(x[6]),
        n_ramps=int(round(float(x[7]))),
        theta_deg=float(x[8]),
        fuel_air_ratio=float(x[9]),
    )


# ---------------------------------------------------------------------------
# Forward map X → (Y, F, penalties)
# ---------------------------------------------------------------------------
@dataclass
class InverseEval:
    bg:        BasisGeometry
    p:         object
    Y_actual:  dict
    closure_score: float
    closure_norm:  float
    F_breakdown:   dict
    penalties:     dict
    J_total:       float


def forward_eval(x: np.ndarray, target: ParetoTarget,
                 weights: InverseWeights,
                 M_grid: np.ndarray | None = None) -> InverseEval:
    bg = decode(x)
    p  = bg.to_params()

    if M_grid is None:
        M_grid = np.linspace(0.6, max(target.M_max + 0.4, 1.5), 14)

    # --- Y axes ---
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    eng = engine_state(M_grid, atm, p)
    aer = aerodynamics_model(M_grid, atm, p, spillage_frac=eng.spillage_frac)
    Phi = eng.T_N - aer.D_N
    pos = M_grid[Phi >= 0]
    M_max = float(pos.max()) if pos.size else float(M_grid.min())
    eta_prop = float(np.clip(np.average(np.clip(Phi / np.maximum(eng.T_N, 1e-6), 0, 1),
                                        weights=np.maximum(eng.T_N, 0) + 1e-6),
                             0.0, 1.0))
    sc = stability_curve(p, M_grid)
    SM_mean = float(sc.SM.mean())

    # Closure & residuals
    cs = closure_state(p, n_ramps_inlet=bg.n_ramps,
                       t_end_s=20.0, dt_s=0.1, V0_mps=80.0)
    inlet_loss = float(1.0 - cs.eta_inlet.mean())
    mb = mass_breakdown(p)

    Y_actual = {
        "M_max":          M_max,
        "m_total_kg":     mb.m_total_kg,
        "eta_propulsive": eta_prop,
        "SM_mean":        SM_mean,
        "inlet_loss":     inlet_loss,
    }

    # --- Pareto-target residuals (normalised) ---
    rY_M     = (M_max - target.M_max) / max(target.M_max, 1e-3)
    rY_m     = (mb.m_total_kg - target.m_total_kg) / max(target.m_total_kg, 1e-3)
    rY_eta   =  eta_prop - target.eta_propulsive
    rY_SM    =  SM_mean - target.SM_target
    rY_inlet =  inlet_loss - target.inlet_loss

    # --- Closure residual aggregates ---
    F_norm_max = float(cs.F_norm.max())
    F_norm_mean = float(cs.F_norm.mean())

    # --- Geometry penalties ---
    res = bg.constraint_residuals()
    smooth_pen   = max(res["curvature_L2"] - 1.0, 0.0)
    mono_pen     = res["monotone_inlet_violation"] + res["monotone_nozzle_violation"]
    A_cap = np.pi * bg.radii_m[1] ** 2
    A_th  = np.pi * bg.radii_m[3] ** 2
    contraction = A_cap / max(A_th, 1e-6)
    contract_pen = (max(contraction - 4.0, 0.0) ** 2
                    + max(1.6 - contraction, 0.0) ** 2)

    # --- Combined objective ---
    J = (
        weights.w_M     * rY_M ** 2 +
        weights.w_mass  * rY_m ** 2 +
        weights.w_eta   * rY_eta ** 2 +
        weights.w_SM    * rY_SM ** 2 +
        weights.w_inlet * rY_inlet ** 2 +
        weights.w_closure  * F_norm_mean +
        weights.w_smooth   * smooth_pen +
        weights.w_monotone * mono_pen +
        weights.w_contract * contract_pen
    )

    return InverseEval(
        bg=bg, p=p, Y_actual=Y_actual,
        closure_score=cs.closure_score,
        closure_norm=cs.closure_norm,
        F_breakdown={
            "F_norm_max":  F_norm_max,
            "F_norm_mean": F_norm_mean,
            **{f"fail_{k}": v for k, v in cs.fail_counts.items()},
        },
        penalties={
            "smoothness":   smooth_pen,
            "monotonicity": mono_pen,
            "contraction":  contract_pen,
            "smoothness_score": smoothness_score(bg),
        },
        J_total=float(J),
    )


# ---------------------------------------------------------------------------
# Solver
# ---------------------------------------------------------------------------
@dataclass
class InverseSolution:
    target:     ParetoTarget
    weights:    InverseWeights
    x_best:     np.ndarray
    bg:         BasisGeometry
    p:          object
    eval:       InverseEval
    n_evals:    int = 0
    history:    list = field(default_factory=list)


def solve_from_pareto(target: ParetoTarget,
                      weights: InverseWeights | None = None,
                      seed: int = 0,
                      maxiter: int = 60,
                      popsize: int = 14,
                      tol: float = 1e-3) -> InverseSolution:
    """G: Y → X. Returns a closure-feasible BasisGeometry that lands on Y_target."""
    weights = weights or InverseWeights()
    history = []
    n = [0]

    M_grid = np.linspace(0.6, max(target.M_max + 0.4, 1.5), 12)

    def f(x):
        try:
            ev = forward_eval(x, target, weights, M_grid=M_grid)
        except Exception:
            return 1e9
        n[0] += 1
        history.append(ev.J_total)
        return ev.J_total

    res = differential_evolution(
        f, bounds=DESIGN_BOUNDS, seed=seed, maxiter=maxiter, popsize=popsize,
        tol=tol, polish=False, updating="deferred", workers=1,
    )
    ev = forward_eval(res.x, target, weights, M_grid=M_grid)
    return InverseSolution(
        target=target, weights=weights, x_best=res.x,
        bg=ev.bg, p=ev.p, eval=ev,
        n_evals=n[0], history=history,
    )
