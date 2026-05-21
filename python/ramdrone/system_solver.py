"""Tier 14 — explicit numerical state vector + residual vector + LM solver.

This module formalises what `geometry_solver.solve_from_pareto` was doing
inside a scalar-objective wrapper into the **three-loop** structure
described in the spec:

    Outer loop   →  Pareto exploration (`pareto_sweep`)
    Middle loop  →  Constraint satisfaction (`solve_lm`, R(X) → 0)
    Inner loop   →  Flow + geometry physics updates
                    (one `system_residuals` evaluation)

State vector
------------
        X = [ a₀ … a₅ , L , θ_per_ramp , f , n_ramps ,  T_wall_init ]

The basis coefficients aᵢ play the role of the discretised A_i; the
remaining entries fix the inlet shock train, the energy-balance fuel
ratio, and the thermal initial condition.

Residual vector
---------------
        R(X) = [ R_flow(j), R_thrust(j), R_stability(j),
                 R_shock(j), R_thermal(i),
                 R_geometry, R_energy ]

Each block is normalised so `‖R‖∞ < ε` is a meaningful convergence
criterion across mixed-unit physics.
"""
from dataclasses import dataclass, field

import numpy as np

from .aerodynamics import aerodynamics_model
from .atmosphere import atmosphere_model
from .closure import ClosureLimits, closure_state
from .compressibility import stability_curve
from .engine import engine_state
from .geometry_basis import (
    STATION_FRACTIONS, BasisGeometry, smoothness_score,
)
from .inlets import design_optimum_ramps
from .mass import mass_breakdown
from .matching import mass_flow_match
from .params import Params


# ---------------------------------------------------------------------------
# State vector packing
# ---------------------------------------------------------------------------
STATE_NAMES = (
    "a0_nose", "a1_cowl", "a2_throat_in", "a3_throat", "a4_cyl", "a5_exit",
    "L_total_m", "theta_deg", "fuel_air_ratio", "n_ramps", "T_wall_init_K",
)

STATE_BOUNDS = np.array([
    [0.001, 0.010],   # a0  nose tip
    [0.060, 0.140],   # a1  cowl lip
    [0.040, 0.110],   # a2  throat-in
    [0.035, 0.090],   # a3  throat
    [0.060, 0.130],   # a4  cyl-end
    [0.060, 0.130],   # a5  exit
    [1.00,  2.40],    # L
    [3.0,   12.0],    # theta_deg
    [0.020, 0.045],   # fuel_air_ratio
    [1.0,   3.99],    # n_ramps (rounded)
    [240.0, 320.0],   # T_wall_init_K
])


@dataclass
class SystemState:
    """Discretised X and the BasisGeometry / Params it generates."""
    x:        np.ndarray              # raw (11,) vector
    bg:       BasisGeometry
    p:        Params
    n_ramps:  int
    T_wall_init_K: float


def unpack(x: np.ndarray) -> SystemState:
    x = np.asarray(x, dtype=float).reshape(-1)
    bg = BasisGeometry(
        radii_m=x[0:6].copy(),
        L_total_m=float(x[6]),
        n_ramps=int(round(float(x[9]))),
        theta_deg=float(x[7]),
        fuel_air_ratio=float(x[8]),
    )
    p = bg.to_params()
    return SystemState(x=x.copy(), bg=bg, p=p,
                       n_ramps=bg.n_ramps,
                       T_wall_init_K=float(x[10]))


def project_bounds(x: np.ndarray) -> np.ndarray:
    """Clip x into STATE_BOUNDS and snap n_ramps onto its integer grid."""
    x = np.array(x, dtype=float).reshape(-1)
    x = np.clip(x, STATE_BOUNDS[:, 0], STATE_BOUNDS[:, 1])
    x[9] = float(int(round(x[9])))
    return x


# ---------------------------------------------------------------------------
# Residual blocks
# ---------------------------------------------------------------------------
@dataclass
class ResidualReport:
    R:       np.ndarray
    blocks:  dict
    norm:    float
    norm_inf: float
    closure_score: float
    closed:  bool
    Y_actual: dict


def system_residuals(
    x: np.ndarray,
    M_grid: np.ndarray,
    target: dict | None = None,
    limits: ClosureLimits | None = None,
) -> ResidualReport:
    """Assemble the explicit residual vector R(X) per the spec.

    Blocks:
        R_flow(j)      : (ṁ_in − ṁ_th) / ṁ_in              for each Mach
        R_thrust(j)    : sign-aware Φ deficit at target M_max
        R_stability(j) : SM(j) outside [SM_min, SM_max]   per Mach
        R_shock(j)     : η_inlet floor violation           per Mach
        R_thermal      : (T_wall_max − T_max) normalised
        R_geometry     : monotonicity + curvature penalties
        R_energy       : f vs. stoich-aware enthalpy bound
    """
    if limits is None:
        limits = ClosureLimits()
    if target is None:
        target = {}

    state = unpack(x)
    p = state.p
    bg = state.bg
    M = np.asarray(M_grid, dtype=float)

    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    eng = engine_state(M, atm, p)
    aer = aerodynamics_model(M, atm, p, spillage_frac=eng.spillage_frac)
    ms  = mass_flow_match(p, atm=atm, M_grid=M)
    sc  = stability_curve(p, M)

    # ---- R_flow ---------------------------------------------------------
    R_flow = (ms.mdot_in_kgps - ms.mdot_th_kgps) / np.maximum(ms.mdot_in_kgps, 1e-6)

    # ---- R_thrust  (Φ deficit weighted toward M_max target) -------------
    Phi = eng.T_N - aer.D_N
    M_max_tgt = float(target.get("M_max", M.max()))
    # Soft window centred at M_max_tgt: residual = max(0, −Φ) / scale
    w = np.exp(-((M - M_max_tgt) ** 2) / max(0.20 ** 2, 1e-3))
    R_thrust = w * np.maximum(-Phi, 0.0) / max(np.abs(eng.T_N).max(), 1.0)

    # ---- R_stability ----------------------------------------------------
    R_stab_lo = np.maximum(limits.SM_min - sc.SM, 0.0)
    R_stab_hi = np.maximum(sc.SM - limits.SM_max, 0.0)
    R_stability = (R_stab_lo + R_stab_hi) / max(limits.SM_max - limits.SM_min, 1e-3)

    # ---- R_shock --------------------------------------------------------
    eta = np.array([
        design_optimum_ramps(float(Mj), n_ramps=state.n_ramps).eta_total
        if Mj > 1.0 else 1.0
        for Mj in M
    ])
    R_shock = np.maximum(limits.eta_inlet_min - eta, 0.0) / max(1 - limits.eta_inlet_min, 1e-3)

    # ---- R_thermal (single global; trajectory-level) --------------------
    cs = closure_state(p, n_ramps_inlet=state.n_ramps,
                       t_end_s=15.0, dt_s=0.1, V0_mps=80.0,
                       limits=limits)
    R_thermal = max(cs.T_wall_K.max() - limits.T_wall_max_K, 0.0) / limits.T_wall_max_K

    # ---- R_geometry (monotonicity + curvature) --------------------------
    res = bg.constraint_residuals(n=201)
    # Convert sum-over-grid violations to mean-per-grid-point so the residual
    # has a smooth, O(1) response to small basis-coefficient perturbations.
    n_grid = 201
    R_geom_mono = (res["monotone_inlet_violation"]
                   + res["monotone_nozzle_violation"]) / n_grid * 50.0
    R_geom_curv = max(res["curvature_L2"] - 1.0, 0.0) * 0.2
    R_geom_apos = max(1e-6 - res["A_min"], 0.0) * 1e6
    A_cap = np.pi * bg.radii_m[1] ** 2
    A_th  = np.pi * bg.radii_m[3] ** 2
    contraction = A_cap / max(A_th, 1e-6)
    R_geom_contract = (max(contraction - 4.0, 0.0)
                       + max(1.6 - contraction, 0.0))
    R_geometry = np.array([R_geom_mono, R_geom_curv, R_geom_apos, R_geom_contract])

    # ---- R_energy (loose bound: stagnation-enthalpy budget) -------------
    f = float(state.x[8])
    f_max = 0.0680            # stoichiometric kerosene/air
    R_energy = np.array([max(f - f_max, 0.0) / f_max])

    R = np.concatenate([R_flow, R_thrust, R_stability, R_shock,
                        np.array([R_thermal]), R_geometry, R_energy])

    # Pareto-target residuals as auxiliary block (used by outer LM)
    R_target = np.zeros(0)
    Y_actual = {}
    if target:
        mb = mass_breakdown(p)
        pos = M[Phi >= 0]
        M_max_a = float(pos.max()) if pos.size else float(M.min())
        eta_prop = float(np.clip(np.average(np.clip(Phi / np.maximum(eng.T_N, 1e-6), 0, 1),
                                            weights=np.maximum(eng.T_N, 0) + 1e-6), 0, 1))
        Y_actual = {
            "M_max":          M_max_a,
            "m_total_kg":     float(mb.m_total_kg),
            "eta_propulsive": eta_prop,
            "SM_mean":        float(sc.SM.mean()),
            "inlet_loss":     float(1.0 - cs.eta_inlet.mean()),
        }
        rT = []
        if "M_max" in target:
            rT.append((M_max_a - target["M_max"]) / max(target["M_max"], 1e-3))
        if "m_total_kg" in target:
            rT.append((mb.m_total_kg - target["m_total_kg"]) / max(target["m_total_kg"], 1e-3))
        if "eta_propulsive" in target:
            rT.append(eta_prop - target["eta_propulsive"])
        if "SM_target" in target:
            rT.append(sc.SM.mean() - target["SM_target"])
        if "inlet_loss" in target:
            rT.append((1.0 - cs.eta_inlet.mean()) - target["inlet_loss"])
        R_target = np.array(rT)

    R_full = np.concatenate([R, R_target])

    blocks = {
        "R_flow":      R_flow,
        "R_thrust":    R_thrust,
        "R_stability": R_stability,
        "R_shock":     R_shock,
        "R_thermal":   np.array([R_thermal]),
        "R_geometry":  R_geometry,
        "R_energy":    R_energy,
        "R_target":    R_target,
    }

    return ResidualReport(
        R=R_full,
        blocks=blocks,
        norm=float(np.linalg.norm(R_full)),
        norm_inf=float(np.abs(R_full).max() if R_full.size else 0.0),
        closure_score=cs.closure_score,
        closed=cs.closed,
        Y_actual=Y_actual,
    )


# ---------------------------------------------------------------------------
# Levenberg–Marquardt solver
# ---------------------------------------------------------------------------
@dataclass
class LMResult:
    x:           np.ndarray
    state:       SystemState
    residual:    ResidualReport
    history:     list                      # list of dicts per iter
    converged:   bool
    iters:       int
    n_evals:     int
    status:      str


def _finite_diff_jacobian(fun, x, R0, eps=1e-3):
    """Forward-difference Jacobian. n is small (11), so this is cheap."""
    n = x.size
    m = R0.size
    J = np.zeros((m, n))
    h = np.maximum(eps * np.maximum(np.abs(x), 1.0), 1e-6)
    for k in range(n):
        x1 = x.copy()
        x1[k] += h[k]
        x1 = project_bounds(x1)
        R1 = fun(x1).R
        if R1.size != m:
            # Target block size mismatch shouldn't happen, but guard
            R1 = np.resize(R1, m)
        J[:, k] = (R1 - R0) / max(h[k], 1e-9)
    return J


def solve_lm(
    x0: np.ndarray,
    M_grid: np.ndarray | None = None,
    target: dict | None = None,
    limits: ClosureLimits | None = None,
    max_iter: int = 25,
    tol: float = 1e-3,
    lam0: float = 1e-2,
    lam_up: float = 5.0,
    lam_dn: float = 0.4,
    verbose: bool = False,
) -> LMResult:
    """Levenberg–Marquardt:  X ← X − (JᵀJ + λI)⁻¹ Jᵀ R, with damping control.

    Geometry constraints are enforced after every accepted step by
    `project_bounds` (snap into bounds, integer-round n_ramps).
    """
    if M_grid is None:
        M_max_t = (target or {}).get("M_max", 2.0)
        M_grid = np.linspace(0.6, max(M_max_t + 0.4, 1.5), 12)
    n_evals = [0]

    def fun(xv):
        n_evals[0] += 1
        return system_residuals(xv, M_grid, target=target, limits=limits)

    x = project_bounds(np.array(x0, dtype=float))
    rep = fun(x)
    history = [{"iter": 0, "norm": rep.norm, "norm_inf": rep.norm_inf,
                "lam": lam0, "accepted": True,
                "closure_score": rep.closure_score}]
    lam = lam0
    converged = False
    status = "max_iter"

    for k in range(1, max_iter + 1):
        if rep.norm < tol:
            converged = True
            status = "tol"
            break
        J = _finite_diff_jacobian(fun, x, rep.R)
        JTJ = J.T @ J
        JTR = J.T @ rep.R
        try:
            dx = np.linalg.solve(JTJ + lam * np.eye(JTJ.shape[0]), JTR)
        except np.linalg.LinAlgError:
            lam *= lam_up
            history.append({"iter": k, "norm": rep.norm, "lam": lam,
                            "accepted": False, "reason": "singular"})
            continue
        x_trial = project_bounds(x - dx)
        rep_trial = fun(x_trial)
        # Step backtracking: if trial worse, halve step up to 3 times before
        # increasing lambda. This catches the case where the Jacobian is
        # locally accurate but the full Newton step over-shoots a kink.
        bt = 0
        scale = 1.0
        while rep_trial.norm >= rep.norm and bt < 3:
            scale *= 0.5
            x_trial = project_bounds(x - scale * dx)
            rep_trial = fun(x_trial)
            bt += 1
        accepted = rep_trial.norm < rep.norm
        if accepted:
            step_inf = float(np.abs(x_trial - x).max())
            x = x_trial
            rep = rep_trial
            lam = max(lam * lam_dn, 1e-6)
            history.append({"iter": k, "norm": rep.norm,
                            "norm_inf": rep.norm_inf, "lam": lam,
                            "accepted": True, "step_inf": step_inf,
                            "closure_score": rep.closure_score})
            if step_inf < 1e-5 and rep.norm < tol * 10:
                status = "stalled_near_tol"
                converged = rep.norm < tol
                break
        else:
            lam *= lam_up
            history.append({"iter": k, "norm": rep.norm, "lam": lam,
                            "accepted": False,
                            "reason": "increase",
                            "trial_norm": rep_trial.norm})
            if lam > 1e6:
                status = "lambda_explode"
                break
        if verbose:
            print(f"[LM {k:2d}] ||R||={rep.norm:.4f} λ={lam:.2e} "
                  f"score={rep.closure_score:.3f}")

    return LMResult(x=x, state=unpack(x), residual=rep,
                    history=history, converged=converged,
                    iters=len(history) - 1, n_evals=n_evals[0],
                    status=status)


# ---------------------------------------------------------------------------
# Outer loop — Pareto sweep
# ---------------------------------------------------------------------------
@dataclass
class SweepResult:
    targets:        list
    results:        list                # parallel list of LMResult or None
    Y_targets:      np.ndarray
    Y_achieved:     np.ndarray
    fail_reasons:   list
    n_success:      int
    n_total:        int


def _seed_x(target: dict) -> np.ndarray:
    """Heuristic warm-start: scale length & fuel with M_max, throat with mass."""
    M_t = target.get("M_max", 2.0)
    m_t = target.get("m_total_kg", 30.0)
    L = float(np.clip(1.4 + 0.3 * (M_t - 1.5), 1.4, 2.3))
    R_throat = float(np.clip(0.045 + 0.0008 * (m_t - 25), 0.040, 0.080))
    R_cap = float(np.clip(R_throat * 1.9, 0.075, 0.130))
    R_exit = float(np.clip(R_throat * 1.7, 0.070, 0.120))
    f = float(np.clip(0.025 + 0.005 * (M_t - 1.5), 0.022, 0.040))
    n_r = int(1 + (M_t > 1.4) + (M_t > 2.1))
    return np.array([
        0.003,             # a0
        R_cap,             # a1
        R_throat * 1.10,   # a2
        R_throat,          # a3
        R_exit * 0.95,     # a4
        R_exit,            # a5
        L,                 # L
        7.0,               # theta
        f,                 # f
        float(n_r),        # n_ramps
        290.0,             # T_wall_init
    ])


def pareto_sweep(
    targets: list,
    limits: ClosureLimits | None = None,
    max_iter: int = 18,
    tol: float = 5e-2,
    seed_jitter: float = 0.0,
    rng_seed: int = 0,
) -> SweepResult:
    """Outer loop: solve F(X)=0 for a list of Pareto target dicts.

    Failures (divergence, λ-explode, no-progress) are caught and recorded
    rather than aborting the sweep — per the spec, "many solves will fail."
    """
    rng = np.random.default_rng(rng_seed)
    results = []
    fail_reasons = []
    Y_t, Y_a = [], []
    for tgt in targets:
        try:
            x0 = _seed_x(tgt)
            if seed_jitter > 0:
                x0 = x0 + rng.normal(scale=seed_jitter, size=x0.size) * (
                    STATE_BOUNDS[:, 1] - STATE_BOUNDS[:, 0])
                x0 = project_bounds(x0)
            res = solve_lm(x0, target=tgt, limits=limits,
                           max_iter=max_iter, tol=tol)
            results.append(res)
            Y_t.append([tgt.get("M_max", np.nan),
                        tgt.get("m_total_kg", np.nan),
                        tgt.get("eta_propulsive", np.nan),
                        tgt.get("SM_target", np.nan),
                        tgt.get("inlet_loss", np.nan)])
            Y = res.residual.Y_actual
            Y_a.append([Y.get("M_max", np.nan),
                        Y.get("m_total_kg", np.nan),
                        Y.get("eta_propulsive", np.nan),
                        Y.get("SM_mean", np.nan),
                        Y.get("inlet_loss", np.nan)])
            fail_reasons.append(None if res.converged else res.status)
        except Exception as exc:    # pragma: no cover - defensive
            results.append(None)
            Y_t.append([np.nan] * 5); Y_a.append([np.nan] * 5)
            fail_reasons.append(f"exception:{type(exc).__name__}")

    n_success = sum(1 for r in fail_reasons if r is None)
    return SweepResult(
        targets=list(targets), results=results,
        Y_targets=np.array(Y_t), Y_achieved=np.array(Y_a),
        fail_reasons=fail_reasons,
        n_success=n_success, n_total=len(targets),
    )
