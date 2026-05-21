"""Constrained design-space generator.

Generates *physically legal* candidate vehicles, screens them through a
hard-constraint filter that protects the design vision (single duct,
enclosed propulsion, smooth A(x), shock train contained, stable margin),
and returns the surviving population for Pareto analysis.

Geometry parameterisation
-------------------------
We don't sample arbitrary diameter polynomials — we use a structured
basis with three monotonic segments:

    nose    : 0 → x1   D rises from 0 to D_max          (monotone ↑)
    inlet   : x1 → x2  D contracts D_max → D_throat·k   (monotone ↓)
    cyl     : x2 → x3  D ≈ const at D_cyl
    nozzle  : x3 → L   D expands D_throat → D_exit      (monotone ↑)

`A(x) = π·D(x)²/4` is then C¹ because each segment is interpolated by a
smoothstep of its endpoints (see `geometry.area_smooth`). Monotonicity in
the inlet/nozzle is enforced *by construction* (we sample radii in a
strictly decreasing, then increasing, order).

Hard-constraint filter
----------------------
A candidate is accepted only if all of the following hold across the
mission Mach band:

(A) Mass-flow continuity        |ṁ_in − ṁ_th| / ṁ_in   ≤ ε_match
(B) Smooth compressible geom    smoothness_factor       ≥ S_min
(C) Shock-system integrity      η_inlet                 ≥ η_min
(D) Stability envelope          SM(M) ∈ [SM_min, SM_max] over M_band
(E) Single-flowpath / enclosed  enforced architecturally (always true here)

Sampling
--------
We bias toward the ramjet ridge:
    - cruise Mach window 0.8–1.5 (transonic) and 1.5–2.5 (efficiency peak)
    - moderate compression angles (4°–10° per ramp)
    - smooth contraction ratios (A_capture/A_throat ∈ [1.6, 4.0])
"""
from dataclasses import dataclass, field
from typing import Sequence

import numpy as np

from .aerodynamics import aerodynamics_model
from .atmosphere import atmosphere_model
from .compressibility import stability_curve
from .engine import engine_state
from .geometry import area_actual, smoothness_factor
from .inlets import design_optimum_ramps
from .mass import mass_breakdown
from .matching import mass_flow_match
from .params import Params, ramdrone_params


# ---------------------------------------------------------------------------
# Constraint thresholds
# ---------------------------------------------------------------------------
@dataclass
class HardConstraints:
    eps_match:     float = 0.65      # |ṁ_in−ṁ_th| / ṁ_in (peak across band)
    S_min:         float = 0.70      # geometry smoothness floor
    eta_inlet_min: float = 0.55      # P0 recovery floor at design Mach
    SM_min:        float = 0.05
    SM_max:        float = 0.15
    M_band: tuple = (0.8, 2.5)
    n_M:           int   = 12
    contraction_min: float = 1.6     # A_capture / A_throat
    contraction_max: float = 4.0
    expansion_min:   float = 1.1     # A_exit / A_throat
    expansion_max:   float = 3.0
    n_ramps_options: tuple = (1, 2, 3)


@dataclass
class SamplingBounds:
    R_inlet:  tuple = (0.06, 0.16)   # capture radius
    R_throat: tuple = (0.04, 0.10)
    R_exit:   tuple = (0.05, 0.12)
    L_nose:   tuple = (0.20, 0.45)
    L_inlet:  tuple = (0.30, 0.65)
    L_cyl:    tuple = (0.30, 0.70)
    L_nozzle: tuple = (0.30, 0.75)
    f:        tuple = (0.020, 0.045)
    theta_per_ramp: tuple = (4.0, 10.0)   # deg


@dataclass
class Candidate:
    """One sampled design plus its evaluated objectives & feasibility."""
    x: np.ndarray                 # raw design vector
    p: Params
    n_ramps: int
    theta_deg: float
    # objectives
    M_max: float                  # highest M with Φ ≥ 0
    m_total: float
    eta_propulsive: float         # Φ-weighted (T-D)/T
    stability_var: float          # var(SM) over band
    inlet_loss: float             # 1 − mean η_inlet
    Phi_int: float
    # constraint diagnostics
    smoothness_S: float
    match_residual_max: float
    SM_min_obs: float
    SM_max_obs: float
    eta_inlet_min_obs: float
    feasible: bool
    fail_reasons: tuple = ()


# ---------------------------------------------------------------------------
# Vector ⇄ Params
# ---------------------------------------------------------------------------
DESIGN_NAMES = ["R_inlet", "R_throat", "R_exit",
                "L_nose", "L_inlet", "L_cyl", "L_nozzle",
                "f", "theta_per_ramp_deg", "n_ramps"]


def _enforce_monotone(R_inlet, R_throat, R_exit):
    """Throat must be the minimum; capture & exit larger."""
    R_throat = min(R_throat, 0.95 * R_inlet, 0.95 * R_exit)
    return R_inlet, max(R_throat, 0.02), R_exit


def vector_to_params(x: np.ndarray) -> tuple:
    R_in, R_th, R_ex = _enforce_monotone(float(x[0]), float(x[1]), float(x[2]))
    L_n, L_in, L_cy, L_nz = (float(x[3]), float(x[4]), float(x[5]), float(x[6]))
    f, theta_deg, n_ramps = float(x[7]), float(x[8]), int(round(float(x[9])))

    p = ramdrone_params()
    # Capture/exit radii
    p.geom.R1_inlet_m  = R_in
    p.geom.R2_inlet_m  = R_th * 1.05
    p.geom.R1_nozzle_m = R_th
    p.geom.R2_nozzle_m = R_ex
    p.geom.D_cyl_m     = 2.0 * R_th * 1.05
    p.geom.D_max_m     = 2.0 * R_in
    p.geom.D_exit_m    = 2.0 * R_ex
    p.geom.L_nose_m    = L_n
    p.geom.L_inlet_m   = L_in
    p.geom.L_cyl_m     = L_cy
    p.geom.L_nozzle_m  = L_nz
    p.geom.L_total_m   = L_n + L_in + L_cy + L_nz

    p.prop.A_throat_m2 = float(np.pi * R_th ** 2)
    p.prop.A_exit_m2   = float(np.pi * R_ex ** 2)
    p.prop.fuel_air_ratio = f
    p.mass.k_inlet_complexity = 1.0 + 0.4 * max(n_ramps - 1, 0)
    return p, n_ramps, theta_deg


# ---------------------------------------------------------------------------
# Sampling
# ---------------------------------------------------------------------------
def _sample_one(rng: np.random.Generator, b: SamplingBounds,
                hc: HardConstraints) -> np.ndarray:
    """Vision-aware sampler: respects contraction-ratio band by construction."""
    R_in = rng.uniform(*b.R_inlet)
    # Sample throat to honour A_capture/A_throat in [contraction_min, max]
    A_in = np.pi * R_in ** 2
    A_th_lo = A_in / hc.contraction_max
    A_th_hi = A_in / hc.contraction_min
    A_th_lo = max(A_th_lo, np.pi * b.R_throat[0] ** 2)
    A_th_hi = min(A_th_hi, np.pi * b.R_throat[1] ** 2)
    if A_th_hi <= A_th_lo:
        A_th_hi = A_th_lo * 1.01
    R_th = float(np.sqrt(rng.uniform(A_th_lo, A_th_hi) / np.pi))
    A_ex_lo = A_th_lo * hc.expansion_min
    A_ex_hi = A_th_hi * hc.expansion_max
    A_ex_lo = max(A_ex_lo, np.pi * b.R_exit[0] ** 2)
    A_ex_hi = min(A_ex_hi, np.pi * b.R_exit[1] ** 2)
    if A_ex_hi <= A_ex_lo:
        A_ex_hi = A_ex_lo * 1.01
    R_ex = float(np.sqrt(rng.uniform(A_ex_lo, A_ex_hi) / np.pi))

    return np.array([
        R_in, R_th, R_ex,
        rng.uniform(*b.L_nose),
        rng.uniform(*b.L_inlet),
        rng.uniform(*b.L_cyl),
        rng.uniform(*b.L_nozzle),
        rng.uniform(*b.f),
        rng.uniform(*b.theta_per_ramp),
        float(rng.choice(hc.n_ramps_options)),
    ])


# ---------------------------------------------------------------------------
# Constraint evaluation
# ---------------------------------------------------------------------------
def _evaluate(x: np.ndarray, hc: HardConstraints) -> Candidate:
    p, n_ramps, theta_deg = vector_to_params(x)
    M_grid = np.linspace(hc.M_band[0], hc.M_band[1], hc.n_M)
    fails = []

    # (A) flow continuity
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    ms  = mass_flow_match(p, atm=atm, M_grid=M_grid)
    res = np.abs(ms.mdot_in_kgps - ms.mdot_th_kgps) / np.maximum(ms.mdot_in_kgps, 1e-6)
    res_max = float(res.max())
    if res_max > hc.eps_match:
        fails.append("match")

    # (B) geometry C¹
    S, _, _ = smoothness_factor(p)
    if S < hc.S_min:
        fails.append("smoothness")

    # (C) shock-system integrity (mixed-comp inlet recovery at each M)
    eta = np.array([design_optimum_ramps(float(M), n_ramps=n_ramps).eta_total
                    for M in M_grid])
    eta_min = float(eta.min())
    if eta_min < hc.eta_inlet_min:
        fails.append("inlet_recovery")

    # (D) stability envelope
    sc = stability_curve(p, M_grid)
    SM_lo, SM_hi = float(sc.SM.min()), float(sc.SM.max())
    if SM_lo < hc.SM_min or SM_hi > hc.SM_max:
        fails.append("stability")

    # Performance objectives
    eng = engine_state(M_grid, atm, p)
    aer = aerodynamics_model(M_grid, atm, p, spillage_frac=eng.spillage_frac)
    Phi = eng.T_N - aer.D_N
    Phi_int = float(np.trapezoid(Phi, M_grid))
    pos_M = M_grid[Phi >= 0]
    M_max = float(pos_M.max()) if pos_M.size else float(M_grid[0])

    T_safe = np.maximum(eng.T_N, 1e-6)
    eta_prop = float(np.clip(np.average(np.clip(Phi / T_safe, 0, 1),
                                        weights=np.maximum(eng.T_N, 0) + 1e-6),
                             0.0, 1.0))

    mb = mass_breakdown(p)
    return Candidate(
        x=x, p=p, n_ramps=n_ramps, theta_deg=theta_deg,
        M_max=M_max, m_total=mb.m_total_kg,
        eta_propulsive=eta_prop,
        stability_var=float(np.var(sc.SM)),
        inlet_loss=float(1.0 - eta.mean()),
        Phi_int=Phi_int,
        smoothness_S=S,
        match_residual_max=res_max,
        SM_min_obs=SM_lo, SM_max_obs=SM_hi,
        eta_inlet_min_obs=eta_min,
        feasible=(len(fails) == 0),
        fail_reasons=tuple(fails),
    )


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
@dataclass
class DesignPopulation:
    candidates: list
    bounds: SamplingBounds
    constraints: HardConstraints
    n_sampled: int
    n_feasible: int

    def feasible(self) -> list:
        return [c for c in self.candidates if c.feasible]

    def to_array(self, attrs: Sequence[str], feasible_only: bool = True) -> np.ndarray:
        src = self.feasible() if feasible_only else self.candidates
        return np.array([[getattr(c, a) for a in attrs] for c in src])


def generate_population(
    n_samples: int = 500,
    bounds: SamplingBounds | None = None,
    constraints: HardConstraints | None = None,
    seed: int = 0,
) -> DesignPopulation:
    """Sample `n_samples` vision-respecting designs and screen them."""
    bounds = bounds or SamplingBounds()
    constraints = constraints or HardConstraints()
    rng = np.random.default_rng(seed)
    cands = []
    for _ in range(n_samples):
        x = _sample_one(rng, bounds, constraints)
        try:
            c = _evaluate(x, constraints)
        except Exception:
            continue
        cands.append(c)
    n_ok = sum(c.feasible for c in cands)
    return DesignPopulation(
        candidates=cands, bounds=bounds, constraints=constraints,
        n_sampled=len(cands), n_feasible=n_ok,
    )
