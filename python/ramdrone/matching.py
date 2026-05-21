"""Mass-flow matching design framework.

Replaces the *check choking* paradigm with an *enforce matching* paradigm.
Instead of letting an under-sized throat clip the inlet flow (and pay
spillage drag), we **size the throat as a function of Mach** so that

    ṁ_th(M) = ṁ_target(M) = η_match · ṁ_in(M)         ∀ M ∈ [M_lo, M_hi]

The three governing mass-flows
------------------------------
(A) Inlet captured flow ::

        ṁ_in(M) = ρ · V(M) · A_capture · η_in(M)

(B) Choked-throat capacity ::

        ṁ_th(M) = (P0(M) · A_throat / √T0(M)) · K
        K = √(γ/R) · (2/(γ+1))^((γ+1)/(2(γ−1)))

(C) Engine demand (matching condition) ::

        ṁ_target(M) = η_match · ṁ_in(M)         (η_match ≈ 0.85–1.0)

Throat area as a function of Mach
---------------------------------
Solving (B) = (C) for the throat area required to swallow the matched
flow at every Mach gives::

        A_throat(M) = ṁ_target(M) · √T0(M) / (P0(M) · K)

Geometry-matching (capture/throat) flow ratio
---------------------------------------------
        Φ(M) = ρ·V(M)·η_in(M) / (P0(M)/√T0(M) · K)
        A_capture / A_throat ≥ Φ(M)

Improved (smooth) inlet recovery
--------------------------------
For matching to be physically achievable across a wide Mach band the
total-pressure recovery must be smooth — no kinks, no jumps. We use a
Gaussian centred on the inlet design Mach::

        η_in(M) = exp(−α · (M − M_design)²)

with M_design ≈ 1.5–2.0 and α controlling sharpness.
"""
from dataclasses import dataclass

import numpy as np

from .atmosphere import Atmosphere, atmosphere_model
from .params import Params


# ---------------------------------------------------------------------------
# Inlet recovery (smooth gaussian)
# ---------------------------------------------------------------------------
def inlet_recovery_gaussian(M, M_design: float, alpha: float) -> np.ndarray:
    """η_in(M) = exp(−α·(M − M_design)²), clipped to [0, 1]."""
    M = np.atleast_1d(np.asarray(M, dtype=float))
    eta = np.exp(-alpha * (M - M_design) ** 2)
    return np.clip(eta, 0.0, 1.0)


# ---------------------------------------------------------------------------
# Matching state
# ---------------------------------------------------------------------------
@dataclass
class MatchingState:
    """Curves and design quantities for mass-flow matching."""
    M: np.ndarray
    # Inlet recovery used for matching
    eta_in: np.ndarray
    # Three mass-flows
    mdot_in_kgps: np.ndarray
    mdot_th_kgps: np.ndarray            # at the *current* (fixed) A_throat
    mdot_target_kgps: np.ndarray        # η_match · ṁ_in
    # Throat-area function (variable-throat schedule)
    A_throat_required_m2: np.ndarray
    # Geometry-matching flow ratio
    Phi: np.ndarray                     # required A_capture/A_throat at each M
    A_capture_over_throat: float        # actual ratio (current geometry)
    # Envelope-design summary
    M_lo: float
    M_hi: float
    A_throat_min_required_m2: float     # min over [M_lo, M_hi]
    A_throat_max_required_m2: float     # max over [M_lo, M_hi]
    A_capture_required_min_m2: float    # max of (ṁ_target / (ρ V η_in)) over band
    eta_match: float
    M_design_inlet: float
    alpha_inlet: float
    # Diagnostic — does current geometry satisfy the design rule?
    matched: np.ndarray                 # bool: |ṁ_th − ṁ_target|/ṁ_target ≤ tol


def _A_capture(p: Params) -> float:
    r_cowl = float(p.geom.R1_inlet_m)
    r_spike = float(p.geom.R_base_m)
    return float(np.pi * max(r_cowl ** 2 - r_spike ** 2, 0.0))


def _A_throat_current(p: Params) -> float:
    if p.prop.A_throat_m2 > 0:
        return float(p.prop.A_throat_m2)
    return float(np.pi * p.geom.R1_nozzle_m ** 2)


def mass_flow_match(
    p: Params,
    atm: Atmosphere | None = None,
    M_grid: np.ndarray | None = None,
    eta_match: float | None = None,
    M_design: float | None = None,
    alpha: float | None = None,
    tol: float = 0.05,
) -> MatchingState:
    """Evaluate the matching design framework on `M_grid`.

    Uses the smooth gaussian inlet model (so that recovery is C¹ across
    the whole envelope and matching is feasible).
    """
    if atm is None:
        atm = atmosphere_model(p.mission.cruise_alt_m, p)
    if M_grid is None:
        M_grid = np.linspace(max(0.05, p.prop.M_match_lo - 0.1),
                             p.prop.M_match_hi + 0.1, 600)
    M = np.atleast_1d(np.asarray(M_grid, dtype=float))

    em = p.prop.eta_match if eta_match is None else float(eta_match)
    Md = p.prop.M_design_inlet if M_design is None else float(M_design)
    al = p.prop.alpha_inlet   if alpha    is None else float(alpha)

    g, R = p.const.gamma, p.const.R_J_per_kgK
    rho, P_inf, T_inf = atm.rho_kgpm3, atm.p_inf_Pa, atm.T_inf_K
    V0 = M * atm.a_mps

    # Smooth gaussian recovery
    eta_in = inlet_recovery_gaussian(M, Md, al)

    # Stagnation conditions (after inlet recovery — adiabatic, P0 dropped by η_in)
    factor = 1.0 + 0.5 * (g - 1.0) * M ** 2
    T0 = T_inf * factor                          # adiabatic
    P0 = P_inf * factor ** (g / (g - 1.0)) * eta_in
    P0 = np.maximum(P0, 1.0)
    T0 = np.maximum(T0, 1.0)

    K = float(np.sqrt(g / R) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0))))

    A_cap = _A_capture(p)
    A_th  = _A_throat_current(p)

    # (A) inlet capture, (B) current-throat capacity, (C) target demand
    mdot_in     = rho * V0 * A_cap * eta_in
    mdot_th     = A_th * P0 * K / np.sqrt(T0)
    mdot_target = em * mdot_in

    # Required throat area schedule A_throat(M)
    A_throat_required = mdot_target * np.sqrt(T0) / (P0 * K)

    # Geometry-matching flow ratio  Φ(M) = required A_capture/A_throat
    # so that the *current* A_capture suffices for the matched flow.
    # Derivation: ṁ_target = ρ V η_in · A_capture_required
    #             = (P0/√T0)·K · A_throat
    #          → A_capture/A_throat = (P0/√T0)·K / (ρ V η_in) · (1/η_match)
    Phi = (P0 / np.sqrt(T0)) * K / np.maximum(rho * V0 * eta_in, 1e-9) / em

    # Restrict envelope summaries to [M_lo, M_hi]
    in_band = (M >= p.prop.M_match_lo) & (M <= p.prop.M_match_hi)
    A_req_band = A_throat_required[in_band]
    A_th_min = float(A_req_band.min()) if A_req_band.size else float("nan")
    A_th_max = float(A_req_band.max()) if A_req_band.size else float("nan")

    # Inlet sizing constraint: A_capture ≥ ṁ_target / (ρ V η_in)  (= A_cap/em over band)
    A_cap_required = mdot_target / np.maximum(rho * V0 * eta_in, 1e-9)
    A_cap_min = float(A_cap_required[in_band].max()) if in_band.any() else float("nan")

    matched = np.abs(mdot_th - mdot_target) <= tol * np.maximum(mdot_target, 1e-9)

    return MatchingState(
        M=M,
        eta_in=eta_in,
        mdot_in_kgps=mdot_in,
        mdot_th_kgps=mdot_th,
        mdot_target_kgps=mdot_target,
        A_throat_required_m2=A_throat_required,
        Phi=Phi,
        A_capture_over_throat=A_cap / A_th,
        M_lo=float(p.prop.M_match_lo),
        M_hi=float(p.prop.M_match_hi),
        A_throat_min_required_m2=A_th_min,
        A_throat_max_required_m2=A_th_max,
        A_capture_required_min_m2=A_cap_min,
        eta_match=em,
        M_design_inlet=Md,
        alpha_inlet=al,
        matched=matched,
    )


def design_throat_schedule(p: Params, M_grid: np.ndarray | None = None,
                           atm: Atmosphere | None = None):
    """Convenience: just the (M, A_throat_required) curve."""
    s = mass_flow_match(p, atm=atm, M_grid=M_grid)
    return s.M, s.A_throat_required_m2
