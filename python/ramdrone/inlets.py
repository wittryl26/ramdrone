"""Oblique-shock relations and mixed-compression inlet model.

A pure normal-shock inlet:
  - one strong shock at M≈1 → big total-pressure loss
  - large spillage if streamtube doesn't match
  - unstable (shock can be expelled = "unstart")

A **mixed-compression** inlet replaces the single normal shock with
**N oblique shocks + 1 weak terminal normal shock**, distributing the
compression. Total recovery
::
    P0_total / P0_∞ = Π η_shock,i

is much higher than for a single normal shock at the same freestream M.

Equations
---------

Oblique-shock geometry (θ–β–M relation, given θ and M, weak-shock root)::

    tan θ = 2 cot β · (M² sin²β − 1)
                     ───────────────────
                     M² (γ + cos 2β) + 2

Post-shock Mach (component normal to shock through the shock; tangential
preserved)::

    Mn1 = M · sin β
    Mn2² = (1 + (γ−1)/2 · Mn1²) / (γ Mn1² − (γ−1)/2)
    M2   = Mn2 / sin(β − θ)

Total-pressure recovery across an oblique shock = same Rayleigh-Pitot
ratio used for normal shocks but with the *normal* component Mn1.

Constraints
-----------
1. Σ θ_i ≤ θ_max  (no boundary-layer separation; θ_max ≈ 25–30°)
2. Terminal Mach must be slightly supersonic (≈ 1.1–1.3) so the weak
   normal shock at the throat is stable.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from .compressibility import normal_shock
from .params import Params


# ---------------------------------------------------------------------------
# Oblique-shock primitives
# ---------------------------------------------------------------------------
def oblique_beta(theta_rad: float, M1: float, gamma: float = 1.4,
                 weak: bool = True) -> float:
    """Solve θ–β–M for the shock angle β given deflection θ and M1.

    Returns the *weak* root by default (smaller β, just above the Mach angle).
    Raises ValueError if θ exceeds θ_max(M1).
    """
    M1 = float(M1)
    if M1 <= 1.0:
        raise ValueError(f"oblique shock requires M1>1, got {M1}")
    mu = np.arcsin(1.0 / M1)
    pi2 = np.pi / 2.0

    def th_of_beta(beta):
        return np.arctan(
            2.0 / np.tan(beta) * (M1 ** 2 * np.sin(beta) ** 2 - 1.0)
            / (M1 ** 2 * (gamma + np.cos(2.0 * beta)) + 2.0)
        )

    # θ(β) is 0 at μ and π/2 with a max in between; find the peak first.
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(lambda b: -th_of_beta(b),
                          bounds=(mu + 1e-5, pi2 - 1e-5), method="bounded")
    beta_peak = float(res.x)
    theta_peak = th_of_beta(beta_peak)
    if theta_rad >= theta_peak:
        raise ValueError(
            f"deflection θ={np.degrees(theta_rad):.1f}° exceeds θ_max"
            f"={np.degrees(theta_peak):.1f}° for M={M1:.2f}"
        )

    f = lambda beta: th_of_beta(beta) - theta_rad
    if weak:
        return float(brentq(f, mu + 1e-6, beta_peak - 1e-6))
    return float(brentq(f, beta_peak + 1e-6, pi2 - 1e-6))


def theta_max(M1: float, gamma: float = 1.4) -> float:
    """Maximum oblique-shock deflection (radians) for the weak/strong split."""
    if M1 <= 1.0:
        return 0.0
    mu = np.arcsin(1.0 / M1)
    pi2 = np.pi / 2.0

    def th_of_beta(beta):
        return np.arctan(
            2.0 / np.tan(beta) * (M1 ** 2 * np.sin(beta) ** 2 - 1.0)
            / (M1 ** 2 * (gamma + np.cos(2.0 * beta)) + 2.0)
        )

    from scipy.optimize import minimize_scalar
    res = minimize_scalar(lambda b: -th_of_beta(b), bounds=(mu + 1e-5, pi2 - 1e-5),
                           method="bounded")
    return float(th_of_beta(res.x))


def oblique_shock(M1: float, theta_rad: float, gamma: float = 1.4):
    """Return (M2, P02/P01, β) for one oblique shock with weak-root β."""
    beta = oblique_beta(theta_rad, M1, gamma=gamma, weak=True)
    Mn1 = M1 * np.sin(beta)
    Mn2_sq = (1.0 + 0.5 * (gamma - 1.0) * Mn1 ** 2) / (gamma * Mn1 ** 2 - 0.5 * (gamma - 1.0))
    Mn2 = np.sqrt(max(Mn2_sq, 1e-9))
    M2 = float(Mn2 / np.sin(beta - theta_rad))
    # P0 recovery uses only the normal component
    _, _, _, P0_ratio = normal_shock(float(Mn1), gamma)
    return M2, float(P0_ratio), float(beta)


# ---------------------------------------------------------------------------
# Multi-ramp inlet design
# ---------------------------------------------------------------------------
@dataclass
class InletDesign:
    M_freestream: float
    theta_deg_per_ramp: np.ndarray
    beta_deg_per_ramp: np.ndarray
    M_after_each: np.ndarray
    eta_per_ramp: np.ndarray            # P0,i+1 / P0,i for each oblique
    eta_terminal: float                 # weak normal shock at throat
    eta_total: float                    # product
    M_terminal: float                   # M just before terminal normal shock
    sum_theta_deg: float
    feasible: bool                      # Σθ ≤ θ_max and terminal M slightly >1


def mixed_compression_inlet(
    M_inf: float,
    theta_deg_per_ramp,
    gamma: float = 1.4,
    theta_sum_max_deg: float = 28.0,
    M_terminal_min: float = 1.05,
) -> InletDesign:
    """Cascade N oblique ramps, then a terminal normal shock.

    Returns the per-ramp Mach progression and total P0 recovery.
    """
    thetas = np.atleast_1d(np.asarray(theta_deg_per_ramp, dtype=float))
    M = float(M_inf)
    M_after = []
    beta_list = []
    eta_list = []
    feas = True
    if M <= 1.0:
        # Subsonic — no shocks
        return InletDesign(
            M_freestream=M, theta_deg_per_ramp=thetas,
            beta_deg_per_ramp=np.zeros_like(thetas),
            M_after_each=np.full_like(thetas, M),
            eta_per_ramp=np.ones_like(thetas),
            eta_terminal=1.0, eta_total=1.0,
            M_terminal=M, sum_theta_deg=float(thetas.sum()),
            feasible=True,
        )
    for th_deg in thetas:
        th = np.radians(th_deg)
        try:
            M_new, eta, beta = oblique_shock(M, th, gamma=gamma)
        except ValueError:
            feas = False
            M_new, eta, beta = M, 1.0, 0.0
        M_after.append(M_new); eta_list.append(eta); beta_list.append(beta)
        M = M_new

    # Terminal weak normal shock (only if still supersonic)
    if M > 1.0:
        _, _, _, eta_term = normal_shock(M, gamma)
    else:
        eta_term = 1.0
    eta_total = float(np.prod(eta_list) * eta_term)

    if thetas.sum() > theta_sum_max_deg:
        feas = False
    if M < M_terminal_min:
        feas = False

    return InletDesign(
        M_freestream=float(M_inf),
        theta_deg_per_ramp=thetas,
        beta_deg_per_ramp=np.degrees(np.array(beta_list)),
        M_after_each=np.array(M_after),
        eta_per_ramp=np.array(eta_list),
        eta_terminal=float(eta_term),
        eta_total=eta_total,
        M_terminal=float(M),
        sum_theta_deg=float(thetas.sum()),
        feasible=bool(feas),
    )


def design_optimum_ramps(
    M_inf: float,
    n_ramps: int = 2,
    gamma: float = 1.4,
    theta_sum_max_deg: float = 28.0,
):
    """Pick equal-strength oblique ramps that maximise total P0 recovery
    at the design Mach. (Oswatitsch's optimum-recovery condition: each
    oblique shock has equal Mn1 — this implementation just sweeps a
    uniform θ per ramp and picks the best.)
    """
    if M_inf <= 1.0:
        return InletDesign(
            M_freestream=float(M_inf),
            theta_deg_per_ramp=np.zeros(n_ramps),
            beta_deg_per_ramp=np.zeros(n_ramps),
            M_after_each=np.full(n_ramps, M_inf),
            eta_per_ramp=np.ones(n_ramps),
            eta_terminal=1.0, eta_total=1.0,
            M_terminal=float(M_inf),
            sum_theta_deg=0.0, feasible=True,
        )
    th_grid = np.linspace(2.0, min(theta_sum_max_deg / max(n_ramps, 1), 14.0), 30)
    best = None
    for th in th_grid:
        d = mixed_compression_inlet(
            M_inf, [th] * n_ramps, gamma=gamma,
            theta_sum_max_deg=theta_sum_max_deg,
        )
        if not d.feasible:
            continue
        if best is None or d.eta_total > best.eta_total:
            best = d
    if best is None:
        # fallback to single normal shock
        from .compressibility import normal_shock as ns
        _, _, _, eta = ns(M_inf, gamma)
        return InletDesign(
            M_freestream=float(M_inf),
            theta_deg_per_ramp=np.zeros(n_ramps),
            beta_deg_per_ramp=np.zeros(n_ramps),
            M_after_each=np.full(n_ramps, M_inf),
            eta_per_ramp=np.ones(n_ramps),
            eta_terminal=float(eta), eta_total=float(eta),
            M_terminal=float(M_inf),
            sum_theta_deg=0.0, feasible=False,
        )
    return best


def inlet_recovery_curve(M_grid, n_ramps: int = 2, gamma: float = 1.4,
                         theta_sum_max_deg: float = 28.0) -> np.ndarray:
    """Return η_total(M) for an optimally-tuned N-ramp mixed-compression inlet."""
    M_grid = np.atleast_1d(np.asarray(M_grid, dtype=float))
    out = np.ones_like(M_grid)
    for i, M in enumerate(M_grid):
        d = design_optimum_ramps(float(M), n_ramps=n_ramps, gamma=gamma,
                                 theta_sum_max_deg=theta_sum_max_deg)
        out[i] = d.eta_total
    return out
