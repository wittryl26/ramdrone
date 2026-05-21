"""Tier 18/19 — Mach-dependent capture, spillage drag, passive bypass.

Two coupled physical effects model the inlet:

1. **Capture fraction** φ(M) — fraction of the geometric cowl-lip area
   actually swallowed by the inlet at a given freestream Mach. A logistic
   transition from bypass-dominated (subsonic) to full capture (ramjet
   regime).

       φ(M) = 1 / (1 + exp(−k · (M − M₀)))

2. **Passive bypass channel** β(x) — geometric split of the forebody
   cross-section into an engine *core* and an external *bypass*:

       A_total(x) = A_core(x) + A_bypass(x)
       A_bypass(x) = A_total(x) · β(x)
       β(x) = β₀ · exp(−(x − x_inlet)/L_bypass)        for x ≥ x_inlet
              β₀                                       for x <  x_inlet

The two combine so that:

    ṁ_air      = ρ∞ · V∞ · A_core(x_inlet) · φ(M) · η_inlet(M)
    A_spill    = A_inlet_max · (1 − φ(M))
    D_spill    = (1 − η_bypass) · C_spill · ½ ρ V² · A_spill
"""
from dataclasses import dataclass

import numpy as np


# ---------------------------------------------------------------------------
# 1) Logistic capture model
# ---------------------------------------------------------------------------
@dataclass
class CaptureModel:
    """Mach-dependent capture + spillage + bypass parameters.

    Tier-20 form anchors `M_start` to inlet compression strength
    (`sigma_comp`) instead of leaving M0 free.  If `M_start` is left as
    None it is computed from `sigma_comp` via
    `M_start = 1 + 0.6·sigma_comp`.
    """
    # Logistic capture (anchored)
    sigma_comp: float = 0.95      # 0.5–1.2 — compression strength
    M_start:    float | None = None  # if None, derived from sigma_comp
    k_sharp:    float = 6.0       # 4–8
    phi_floor:  float = 0.07      # 0.05–0.10
    phi_ceil:   float = 1.00

    # Spillage drag
    C_spill:    float = 1.00
    eta_bypass: float = 0.70      # default; overridden by geometry calibration

    # Passive bypass geometry  β(x) = β₀ · exp(−(x − x_inlet)/L_bypass), 0 upstream
    beta0:         float = 0.40   # 0.35–0.50
    L_bypass_frac: float = 0.15   # 0.12–0.18
    x_inlet_frac:  float = 0.18   # 0.15–0.25

    # Geometry-driven η_bypass model
    eta0:        float = 0.90
    a_curv:      float = 1.5
    b_diff:      float = 1.0
    Ckappa_ref:  float = 50.0     # m⁻² (normaliser for |d²A/dx²| / A_ref)
    D_ref:       float = 0.20     # m (normaliser for dA_bypass/dx / A_ref)

    # Back-compat shim — read M0 as the effective transition centre
    @property
    def M0(self) -> float:
        return self.M_start_effective

    @property
    def M_start_effective(self) -> float:
        if self.M_start is not None:
            return float(self.M_start)
        return 1.0 + 0.6 * float(self.sigma_comp)


def M_start_from_sigma(sigma_comp: float) -> float:
    """Inlet start-Mach proxy: M_start ≈ 1 + 0.6·σ_comp."""
    return 1.0 + 0.6 * float(sigma_comp)


def phi_capture(M, model: CaptureModel | None = None):
    """Logistic capture fraction φ(M) ∈ [phi_floor, phi_ceil],
    anchored to `M_start` (geometry-driven)."""
    if model is None: model = CaptureModel()
    M = np.asarray(M, dtype=float)
    sig = 1.0 / (1.0 + np.exp(-model.k_sharp * (M - model.M_start_effective)))
    return model.phi_floor + (model.phi_ceil - model.phi_floor) * sig


# Back-compat alias used elsewhere in the codebase
def capture_fraction(M, model: CaptureModel | None = None):
    return phi_capture(M, model)


def A_capture(M, A_inlet_max_m2: float,
              model: CaptureModel | None = None):
    """Effective captured area at Mach M."""
    return A_inlet_max_m2 * phi_capture(M, model)


def A_spill(M, A_inlet_max_m2: float,
            model: CaptureModel | None = None):
    """Spillage area = A_inlet_max · (1 − φ(M))."""
    return A_inlet_max_m2 * (1.0 - phi_capture(M, model))


def spillage_drag_N(M, A_inlet_max_m2: float, rho_kgpm3: float, V_mps: float,
                    model: CaptureModel | None = None) -> float:
    """D_spill = (1 − η_bypass) · C_spill · ½ ρ V² · A_spill."""
    if model is None: model = CaptureModel()
    q = 0.5 * rho_kgpm3 * V_mps * V_mps
    A_s = A_spill(M, A_inlet_max_m2, model)
    val = (1.0 - model.eta_bypass) * model.C_spill * q * np.maximum(A_s, 0.0)
    return float(val) if np.isscalar(M) else np.asarray(val)


# ---------------------------------------------------------------------------
# 2) Passive bypass geometry — A_total split into A_core + A_bypass
# ---------------------------------------------------------------------------
def beta_bypass(x_m, x_inlet_m: float, L_total_m: float,
                model: CaptureModel | None = None):
    """Bypass area fraction β(x). Per Tier-20 spec:
        β(x) = β₀ · exp(−(x − x_inlet)/L_bypass)   for x ≥ x_inlet
        β(x) = 0                                   for x <  x_inlet
    """
    if model is None: model = CaptureModel()
    x = np.asarray(x_m, dtype=float)
    L_bp = max(model.L_bypass_frac * L_total_m, 1e-6)
    downstream = (x >= x_inlet_m).astype(float)
    decay = np.exp(-np.maximum(x - x_inlet_m, 0.0) / L_bp)
    return np.clip(model.beta0 * decay * downstream, 0.0, 1.0)


def split_area(A_total, x_m, x_inlet_m: float, L_total_m: float,
               model: CaptureModel | None = None):
    """Return (A_core, A_bypass) such that A_core + A_bypass = A_total."""
    b = beta_bypass(x_m, x_inlet_m, L_total_m, model)
    A_total = np.asarray(A_total, dtype=float)
    A_bypass = A_total * b
    A_core   = A_total - A_bypass
    return A_core, A_bypass


# ---------------------------------------------------------------------------
# 3) Geometry-driven η_bypass — curvature + diffusion penalties
# ---------------------------------------------------------------------------
def eta_bypass_from_geometry(bg, model: CaptureModel | None = None,
                             n: int = 401) -> float:
    """Compute η_bypass from the bypass-region forebody quality:

        η_bypass = η₀ · exp(−a·⟨Ĉκ⟩ − b·⟨Ď⟩)

    where Ĉκ is normalised |d²A_total/dx²|/A_ref and Ď is normalised
    positive part of dA_bypass/dx, both averaged over [x_inlet, x_inlet+L_bypass].
    """
    if model is None: model = CaptureModel()
    L = float(bg.L_total_m)
    x_inlet = model.x_inlet_frac * L
    L_bp = model.L_bypass_frac * L
    x = np.linspace(x_inlet, x_inlet + L_bp, n)
    R = bg.R(x)
    A_total = np.pi * R * R
    A_ref = float(np.mean(A_total)) + 1e-9
    # curvature of A_total
    dA  = np.gradient(A_total, x)
    d2A = np.gradient(dA, x)
    Ckappa  = np.mean(np.abs(d2A)) / A_ref
    Ckappa_hat = Ckappa / max(model.Ckappa_ref, 1e-9)
    # diffusion of A_bypass
    A_bp = A_total * model.beta0 * np.exp(-(x - x_inlet) / max(L_bp, 1e-9))
    dA_bp = np.gradient(A_bp, x) / A_ref
    D_pos = np.mean(np.maximum(dA_bp, 0.0))
    D_hat = D_pos / max(model.D_ref, 1e-9)
    eta = model.eta0 * np.exp(-model.a_curv * Ckappa_hat - model.b_diff * D_hat)
    return float(np.clip(eta, 0.0, 0.95))


def sigma_comp_from_ramps(n_ramps: int, theta_deg: float) -> float:
    """Heuristic compression-strength proxy from ramp count + per-ramp angle.

        σ_comp ≈ 0.40 + 0.10·n_ramps + 0.010·(n_ramps·θ_deg)

    Calibrated so 2-ramp 7° → σ≈0.74 (M_start≈1.44),
                  3-ramp 8° → σ≈0.94 (M_start≈1.56),
                  4-ramp 8° → σ≈1.12 (M_start≈1.67).
    """
    theta_total = theta_deg * max(n_ramps, 1)
    return float(0.40 + 0.10 * n_ramps + 0.010 * theta_total)


def calibrate_capture(bg, n_ramps: int | None = None,
                      theta_deg: float | None = None,
                      base: CaptureModel | None = None) -> CaptureModel:
    """Build a CaptureModel anchored to the geometry:

    * σ_comp ← `sigma_comp_from_ramps(n_ramps, theta_deg)` (or bg defaults)
    * M_start ← `1 + 0.6·σ_comp`
    * η_bypass ← `eta_bypass_from_geometry(bg, model)`
    """
    if base is None: base = CaptureModel()
    n_r = int(n_ramps if n_ramps is not None else getattr(bg, "n_ramps", 2))
    th  = float(theta_deg if theta_deg is not None else getattr(bg, "theta_deg", 7.0))
    sigma = sigma_comp_from_ramps(n_r, th)
    m = CaptureModel(
        sigma_comp=sigma,
        M_start=None,
        k_sharp=base.k_sharp,
        phi_floor=base.phi_floor, phi_ceil=base.phi_ceil,
        C_spill=base.C_spill,
        eta_bypass=base.eta_bypass,                 # placeholder, overwritten
        beta0=base.beta0, L_bypass_frac=base.L_bypass_frac,
        x_inlet_frac=base.x_inlet_frac,
        eta0=base.eta0, a_curv=base.a_curv, b_diff=base.b_diff,
        Ckappa_ref=base.Ckappa_ref, D_ref=base.D_ref,
    )
    m.eta_bypass = eta_bypass_from_geometry(bg, m)
    return m
