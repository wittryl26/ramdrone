"""Tier 23 — Translating-cowl + scheduled-throat solver.

A single design variable ξ ∈ [0,1] (normalised cowl axial position) sets

* x_cowl(ξ)     — physical lip station
* A_capture(ξ)  — local core area at the lip × cos(θ_eff)
* A_throat(ξ)   — geometric minimum area of the core *downstream* of the lip

For each free-stream Mach we solve

    ṁ_engine(ξ, M) = (1 − ε) · ṁ_capture(ξ, M)

via 1-D bisection in ξ, where

    ṁ_capture = ρ_∞ V_∞ · A_capture_eff(ξ, M)
    ṁ_engine  = A_throat(ξ) · P_t/√T_t · √(γ/R) · Ψ(γ)   (choked)
    P_t       = σ_comp · P_0,∞   (post-shock-system stagnation pressure)
    T_t       = T_0,∞             (adiabatic across the inlet)
    Ψ(γ)      = √γ · ((γ+1)/2)^(−(γ+1)/(2(γ−1)))

The solver returns engineered closure: capture, throat, ṁ values, the
implied spillage fraction, plus a `saturated` flag that tells the
designer when even ξ = 1 (cowl fully retracted) cannot meet ingestion.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Sequence
import numpy as np

from .params import Params
from .atmosphere import atmosphere_model
from .capture import CaptureModel, phi_capture
from .geometry_basis import BasisGeometry
from .inlets import design_optimum_ramps


# ---------------------------------------------------------------------------
@dataclass
class CowlSchedule:
    """Translating-cowl scheduler configuration."""
    x_min_frac:   float = 0.12      # fully extended (forward) lip x/L
    x_max_frac:   float = 0.26      # fully retracted (aft) lip x/L
    eps_margin:   float = 0.07      # start/unstart safety: ṁ_eng = (1-ε)·ṁ_cap
    A_min_factor: float = 0.6       # ≥ A_min_factor·A_throat,nominal
    A_max_factor: float = 4.0       # ≤ A_max_factor·A_throat,nominal
    use_phi:      bool  = True      # multiply A_capture by φ(M) (subsonic ramp-up)
    n_grid:       int   = 121       # x-grid for downstream-min throat search
    bisect_iters: int   = 60
    delta_unstart: float = 0.07     # A_throat ≤ A_req·(1+δ) shock-containment guard
    phi_start_min: float = 0.15     # at M < 1.2, require φ ≥ this for "started"

    # ----- Tier 24: β(x) bypass profile -------------------------------------
    # β(x, M) = β0 · exp(-((x/L − x_c)/w)²) · S(M)
    # where S(M) is a Tier-25 logistic envelope centred near transonic so
    # β acts only where it's needed (capture spike at M≈1–1.5) and decays
    # to ≈0 at high Mach where the cowl already matches.
    # Set beta_amp = 0 to disable the profile entirely.
    beta_amp:        float = 0.0     # β0 amplitude (0 disables the profile)
    beta_center_frac: float = 0.18   # spatial centre x_c/L (near cowl lip)
    beta_width_frac: float = 0.10    # spatial spread w/L
    # Tier 25: Mach-envelope S(M) — symmetric logistic bump centred at M_c
    # with half-width Δ. S = sech²((M − M_c)/Δ); S(M_c)=1, decays smoothly.
    beta_M_center:   float = 1.20    # transonic centre
    beta_M_width:    float = 0.40    # half-width (Δ)

    # ----- Tier 24: bleed-ring ---------------------------------------------
    # ṁ_bleed = min(C_b·ρ∞V∞·A_bleed, max(0, ṁ_cap − ṁ_eng_choke))
    # A_bleed expressed as a fraction of A_capture,max (= π·R_cowl²).
    bleed_C_b:        float = 0.0    # 0 disables. Typical 0.2–0.5.
    bleed_A_ratio:    float = 0.10   # A_bleed / A_capture,max (typical 0.05–0.15)
    bleed_k_penalty:  float = 0.15   # thrust penalty ≈ (1 − k·ṁ_b/ṁ_cap)


@dataclass
class CowlState:
    M_inf:                float
    xi:                   float
    x_cowl_m:             float
    A_capture_geom_m2:    float       # local core area at the lip
    A_capture_eff_m2:     float       # · cos(θ_eff) · φ(M) · (1−β)
    A_throat_eff_m2:      float
    A_throat_nominal_m2:  float
    mdot_capture_kgps:    float
    mdot_engine_kgps:     float
    mdot_spill_kgps:      float
    mdot_bleed_kgps:      float       # Tier 24
    f_spill:              float
    f_bleed:              float       # ṁ_bleed / ṁ_capture
    eta_bleed:            float       # 1 − k·f_bleed (thrust penalty factor)
    beta_at_cowl:         float       # β(x_cowl) actually applied
    sigma_comp:           float
    P_t_Pa:               float
    T_t_K:                float
    saturated_high:       bool        # ξ pinned at 1 — geometry too small
    saturated_low:        bool        # ξ pinned at 0 — over-capturing
    started:              bool        # passed φ_start gate
    notes:                tuple[str, ...]


# ---------------------------------------------------------------------------
def psi_choke(gamma: float) -> float:
    """Choked-flow constant Ψ(γ) such that ṁ = A · P_t/√T_t · √(γ/R)·Ψ(γ).

    Ψ(γ) = ((γ+1)/2)^(-(γ+1)/(2(γ-1)))
    """
    return ((gamma + 1.0) / 2.0) ** (-(gamma + 1.0) / (2.0 * (gamma - 1.0)))


def _theta_eff(M: float) -> float:
    """Effective stream-tube incidence; θ ≈ atan(1/M)."""
    return float(np.arctan(1.0 / max(M, 1e-3)))


def beta_envelope_M(M: float, sched: CowlSchedule) -> float:
    """Mach-envelope S(M) ∈ [0, 1] gating β(x) to the transonic band.

    S(M) = sech²((M − M_c)/Δ), so S(M_c) = 1 and S → 0 quickly outside
    the band. Returns 1 if `beta_M_width` ≤ 0 (envelope disabled).
    """
    if sched.beta_M_width <= 0.0:
        return 1.0
    z = (float(M) - sched.beta_M_center) / sched.beta_M_width
    # sech²(z) = 1/cosh²(z), numerically stable
    return float(1.0 / np.cosh(z) ** 2)


def beta_profile(x_over_L, sched: CowlSchedule, M: float | None = None) -> np.ndarray:
    """Bypass fraction β(x, M) ∈ [0, β0].

    β(x, M) = β0 · exp(-((x/L − x_c)/w)²) · S(M)

    `M=None` returns the bare spatial profile (S=1) for plotting; the
    solver always passes a Mach so the envelope is applied.
    """
    x = np.atleast_1d(np.asarray(x_over_L, dtype=float))
    if sched.beta_amp <= 0.0 or sched.beta_width_frac <= 0.0:
        return np.zeros_like(x)
    z = (x - sched.beta_center_frac) / sched.beta_width_frac
    spatial = sched.beta_amp * np.exp(-z * z)
    S = 1.0 if M is None else beta_envelope_M(M, sched)
    return spatial * S


def A_throat_downstream_min(bg: BasisGeometry, x_cowl: float,
                            n_grid: int = 121,
                            sched: CowlSchedule | None = None,
                            M: float | None = None) -> float:
    """min over x ∈ [x_cowl, L] of A_core(x)·(1−β(x, M)).

    With `sched=None` (or `sched.beta_amp==0`) this is the geometric
    duct minimum. With β > 0 the bypass profile bleeds area off the
    *available* core, lowering A_throat in the bleed band.
    """
    L = bg.L_total_m
    xs = np.linspace(max(x_cowl, 0.0), L, n_grid)
    A_xs = np.pi * bg.R(xs) ** 2
    if sched is not None and sched.beta_amp > 0.0:
        A_xs = A_xs * (1.0 - beta_profile(xs / L, sched, M))
    return float(np.min(A_xs))


def A_capture_geom(bg: BasisGeometry, x_cowl: float,
                   sched: CowlSchedule | None = None,
                   M: float | None = None) -> float:
    """Local core area at the lip × (1 − β(x_cowl, M)) when β is active."""
    A0 = float(np.pi * bg.R(np.array([x_cowl]))[0] ** 2)
    if sched is None or sched.beta_amp <= 0.0:
        return A0
    beta = float(beta_profile(np.array([x_cowl / bg.L_total_m]), sched, M)[0])
    return A0 * (1.0 - beta)


# ---------------------------------------------------------------------------
def _sigma_comp_at_M(M: float, n_ramps: int = 3,
                     fallback_sigma: float = 0.95) -> float:
    """Total-pressure recovery σ across the shock system at this Mach."""
    if M <= 1.05:
        return 1.0
    try:
        return float(design_optimum_ramps(M, n_ramps=n_ramps).eta_total)
    except Exception:
        return fallback_sigma


def _capture_and_engine(xi: float,
                        bg: BasisGeometry, p: Params, M: float,
                        sched: CowlSchedule,
                        sigma_comp: float,
                        cap_model: CaptureModel | None) -> tuple[float, float, dict]:
    """Return (ṁ_cap, ṁ_eng, diagnostics) at this ξ."""
    L = bg.L_total_m
    x_cowl = (sched.x_min_frac + xi * (sched.x_max_frac - sched.x_min_frac)) * L

    # Geometric capture (raw) and β-discounted capture.
    A_cap_raw = float(np.pi * bg.R(np.array([x_cowl]))[0] ** 2)
    beta_lip = float(beta_profile(np.array([x_cowl / L]), sched, M)[0])
    A_cap_geom = A_cap_raw * (1.0 - beta_lip)

    theta = _theta_eff(M)
    # incidence factor, ≈ M/√(1+M²) for atan(1/M)
    incidence = float(np.cos(theta))
    A_cap_eff = A_cap_geom * incidence
    if sched.use_phi and cap_model is not None:
        A_cap_eff *= float(phi_capture(M, cap_model))

    A_throat = A_throat_downstream_min(bg, x_cowl, sched.n_grid, sched=sched, M=M)

    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    gamma = p.const.gamma
    R_gas = p.const.R_J_per_kgK
    T_inf = atm.T_inf_K
    P_inf = atm.p_inf_Pa
    rho_inf = atm.rho_kgpm3
    V_inf = M * float(np.sqrt(gamma * R_gas * T_inf))

    mdot_cap = rho_inf * V_inf * A_cap_eff

    # Stagnation conditions at the throat: T0 conserved, P0 × σ.
    T0 = T_inf * (1.0 + 0.5 * (gamma - 1.0) * M * M)
    P0 = P_inf * (1.0 + 0.5 * (gamma - 1.0) * M * M) ** (gamma / (gamma - 1.0))
    P_t = P0 * sigma_comp
    T_t = T0
    psi = psi_choke(gamma)
    mdot_eng = A_throat * P_t / np.sqrt(T_t) * np.sqrt(gamma / R_gas) * psi

    diag = dict(x_cowl=x_cowl, A_cap_geom=A_cap_geom, A_cap_eff=A_cap_eff,
                A_cap_raw=A_cap_raw, beta_lip=beta_lip,
                A_throat=A_throat, P_t=P_t, T_t=T_t,
                rho_inf=rho_inf, V_inf=V_inf)
    return float(mdot_cap), float(mdot_eng), diag


def solve_cowl(bg: BasisGeometry, p: Params, M_inf: float,
               *, sched: CowlSchedule | None = None,
               capture_model: CaptureModel | None = None,
               n_ramps: int = 3) -> CowlState:
    """1-D bisection in ξ to drive ṁ_eng = (1−ε)·ṁ_cap.

    Saturates at ξ ∈ {0, 1} when the equality is not attainable in the
    cowl's stroke window.
    """
    sched = sched or CowlSchedule()
    sigma = _sigma_comp_at_M(M_inf, n_ramps=n_ramps)

    def F(xi: float) -> tuple[float, dict]:
        mc, me, diag = _capture_and_engine(xi, bg, p, M_inf, sched, sigma, capture_model)
        return me - (1.0 - sched.eps_margin) * mc, dict(mc=mc, me=me, **diag)

    # F(ξ) = ṁ_engine_choke − (1−ε)·ṁ_capture(ξ)
    # In our geometry the throat is downstream of the cowl stroke, so
    # ṁ_engine_choke is (nearly) ξ-independent and F is monotonically
    # decreasing in ξ (capture rises with retraction).
    F0, d0 = F(0.0)
    F1, d1 = F(1.0)
    notes: list[str] = []
    sat_lo = False
    sat_hi = False

    if F0 >= 0.0 and F1 >= 0.0:
        # Capture is below the engine's demand at every ξ → push to max
        # capture (ξ=1) and accept under-feeding. User's "throat too small".
        xi = 1.0
        Fb, db = F1, d1
        sat_hi = True
        notes.append("capture_limited: engine demand exceeds max capture")
    elif F0 <= 0.0 and F1 <= 0.0:
        # Capture exceeds engine's choke for every ξ → push to min
        # capture (ξ=0) to minimise spillage. User's "inlet too large".
        xi = 0.0
        Fb, db = F0, d0
        sat_lo = True
        notes.append("throat_limited: capture exceeds engine choke even fully extended")
    else:
        # Crossover guaranteed → bisection.
        a, b = 0.0, 1.0
        Fa, Fb = F0, F1
        for _ in range(sched.bisect_iters):
            xi = 0.5 * (a + b)
            Fmid, dmid = F(xi)
            if Fmid * Fa <= 0.0:
                b, Fb = xi, Fmid
            else:
                a, Fa = xi, Fmid
            if abs(b - a) < 1e-5:
                break
        Fb, db = F(xi)

    mc, me = db["mc"], db["me"]
    A_cap_geom = db["A_cap_geom"]
    A_cap_eff  = db["A_cap_eff"]
    A_throat   = db["A_throat"]
    x_cowl     = db["x_cowl"]
    P_t, T_t   = db["P_t"], db["T_t"]

    # Apply absolute A bounds (A_min/A_max relative to nominal throat).
    A_throat_nominal = float(np.pi * bg.radii_m[3] ** 2)
    A_min = sched.A_min_factor * A_throat_nominal
    A_max = sched.A_max_factor * A_throat_nominal
    if A_throat < A_min:
        notes.append(f"throat_below_A_min ({A_throat*1e4:.2f}<{A_min*1e4:.2f} cm²)")
    if A_throat > A_max:
        A_throat_clamped = A_max
        notes.append(f"throat_clamped_to_A_max ({A_max*1e4:.2f} cm²)")
        A_throat = A_throat_clamped
        # Re-evaluate engine ṁ at clamped A
        gamma = p.const.gamma
        R_gas = p.const.R_J_per_kgK
        psi = psi_choke(gamma)
        me = A_throat * P_t / np.sqrt(T_t) * np.sqrt(gamma / R_gas) * psi

    # Physical clamp: engine cannot ingest more than the inlet captures.
    # When me_choke > mc the throat is unchoked and ingestion = capture.
    if me > mc:
        notes.append(f"unchoked_throat: me_choke={me:.2f}>mc={mc:.2f} → engine=mc")
        me = mc

    # ----- Tier 24: bleed-ring -------------------------------------------
    # ṁ_bleed = min(C_b·ρ∞V∞·A_bleed, max(0, ṁ_cap − ṁ_eng_choke_pre))
    # Sized off A_capture,max = π·R_cowl² (control-vol radius at lip).
    rho_inf = db["rho_inf"]; V_inf = db["V_inf"]
    me_choke_pre = db["me"]   # pre-clamp choke value (for sizing demand)
    mdot_bleed = 0.0
    if sched.bleed_C_b > 0.0 and sched.bleed_A_ratio > 0.0:
        A_cap_max = float(np.pi * bg.radii_m[1] ** 2)
        A_bleed = sched.bleed_A_ratio * A_cap_max
        mdot_bleed_cap = sched.bleed_C_b * rho_inf * V_inf * A_bleed
        # Demand: any excess capture above the engine's *pre-margin* choke
        # value (use the unclamped me_choke_pre, since capture is the
        # quantity we're trying to drain).
        mdot_bleed_req = max(0.0, mc - me_choke_pre)
        mdot_bleed = float(min(mdot_bleed_cap, mdot_bleed_req))
        if mdot_bleed > 0.0:
            mc -= mdot_bleed
            # Re-clamp engine to the (possibly reduced) post-bleed capture.
            if me > mc:
                me = mc
            notes.append(
                f"bleed: ṁ_b={mdot_bleed:.2f} kg/s "
                f"(cap={mdot_bleed_cap:.2f}, req={mdot_bleed_req:.2f})"
            )
    f_bleed = mdot_bleed / max(mc + mdot_bleed, 1e-9)
    eta_bleed = float(max(0.0, 1.0 - sched.bleed_k_penalty * f_bleed))
    if f_bleed > 0.25:
        notes.append(f"bleed_excessive: f_bleed={f_bleed:.2f}>0.25 (geometry hint)")

    mdot_spill = max(mc - me, 0.0)
    f_spill = mdot_spill / max(mc, 1e-9)

    # Start-gate
    started = True
    if M_inf < 1.2 and capture_model is not None:
        phi = float(phi_capture(M_inf, capture_model))
        if phi < sched.phi_start_min:
            started = False
            notes.append(f"unstarted: phi={phi:.2f}<{sched.phi_start_min}")

    return CowlState(
        M_inf=float(M_inf), xi=float(xi),
        x_cowl_m=float(x_cowl),
        A_capture_geom_m2=float(A_cap_geom),
        A_capture_eff_m2=float(A_cap_eff),
        A_throat_eff_m2=float(A_throat),
        A_throat_nominal_m2=float(A_throat_nominal),
        mdot_capture_kgps=float(mc),
        mdot_engine_kgps=float(me),
        mdot_spill_kgps=float(mdot_spill),
        mdot_bleed_kgps=float(mdot_bleed),
        f_spill=float(f_spill),
        f_bleed=float(f_bleed),
        eta_bleed=float(eta_bleed),
        beta_at_cowl=float(db.get("beta_lip", 0.0)),
        sigma_comp=float(sigma),
        P_t_Pa=float(P_t), T_t_K=float(T_t),
        saturated_high=sat_hi, saturated_low=sat_lo,
        started=started,
        notes=tuple(notes),
    )


def cowl_sweep(bg: BasisGeometry, p: Params, M_grid: Sequence[float],
               *, sched: CowlSchedule | None = None,
               capture_model: CaptureModel | None = None) -> list[CowlState]:
    return [solve_cowl(bg, p, float(M), sched=sched,
                       capture_model=capture_model) for M in M_grid]
