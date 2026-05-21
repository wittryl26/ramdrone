"""Four-surface centre-of-pressure & static-margin model (Tier 27).

x_CP_total(M, ξ) is built as a normal-force-weighted average of four
contributions:

    body  (slender-body / area-rule)
    inlet (cowl-lip plane, ξ-dependent)
    fins  (Ackeret slope, swept clipped-delta planform)
    base  (nozzle exit / boat-tail)

Each contribution returns (CN_alpha, x_CP_m). The combined CP is

    x_CP_total = Σ CN_α_i · x_CP_i  /  Σ CN_α_i

Static margin is reported in *body-diameter* units:

    SM = (x_CP_total − x_CG) / D_max     (positive ⇒ statically stable)
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from .cowl import CowlSchedule
from .geometry_basis import BasisGeometry
from .params import Params


# ---------------------------------------------------------------------------
# fin geometry container
# ---------------------------------------------------------------------------

@dataclass
class FinSet:
    """Clipped-delta fin set — must match the FreeCAD macro defaults."""
    n_fins: int        = 4
    root_chord_m: float = 0.220
    tip_chord_m: float  = 0.090
    span_m: float       = 0.173
    sweep_deg: float    = 40.0
    tc_ratio: float     = 0.04
    x_LE_root_m: float  = 1.800
    cant_deg: float     = 1.5

    @property
    def mac_m(self) -> float:
        """Mean aerodynamic chord (trapezoid)."""
        c_r, c_t = self.root_chord_m, self.tip_chord_m
        return (2.0 / 3.0) * (c_r + c_t - c_r * c_t / (c_r + c_t))

    @property
    def S_one_m2(self) -> float:
        """Planform area of a single fin."""
        return 0.5 * (self.root_chord_m + self.tip_chord_m) * self.span_m

    @property
    def AR_exposed(self) -> float:
        """Exposed aspect ratio (per fin, single-side)."""
        return self.span_m ** 2 / max(self.S_one_m2, 1e-9)


# ---------------------------------------------------------------------------
# results
# ---------------------------------------------------------------------------

@dataclass
class CPContribution:
    name: str
    CN_alpha: float       # per radian
    x_CP_m: float


@dataclass
class CPState:
    M: float
    xi: float
    contributions: list = field(default_factory=list)
    x_CP_m: float = 0.0
    x_CG_m: float = 0.0
    D_max_m: float = 0.0
    SM: float = 0.0       # in body-diameter units
    sm_target_lo: float = 0.2
    sm_target_hi: float = 1.0
    in_band: bool = False


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _x_lip_of_xi(sched: CowlSchedule, L: float, xi: float) -> float:
    return (sched.x_min_frac + xi * (sched.x_max_frac - sched.x_min_frac)) * L


def _sm_target(M: float) -> tuple[float, float]:
    """Per-regime SM target band (body-diameter units, body axis)."""
    if M < 1.0:
        return (0.2, 0.8)
    if M < 1.5:
        return (0.5, 1.0)        # critical transonic / low-supersonic
    return (0.3, 0.8)


# ---------------------------------------------------------------------------
# 1. Body — slender body / area rule
# ---------------------------------------------------------------------------

def body_contribution(bg: BasisGeometry, M: float,
                      n_grid: int = 401) -> CPContribution:
    """Munk slender-body: dN/dx = q · (dA/dx); CP = ∫ x · max(dA/dx, 0)dx / Σ.

    Returns the body's normal-force coefficient slope per radian
    (referenced to the maximum cross-section A_ref) and the CP location.
    """
    L = bg.L_total_m
    x = np.linspace(0.0, L, n_grid)
    A = np.pi * bg.R(x) ** 2
    dAdx = np.gradient(A, x)
    growth = np.maximum(dAdx, 0.0)        # only expanding sections lift
    total = float(np.trapezoid(growth, x))
    if total <= 1e-12:
        return CPContribution("body", 0.0, 0.5 * L)
    x_cp = float(np.trapezoid(growth * x, x) / total)

    # CN_α from Munk: dCN/dα = 2·(A_base − A_nose)/A_ref
    A_ref = float(np.pi * np.max(bg.R(x)) ** 2)
    CN_alpha = 2.0 * (np.max(A) - A[0]) / A_ref
    # Mild Mach amplification (Pitts 1957 correlation, weak for slender bodies).
    CN_alpha *= 1.0 + 0.10 * max(M - 1.0, 0.0)
    return CPContribution("body", CN_alpha, x_cp)


# ---------------------------------------------------------------------------
# 2. Inlet — three-term physics model
#
#    inlet = forebody pre-compression  (CP forward of lip)
#          + lip suction               (CP at lip)
#          + shock-driven shift        (Mach-dep. fwd shift of inlet CP)
#
# All three are bundled into a single combined `inlet` CPContribution
# (CN_α-weighted average position) so the rest of the pipeline is
# unchanged. Sub-pieces are exposed via `inlet_subcontribs()` for
# diagnostics / plotting.
# ---------------------------------------------------------------------------

def inlet_subcontribs(bg: BasisGeometry, sched: CowlSchedule,
                      M: float, xi: float,
                      k_forebody: float = 3.0,
                      k_lip: float = 2.0,
                      k_shift: float = 0.25) -> list[CPContribution]:
    """Return [forebody, lip-suction, shock-shift] sub-contributions."""
    L = bg.L_total_m
    x_lip = _x_lip_of_xi(sched, L, xi)
    R_lip = float(bg.R(np.array([x_lip]))[0])
    A_cap = float(np.pi * R_lip ** 2)
    xs    = np.linspace(0.0, L, 401)
    A_ref = float(np.pi * np.max(bg.R(xs)) ** 2)

    # ---- (a) Forebody pre-compression ---------------------------------
    # The conical/ramped forebody (nose -> lip) generates strong cross-flow
    # pressure at angle of attack. Slender-body / cross-flow drag analogy:
    # dN/dx ~ q*(2*r(x)) for the forebody segment. Centroid of |dr/dx| over
    # the forebody gives the effective CP; total slope scales with the
    # ramp's wetted height delta.
    fb_mask = xs <= x_lip
    if fb_mask.sum() < 3:
        x_cp_fb, CN_fb = 0.5 * x_lip, 0.0
    else:
        x_fb = xs[fb_mask]
        R_fb = bg.R(x_fb)
        # weighting = local radius growth (compressive ramp loading)
        w = np.gradient(R_fb, x_fb)
        w = np.clip(w, 0.0, None)
        wsum = float(np.trapezoid(w, x_fb))
        if wsum <= 1e-12:
            x_cp_fb = 0.5 * x_lip
        else:
            x_cp_fb = float(np.trapezoid(w * x_fb, x_fb) / wsum)
        # Slope: forebody projected frontal area * Mach amplification
        A_fb_proj = float(np.pi * (R_lip ** 2 - bg.R(np.array([0.0]))[0] ** 2))
        # Pre-compression strengthens supersonically (oblique shocks line up).
        mach_amp_fb = 1.0 + 0.6 * max(M - 1.0, 0.0)
        CN_fb = k_forebody * (A_fb_proj / A_ref) * mach_amp_fb

    # ---- (b) Lip suction ---------------------------------------------
    # Sharp-LE supersonic lip generates concentrated suction force at the
    # lip plane. Strength rises through transonic via Prandtl-Glauert,
    # peaks near M~1.5, then decays as 1/sqrt(M^2-1).
    if M < 0.95:
        lip_amp = 1.0 / np.sqrt(max(1 - M ** 2, 0.05))
    elif M < 1.10:
        lip_amp = 3.0                          # transonic plateau
    else:
        lip_amp = 4.0 / np.sqrt(M ** 2 - 1.0)
    lip_amp = min(lip_amp, 4.0)
    CN_lip = k_lip * (A_cap / A_ref) * lip_amp
    x_cp_lip = x_lip

    # ---- (c) Shock-placement shift -----------------------------------
    # As M rises above design, the oblique shock from the forebody ramp
    # moves aft on the lip; equivalently the additive-drag CP shifts
    # *forward* of the lip into the forebody. We model this as a small
    # extra term whose CP slides linearly between (x_lip) at M=1 and
    # (forebody centroid) at M=3.
    M_clip = float(np.clip(M, 1.0, 3.0))
    blend = (M_clip - 1.0) / (3.0 - 1.0)        # 0 at M=1, 1 at M=3
    x_cp_shift = (1.0 - blend) * x_lip + blend * (0.5 * x_lip)
    # Strength scales with both capture area and the same shift amount,
    # so it disappears subsonically and at the design Mach.
    CN_shift = k_shift * (A_cap / A_ref) * blend * 4.0
    return [
        CPContribution("inlet_forebody", CN_fb,    x_cp_fb),
        CPContribution("inlet_lip",      CN_lip,   x_cp_lip),
        CPContribution("inlet_shock",    CN_shift, x_cp_shift),
    ]


def inlet_contribution(bg: BasisGeometry, sched: CowlSchedule,
                       M: float, xi: float) -> CPContribution:
    """Combined inlet CP — CN_α-weighted average of the three sub-pieces."""
    parts = inlet_subcontribs(bg, sched, M, xi)
    sum_a = sum(c.CN_alpha for c in parts)
    if sum_a <= 1e-12:
        return CPContribution("inlet", 0.0, _x_lip_of_xi(sched, bg.L_total_m, xi))
    x_cp = sum(c.CN_alpha * c.x_CP_m for c in parts) / sum_a
    return CPContribution("inlet", sum_a, x_cp)


# ---------------------------------------------------------------------------
# 3. Fins — Ackeret-blended swept clipped-delta
# ---------------------------------------------------------------------------

def _fin_lift_slope(M: float, AR: float, sweep_deg: float) -> float:
    """Per-fin 2D-corrected lift-curve slope (per rad), C^1 across all M.

    Three regimes:
      * subsonic (M < M_lo = 0.85):       Polhamus + Prandtl-Glauert
      * supersonic (M > M_hi = 1.20):     swept Ackeret  4 / sqrt(M_n^2 - 1)
      * transonic (M_lo <= M <= M_hi):    smoothstep blend on a *clipped*
        P-G (clip(M, 0.95)) and a *clipped* Ackeret (max(M, 1.05)) so the
        endpoint values are finite and the blend has no kink.

    The clipped-endpoint smoothstep removes the regime-boundary slope
    discontinuity that previously produced the SM peak at M=1.0-1.3.
    """
    a_low = 2 * np.pi * AR / (2.0 + np.sqrt(AR ** 2 * (1 + 0.25) + 4.0))
    cos_l = np.cos(np.radians(sweep_deg))

    def a_sub_at(Mq: float) -> float:
        Mq = min(Mq, 0.95)
        return a_low / np.sqrt(max(1.0 - Mq ** 2, 1e-3))

    def a_sup_at(Mq: float) -> float:
        Mn = max(Mq * cos_l, 1.05)
        return 4.0 / np.sqrt(Mn ** 2 - 1.0)

    # Hi-side endpoint must be above the swept-Ackeret cutoff
    # M_n = M*cos(sweep) > ~1.10 to avoid a second kink at the clip.
    M_lo = 0.85
    M_hi = max(1.30, 1.20 / max(cos_l, 0.30))
    if M <= M_lo:
        return a_sub_at(M)
    if M >= M_hi:
        return a_sup_at(M)
    # Cubic Hermite matching value AND slope at the seams: gives C^1
    # continuity and avoids any kink/peak in the transonic blend.
    h = M_hi - M_lo
    a0, a1 = a_sub_at(M_lo), a_sup_at(M_hi)
    eps = 1e-4
    m0 = (a_sub_at(M_lo) - a_sub_at(M_lo - eps)) / eps
    m1 = (a_sup_at(M_hi + eps) - a_sup_at(M_hi)) / eps
    t = (M - M_lo) / h
    h00 = (1 + 2 * t) * (1 - t) ** 2
    h10 = t * (1 - t) ** 2
    h01 = t ** 2 * (3 - 2 * t)
    h11 = t ** 2 * (t - 1)
    return h00 * a0 + h10 * h * m0 + h01 * a1 + h11 * h * m1


def fin_contribution(bg: BasisGeometry, fins: FinSet, M: float,
                     S_ref: Optional[float] = None) -> CPContribution:
    L = bg.L_total_m
    if S_ref is None:
        S_ref = float(np.pi * np.max(bg.R(np.linspace(0, L, 401))) ** 2)

    # Per-fin lift slope (relative to S_one), then sum over n_fins, then
    # divide by 2 because only half the fins (~2 of 4) carry load in pitch.
    a_per = _fin_lift_slope(M, fins.AR_exposed, fins.sweep_deg)
    eta_interf = 1.10                       # body-on-fin upwash carry-over
    n_eff = fins.n_fins / 2.0               # only the 2 lateral fins lift in pitch
    CN_alpha = eta_interf * n_eff * a_per * fins.S_one_m2 / S_ref

    # CP at root quarter chord swept aft to ~0.6·MAC (user spec).
    x_cp = fins.x_LE_root_m + 0.60 * fins.mac_m
    return CPContribution("fins", CN_alpha, x_cp)


# ---------------------------------------------------------------------------
# 4. Base / nozzle — small aft term
# ---------------------------------------------------------------------------

def base_contribution(bg: BasisGeometry, M: float,
                      k_base: float = 0.10) -> CPContribution:
    L = bg.L_total_m
    A_exit = float(np.pi * bg.R(np.array([L]))[0] ** 2)
    A_ref = float(np.pi * np.max(bg.R(np.linspace(0, L, 401))) ** 2)
    # Aft body convergence sucks the rear, mild aft-stabilising contribution.
    CN_alpha = k_base * (A_exit / A_ref) * (1.0 if M >= 1.0 else 0.6)
    return CPContribution("base", CN_alpha, L)


# ---------------------------------------------------------------------------
# CG model
# ---------------------------------------------------------------------------

def cg_position(bg: BasisGeometry, p: Params, fins: Optional[FinSet],
                fuel_remaining: float = 1.0,
                m_fins_each_kg: float = 0.20,
                cg_aft_shift_frac: float = 0.06) -> tuple[float, float]:
    """Mass-weighted CG along x. Returns (x_CG_m, m_total_kg).

    `cg_aft_shift_frac` rigidly shifts the heavy internals (engine + fuel
    tank) aft by this fraction of L. Tuned to land SM in the per-regime
    band without touching the planform. Set to 0.0 to recover the
    pre-Tier-27 baseline placement.
    """
    from .mass import mass_breakdown
    mb = mass_breakdown(p)
    L = bg.L_total_m

    # Component placements (axial centroids, fractions of L)
    x_payload  = 0.05 * L                              # nose bay
    x_avionics = 0.10 * L
    x_inlet    = 0.18 * L                              # cowl-lip station
    x_engine   = (0.45 + cg_aft_shift_frac) * L        # combustor zone
    x_fuel0    = (0.45 + cg_aft_shift_frac) * L        # tank centroid (full)
    x_fuel1    = (0.25 + cg_aft_shift_frac) * L        # forward shift as it drains
    x_struct   = 0.50 * L                              # uniform skin

    x_fuel = x_fuel0 + (1.0 - fuel_remaining) * (x_fuel1 - x_fuel0)
    m_fuel_now = mb.m_fuel_kg * fuel_remaining

    items = [
        (mb.m_payload_kg,  x_payload),
        (mb.m_avionics_kg, x_avionics),
        (mb.m_inlet_kg,    x_inlet),
        (mb.m_engine_kg,   x_engine),
        (mb.m_structure_kg, x_struct),
        (m_fuel_now,       x_fuel),
    ]
    if fins is not None:
        x_fin_cg = fins.x_LE_root_m + 0.40 * fins.mac_m
        items.append((fins.n_fins * m_fins_each_kg, x_fin_cg))

    m_tot = sum(m for m, _ in items)
    x_cg = sum(m * x for m, x in items) / max(m_tot, 1e-9)
    return float(x_cg), float(m_tot)


# ---------------------------------------------------------------------------
# CP / SM evaluator
# ---------------------------------------------------------------------------

def cp_state(bg: BasisGeometry, p: Params, M: float, xi: float,
             sched: CowlSchedule, fins: Optional[FinSet] = None,
             fuel_remaining: float = 1.0,
             cg_aft_shift_frac: float = 0.06) -> CPState:
    contribs = [
        body_contribution(bg, M),
        inlet_contribution(bg, sched, M, xi),
        base_contribution(bg, M),
    ]
    if fins is not None:
        contribs.append(fin_contribution(bg, fins, M))

    sum_a = sum(c.CN_alpha for c in contribs)
    if sum_a <= 1e-12:
        x_cp = 0.5 * bg.L_total_m
    else:
        x_cp = sum(c.CN_alpha * c.x_CP_m for c in contribs) / sum_a

    x_cg, _ = cg_position(bg, p, fins, fuel_remaining,
                          cg_aft_shift_frac=cg_aft_shift_frac)
    L = bg.L_total_m
    D_max = 2.0 * float(np.max(bg.R(np.linspace(0, L, 401))))
    sm = (x_cp - x_cg) / D_max
    lo, hi = _sm_target(M)
    return CPState(
        M=M, xi=xi, contributions=contribs,
        x_CP_m=x_cp, x_CG_m=x_cg, D_max_m=D_max,
        SM=sm, sm_target_lo=lo, sm_target_hi=hi,
        in_band=(lo <= sm <= hi),
    )


# ---------------------------------------------------------------------------
# sweep convenience
# ---------------------------------------------------------------------------

def cp_sweep(bg: BasisGeometry, p: Params, sched: CowlSchedule,
             M_grid, xi_of_M=None, fins: Optional[FinSet] = None,
             fuel_remaining: float = 1.0,
             cg_aft_shift_frac: float = 0.06):
    """Return list[CPState] over M_grid with ξ taken from xi_of_M (callable
    or array). If xi_of_M is None, ξ=0.5 is used."""
    out = []
    M_grid = np.asarray(M_grid, dtype=float)
    for i, M in enumerate(M_grid):
        if xi_of_M is None:
            xi = 0.5
        elif callable(xi_of_M):
            xi = float(xi_of_M(M))
        else:
            xi = float(xi_of_M[i])
        out.append(cp_state(bg, p, float(M), xi, sched, fins, fuel_remaining,
                            cg_aft_shift_frac=cg_aft_shift_frac))
    return out


# ---------------------------------------------------------------------------
# Trim solver — α_trim, control authority, trim drag
# ---------------------------------------------------------------------------

@dataclass
class TrimPoint:
    M: float
    xi: float
    alpha_trim_rad: float       # body AoA at 1-g level flight
    alpha_trim_deg: float
    delta_trim_rad: float       # fin deflection to hold α_trim (= 0 here)
    CN_alpha_total: float       # 1/rad
    q_Pa: float
    S_ref_m2: float
    L_required_N: float         # m·g
    L_avail_per_rad_N: float    # CN_α·q·S_ref
    alpha_max_rad: float        # CN_α·alpha = stall placeholder (CN<=2)
    Cd_trim: float              # induced drag coefficient at α_trim
    D_trim_N: float             # induced drag force at α_trim
    dCM_dalpha: float           # rad^-1, body axis (negative = stable)
    dCM_ddelta_per_fin: float   # rad^-1, control derivative for one fin


@dataclass
class ControlPoint:
    M: float
    xi: float
    delta_max_rad: float
    dCM_ddelta: float           # combined elevator pair, rad^-1
    CM_at_dmax: float           # control moment at full deflection
    alpha_capability_rad: float # |dCM_ddelta|·delta_max / |dCM_dalpha|
    alpha_capability_deg: float
    CM_inlet_max: float         # |inlet pitch contribution at α=10°| upper-bound
    authority_margin: float     # alpha_capability / required-trim-α
    pass_: bool


def _q_and_Sref(bg, p, M):
    from .atmosphere import atmosphere_model
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    V = M * atm.a_mps
    q = 0.5 * atm.rho_kgpm3 * V * V
    L = bg.L_total_m
    S_ref = float(np.pi * np.max(bg.R(np.linspace(0.0, L, 401))) ** 2)
    return q, S_ref, atm.rho_kgpm3


def trim_state(bg: BasisGeometry, p: Params, M: float, xi: float,
               sched: CowlSchedule, fins: Optional[FinSet] = None,
               fuel_remaining: float = 1.0,
               cg_aft_shift_frac: float = 0.06,
               g_load: float = 1.0,
               control_eff: float = 0.6) -> TrimPoint:
    """Solve for α_trim at level flight and report control derivatives.

    Assumptions:
      * Axisymmetric body, no inherent CM_0, no thrust offset → α_trim is
        the AoA needed to balance weight (lift = m·g·n).
      * Linear normal-force model: CN(α) = CN_α · α, valid up to α≈12°.
      * Trim is at zero fin deflection; fin deflection capability is
        reported separately as control authority (see `control_state`).
    """
    cps = cp_state(bg, p, M, xi, sched, fins, fuel_remaining,
                   cg_aft_shift_frac=cg_aft_shift_frac)
    q, S_ref, _ = _q_and_Sref(bg, p, M)

    # 1-g lift requirement
    from .mass import mass_breakdown
    mb = mass_breakdown(p)
    m_now = (mb.m_payload_kg + mb.m_avionics_kg + mb.m_inlet_kg
             + mb.m_engine_kg + mb.m_structure_kg
             + mb.m_fuel_kg * fuel_remaining)
    if fins is not None:
        m_now += fins.n_fins * 0.20
    g = 9.80665
    L_req = m_now * g * g_load
    L_avail_per_rad = cps.contributions  # placeholder, sum below

    sum_a = sum(c.CN_alpha for c in cps.contributions)
    L_per_rad = sum_a * q * S_ref
    alpha_trim = L_req / max(L_per_rad, 1e-9)

    # Stability derivative (per radian, body axis, nose-up positive)
    dCM_da = 0.0
    for c in cps.contributions:
        # CM contribution per α: -CN_α·(x_CP - x_CG)/L_ref, ref length = D
        dCM_da += -c.CN_alpha * (c.x_CP_m - cps.x_CG_m) / cps.D_max_m

    # Per-fin control derivative (one fin's dCN/dδ contribution)
    if fins is not None:
        a_per_fin = _fin_lift_slope(M, fins.AR_exposed, fins.sweep_deg)
        x_fin = fins.x_LE_root_m + 0.60 * fins.mac_m
        dCN_ddelta = control_eff * a_per_fin * fins.S_one_m2 / S_ref
        dCM_ddelta_one = -dCN_ddelta * (x_fin - cps.x_CG_m) / cps.D_max_m
    else:
        dCM_ddelta_one = 0.0

    # Trim drag (induced + pressure drag on body at α): use the
    # slender-body cross-flow estimate Cd_α ≈ CN_α · α^2 (small angle).
    Cd_trim = sum_a * alpha_trim ** 2
    D_trim = Cd_trim * q * S_ref

    # Stall placeholder (CN_total ≤ 2 → α_max)
    alpha_max = 2.0 / max(sum_a, 1e-6)

    return TrimPoint(
        M=M, xi=xi,
        alpha_trim_rad=alpha_trim, alpha_trim_deg=np.degrees(alpha_trim),
        delta_trim_rad=0.0,
        CN_alpha_total=sum_a, q_Pa=q, S_ref_m2=S_ref,
        L_required_N=L_req, L_avail_per_rad_N=L_per_rad,
        alpha_max_rad=alpha_max,
        Cd_trim=Cd_trim, D_trim_N=D_trim,
        dCM_dalpha=dCM_da, dCM_ddelta_per_fin=dCM_ddelta_one,
    )


def control_state(bg: BasisGeometry, p: Params, M: float, xi: float,
                  sched: CowlSchedule, fins: FinSet,
                  fuel_remaining: float = 1.0,
                  cg_aft_shift_frac: float = 0.06,
                  delta_max_deg: float = 15.0,
                  control_eff: float = 0.6,
                  alpha_check_deg: float = 5.0) -> ControlPoint:
    """Quantify pitch control authority of the elevator pair.

    The 4-fin set splits as (2 pitch elevators, 2 yaw rudders). Each
    pitch fin produces dCN/dδ = `control_eff` · a_fin · S_fin / S_ref;
    moment about CG: ΔCM = -dCN/dδ · (x_fin - x_CG) / D.

    Pass criterion: with full δ_max deflection, the control moment must
    exceed the inlet's worst-case pitching moment at the check AoA so
    the inlet can never override the elevators.
    """
    tp = trim_state(bg, p, M, xi, sched, fins, fuel_remaining,
                    cg_aft_shift_frac=cg_aft_shift_frac,
                    control_eff=control_eff)
    cps = cp_state(bg, p, M, xi, sched, fins, fuel_remaining,
                   cg_aft_shift_frac=cg_aft_shift_frac)
    n_pitch = 2
    delta_max = np.radians(delta_max_deg)
    dCM_dd = n_pitch * tp.dCM_ddelta_per_fin
    CM_at_dmax = abs(dCM_dd * delta_max)
    alpha_cap = CM_at_dmax / max(abs(tp.dCM_dalpha), 1e-9)

    # Worst-case inlet moment at α_check (used as the upset disturbance)
    inlet = next((c for c in cps.contributions if c.name == "inlet"), None)
    alpha_check = np.radians(alpha_check_deg)
    if inlet is not None:
        CM_inlet = abs(inlet.CN_alpha * (inlet.x_CP_m - cps.x_CG_m)
                       / cps.D_max_m * alpha_check)
    else:
        CM_inlet = 0.0

    margin = alpha_cap / max(tp.alpha_trim_rad + alpha_check, 1e-9)
    return ControlPoint(
        M=M, xi=xi, delta_max_rad=delta_max,
        dCM_ddelta=dCM_dd, CM_at_dmax=CM_at_dmax,
        alpha_capability_rad=alpha_cap,
        alpha_capability_deg=np.degrees(alpha_cap),
        CM_inlet_max=CM_inlet,
        authority_margin=margin,
        pass_=(CM_at_dmax > 1.5 * CM_inlet),
    )


def trim_sweep(bg: BasisGeometry, p: Params, sched: CowlSchedule,
               M_grid, xi_of_M=None, fins: Optional[FinSet] = None,
               fuel_remaining: float = 1.0,
               cg_aft_shift_frac: float = 0.06,
               g_load: float = 1.0):
    out = []
    M_grid = np.asarray(M_grid, dtype=float)
    for i, M in enumerate(M_grid):
        if xi_of_M is None:
            xi = 0.5
        elif callable(xi_of_M):
            xi = float(xi_of_M(M))
        else:
            xi = float(xi_of_M[i])
        out.append(trim_state(bg, p, float(M), xi, sched, fins, fuel_remaining,
                              cg_aft_shift_frac=cg_aft_shift_frac,
                              g_load=g_load))
    return out
