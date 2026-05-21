"""Dynamic stability — damping derivatives and longitudinal modes.

Built on top of `cp_model.cp_state` / `trim_state`.

Conventions (body axis, nose-up positive):
  * Cmq, Clp, Cnr — pitch / roll / yaw damping derivatives.
  * Reference length: D_max for pitch/yaw, b_fin (2·(R+span)) for roll.
  * 4-state linear longitudinal eigen-analysis (V, α, q, θ) about trim.
  * Inlet shock-pitch coupling: Mach-wave standing-wave frequency vs the
    short-period frequency, scaled by the inlet's share of CN_α.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Optional
import numpy as np

from .params import Params
from .cp_model import (
    BasisGeometry, CowlSchedule, FinSet,
    cp_state, trim_state, _fin_lift_slope, _x_lip_of_xi,
)
from .atmosphere import atmosphere_model
from .mass import mass_breakdown


# ---------------------------------------------------------------------------
# 1. Damping derivatives
# ---------------------------------------------------------------------------

@dataclass
class DampingDerivs:
    M: float
    xi: float
    Cmq: float          # pitch-rate damping  (rad^-1, ref: D)
    Cnr: float          # yaw-rate damping    (rad^-1, ref: D) ≈ Cmq for axisym
    Clp: float          # roll-rate damping   (rad^-1, ref: b)
    L_ref_m: float      # = D_max
    b_ref_m: float      # = 2 * (R_body + fin span)


def damping_derivs(bg: BasisGeometry, p: Params, M: float, xi: float,
                   sched: CowlSchedule, fins: Optional[FinSet] = None,
                   fuel_remaining: float = 1.0,
                   cg_aft_shift_frac: float = 0.06) -> DampingDerivs:
    """Semi-empirical damping derivatives for a slender ramjet.

    Pitch (Cmq):  body slender-body integral ∫ 2·r·(x-x_cg)² dx / (D³·L)
                  + fin term  -2·a_fin·(S_fin/S_ref)·(l_fin/D)²·n_pitch.
    Roll  (Clp):  fin-pair only -(a_fin/4)·(S_fin/S_ref)·(y_mac/b)²·n_fins.
    Yaw   (Cnr): ≈ Cmq for axisymmetric airframe.
    """
    cps = cp_state(bg, p, M, xi, sched, fins, fuel_remaining,
                   cg_aft_shift_frac=cg_aft_shift_frac)
    L = bg.L_total_m
    D = cps.D_max_m
    x_cg = cps.x_CG_m

    xs = np.linspace(0.0, L, 401)
    r = bg.R(xs)
    dCmq_body = -float(np.trapezoid(2.0 * r * (xs - x_cg) ** 2, xs)) / (D ** 3 * L)

    dCmq_fin = 0.0
    Clp = 0.0
    b_ref = D
    if fins is not None:
        a_fin = _fin_lift_slope(M, fins.AR_exposed, fins.sweep_deg)
        x_fin = fins.x_LE_root_m + 0.60 * fins.mac_m
        l_fin = x_fin - x_cg
        S_ref = float(np.pi * np.max(r) ** 2)
        n_pitch = fins.n_fins / 2.0
        V_fin = (fins.S_one_m2 / S_ref) * (l_fin / D) ** 2
        dCmq_fin = -2.0 * a_fin * V_fin * n_pitch

        R_body = float(bg.R(np.array([x_fin]))[0])
        y_mac = R_body + 0.40 * fins.span_m
        b_ref = 2.0 * (R_body + fins.span_m)
        Clp = -(a_fin / 4.0) * (fins.S_one_m2 / S_ref) * (y_mac / b_ref) ** 2 * fins.n_fins

    Cmq = dCmq_body + dCmq_fin
    return DampingDerivs(M=M, xi=xi, Cmq=Cmq, Cnr=Cmq, Clp=Clp,
                         L_ref_m=D, b_ref_m=b_ref)


# ---------------------------------------------------------------------------
# 2-3. Longitudinal modes (short-period + phugoid)
# ---------------------------------------------------------------------------

@dataclass
class LongModes:
    M: float
    xi: float
    omega_sp: float     # rad/s
    zeta_sp: float
    omega_ph: float
    zeta_ph: float
    sp_pass: bool
    ph_pass: bool
    eigvals: list


def longitudinal_modes(bg: BasisGeometry, p: Params, M: float, xi: float,
                       sched: CowlSchedule, fins: Optional[FinSet] = None,
                       fuel_remaining: float = 1.0,
                       cg_aft_shift_frac: float = 0.06) -> LongModes:
    """4-state linear longitudinal eigen-analysis [V, α, q, θ].

    Pass: ζ_sp > 0.20  AND  ζ_ph > -0.05 (phugoid may be lightly damped
    but must not diverge).
    """
    tp = trim_state(bg, p, M, xi, sched, fins, fuel_remaining,
                    cg_aft_shift_frac=cg_aft_shift_frac)
    dd = damping_derivs(bg, p, M, xi, sched, fins, fuel_remaining,
                        cg_aft_shift_frac=cg_aft_shift_frac)
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    V = M * atm.a_mps
    q_bar = tp.q_Pa
    S = tp.S_ref_m2
    D = dd.L_ref_m

    mb = mass_breakdown(p)
    m = (mb.m_payload_kg + mb.m_avionics_kg + mb.m_inlet_kg
         + mb.m_engine_kg + mb.m_structure_kg
         + mb.m_fuel_kg * fuel_remaining)
    if fins is not None:
        m += fins.n_fins * 0.20
    L_b = bg.L_total_m
    I_yy = m * L_b ** 2 / 12.0

    Z_alpha = -tp.CN_alpha_total * q_bar * S
    M_alpha =  tp.dCM_dalpha     * q_bar * S * D
    M_q     =  dd.Cmq            * q_bar * S * D * (D / (2.0 * V))
    Cd_trim = tp.Cd_trim
    X_V = -2.0 * Cd_trim * q_bar * S / max(V, 1.0)
    Z_V = -2.0 * tp.CN_alpha_total * tp.alpha_trim_rad * q_bar * S / max(V, 1.0)
    g = 9.80665

    A = np.array([
        [X_V / m,           0.0,                0.0,         -g ],
        [Z_V / (m * V),     Z_alpha / (m * V),  1.0,          0.0],
        [0.0,               M_alpha / I_yy,     M_q / I_yy,   0.0],
        [0.0,               0.0,                1.0,          0.0],
    ])
    eigs = np.linalg.eigvals(A)

    pairs, used = [], np.zeros(len(eigs), dtype=bool)
    for i, e in enumerate(eigs):
        if used[i]:
            continue
        for j in range(i + 1, len(eigs)):
            if not used[j] and np.isclose(eigs[j], np.conj(e), atol=1e-6) and abs(e.imag) > 1e-6:
                pairs.append(e); used[i] = True; used[j] = True
                break
        used[i] = True

    def mode(e):
        wn = abs(e); zeta = -e.real / wn if wn > 1e-9 else 0.0
        return wn, zeta

    if len(pairs) >= 2:
        pairs.sort(key=lambda e: -abs(e.imag))
        wn_sp, z_sp = mode(pairs[0]); wn_ph, z_ph = mode(pairs[1])
    elif len(pairs) == 1:
        wn_sp, z_sp = mode(pairs[0]); wn_ph, z_ph = 0.0, 0.0
    else:
        wn_sp = z_sp = wn_ph = z_ph = 0.0

    return LongModes(
        M=M, xi=xi,
        omega_sp=wn_sp, zeta_sp=z_sp,
        omega_ph=wn_ph, zeta_ph=z_ph,
        sp_pass=(z_sp > 0.20), ph_pass=(z_ph > -0.05),
        eigvals=[complex(e) for e in eigs],
    )


# ---------------------------------------------------------------------------
# 4. Inlet shock-pitch coupling
# ---------------------------------------------------------------------------

@dataclass
class InletCoupling:
    M: float
    xi: float
    f_shock_Hz: float
    f_short_period_Hz: float
    detune_ratio: float       # f_shock / f_sp
    coupling_strength: float  # inlet share of CN_α
    risk: str                 # 'low' | 'medium' | 'high'


def inlet_shock_coupling(bg: BasisGeometry, p: Params, M: float, xi: float,
                         sched: CowlSchedule,
                         fins: Optional[FinSet] = None,
                         fuel_remaining: float = 1.0,
                         cg_aft_shift_frac: float = 0.06) -> InletCoupling:
    """Forebody-shock standing-wave frequency vs short-period mode.

    f_shock ≈ a∞·sqrt(M²-1) / (2·l_fb) for M > 1.05; 0 otherwise.
    coupling = inlet CN_α / total CN_α.
    Risk = high if |detune-1|<0.20 AND coupling>0.30.
    """
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    cps = cp_state(bg, p, M, xi, sched, fins, fuel_remaining,
                   cg_aft_shift_frac=cg_aft_shift_frac)
    modes = longitudinal_modes(bg, p, M, xi, sched, fins, fuel_remaining,
                               cg_aft_shift_frac=cg_aft_shift_frac)

    x_lip = _x_lip_of_xi(sched, bg.L_total_m, xi)
    l_fb = max(x_lip, 1e-3)

    f_shock = atm.a_mps * np.sqrt(M ** 2 - 1.0) / (2.0 * l_fb) if M > 1.05 else 0.0
    f_sp = modes.omega_sp / (2.0 * np.pi) if modes.omega_sp > 0 else 1e-6

    sum_a = sum(c.CN_alpha for c in cps.contributions)
    inlet = next((c for c in cps.contributions if c.name == "inlet"), None)
    coupling = (inlet.CN_alpha / sum_a) if (inlet is not None and sum_a > 0) else 0.0

    detune = f_shock / max(f_sp, 1e-9)
    near = abs(detune - 1.0)
    if near < 0.20 and coupling > 0.30:
        risk = "high"
    elif near < 0.40 and coupling > 0.20:
        risk = "medium"
    else:
        risk = "low"

    return InletCoupling(M=M, xi=xi,
                         f_shock_Hz=f_shock, f_short_period_Hz=f_sp,
                         detune_ratio=detune, coupling_strength=coupling,
                         risk=risk)


# ---------------------------------------------------------------------------
# convenience sweep
# ---------------------------------------------------------------------------

def dynamics_sweep(bg: BasisGeometry, p: Params, sched: CowlSchedule,
                   M_grid, xi_of_M=None, fins: Optional[FinSet] = None,
                   fuel_remaining: float = 1.0,
                   cg_aft_shift_frac: float = 0.06):
    out = []
    M_grid = np.asarray(M_grid, dtype=float)
    for i, M in enumerate(M_grid):
        if xi_of_M is None:
            xi = 0.5
        elif callable(xi_of_M):
            xi = float(xi_of_M(M))
        else:
            xi = float(xi_of_M[i])
        dd = damping_derivs(bg, p, float(M), xi, sched, fins, fuel_remaining,
                            cg_aft_shift_frac=cg_aft_shift_frac)
        lm = longitudinal_modes(bg, p, float(M), xi, sched, fins, fuel_remaining,
                                cg_aft_shift_frac=cg_aft_shift_frac)
        ic = inlet_shock_coupling(bg, p, float(M), xi, sched, fins,
                                  fuel_remaining,
                                  cg_aft_shift_frac=cg_aft_shift_frac)
        out.append(dict(
            M=M, xi=xi,
            Cmq=dd.Cmq, Cnr=dd.Cnr, Clp=dd.Clp,
            omega_sp=lm.omega_sp, zeta_sp=lm.zeta_sp,
            omega_ph=lm.omega_ph, zeta_ph=lm.zeta_ph,
            sp_pass=lm.sp_pass, ph_pass=lm.ph_pass,
            f_shock_Hz=ic.f_shock_Hz, f_sp_Hz=ic.f_short_period_Hz,
            detune=ic.detune_ratio, coupling=ic.coupling_strength,
            risk=ic.risk,
        ))
    return out
