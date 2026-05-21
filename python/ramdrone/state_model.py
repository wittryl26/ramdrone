"""Tier-29 reduced 6-DOF state-vector model.

State (body axis, FRD: x-fwd, y-right, z-down):

    X = [u, w, q, theta, v, r]

Longitudinal core: u (forward vel), w (vertical vel),
                   q (pitch rate), theta (pitch attitude).
Lateral minimal:   v (side vel), r (yaw rate).

Forces / moments are assembled from the existing modules:

  * Thrust  T(M, xi)            — VehicleSystem.evaluate
  * Drag    D(M, xi)            — VehicleSystem.evaluate
  * Normal  Z = -q_bar S CN(α)  — cp_model.cp_state contributions
  * Side    Y = q_bar S CYβ β   — CYβ ≈ -CNα_body (slender-body; fins×0)
  * Pitch   M = q_bar S L CM(α) + Mq*q + dCM/dδe·δe
  * Yaw     N = q_bar S L (Cnβ β + Cnr r̂ + Cnδr δr)

α is split into a slow trim manifold + fast perturbation:

    α(t) = α_trim(M, ξ) + δα,    δα = w/V

The model linearises about (M_trim, ξ_trim) into

    Ẋ = A X + B U,    U = [δe, δξ, δT]
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional
import numpy as np

from .params import Params
from .cp_model import (
    BasisGeometry, CowlSchedule, FinSet,
    cp_state, trim_state,
)
from .dyn_stability import damping_derivs
from .atmosphere import atmosphere_model
from .mass import mass_breakdown
from .vehicle import VehicleSystem


G = 9.80665


# ---------------------------------------------------------------------------
# State container
# ---------------------------------------------------------------------------

@dataclass
class State6DOF:
    u: float = 0.0          # forward velocity, m/s
    w: float = 0.0          # vertical velocity (body z, +down), m/s
    q: float = 0.0          # pitch rate, rad/s
    theta: float = 0.0      # pitch attitude, rad
    v: float = 0.0          # side velocity, m/s
    r: float = 0.0          # yaw rate, rad/s

    def to_array(self) -> np.ndarray:
        return np.array([self.u, self.w, self.q, self.theta, self.v, self.r])

    @classmethod
    def from_array(cls, x: np.ndarray) -> "State6DOF":
        return cls(*[float(xi) for xi in x])


@dataclass
class Controls:
    delta_e: float = 0.0    # pitch elevator pair, rad
    delta_xi: float = 0.0   # cowl perturbation about ξ_trim
    delta_T: float = 0.0    # thrust perturbation, N
    delta_r: float = 0.0    # yaw rudder pair, rad


@dataclass
class Forces:
    """Body-axis forces & moments (FRD)."""
    X: float; Y: float; Z: float
    L_roll: float; M_pitch: float; N_yaw: float
    # Diagnostics
    T_N: float; D_N: float; q_bar_Pa: float
    alpha_rad: float; beta_rad: float


# ---------------------------------------------------------------------------
# Trim cache: snapshot of all the slow quantities at (M_trim, ξ_trim)
# ---------------------------------------------------------------------------

@dataclass
class TrimCache:
    M_trim: float
    xi_trim: float
    V_trim: float
    rho: float
    a_inf: float
    q_bar: float
    S_ref: float
    L_ref: float           # = D_max
    mass: float
    I_yy: float
    I_zz: float
    alpha_trim: float
    # Aero coefficients about trim
    CN_alpha: float        # 1/rad
    dCM_dalpha: float      # 1/rad   (pitch stiffness, body-axis)
    dCM_ddelta_e: float    # 1/rad   (pair of pitch fins)
    Cmq: float             # pitch damping  (ref: D, q̂ = q D / 2V)
    Cnr: float             # yaw damping
    Cn_beta: float         # yaw stiffness (≈ -dCM_dalpha for axisym above CG)
    CY_beta: float         # side-force slope
    dCN_dxi: float         # ∂CN/∂ξ at α_trim  (inlet coupling)
    dCM_dxi: float         # ∂CM/∂ξ at α_trim
    # Trim baseline forces
    T_trim: float
    D_trim: float


def build_trim_cache(bg: BasisGeometry, p: Params, M_trim: float,
                     xi_trim: float, sched: CowlSchedule,
                     fins: Optional[FinSet] = None,
                     fuel_remaining: float = 1.0,
                     cg_aft_shift_frac: float = 0.06,
                     control_eff: float = 0.6,
                     vs: Optional[VehicleSystem] = None) -> TrimCache:
    """Snapshot all slow quantities used by `derivatives` and `linearize`."""
    tp = trim_state(bg, p, M_trim, xi_trim, sched, fins, fuel_remaining,
                    cg_aft_shift_frac=cg_aft_shift_frac,
                    control_eff=control_eff)
    dd = damping_derivs(bg, p, M_trim, xi_trim, sched, fins, fuel_remaining,
                        cg_aft_shift_frac=cg_aft_shift_frac)
    cps = cp_state(bg, p, M_trim, xi_trim, sched, fins, fuel_remaining,
                   cg_aft_shift_frac=cg_aft_shift_frac)
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    V = M_trim * atm.a_mps

    mb = mass_breakdown(p)
    m = (mb.m_payload_kg + mb.m_avionics_kg + mb.m_inlet_kg
         + mb.m_engine_kg + mb.m_structure_kg
         + mb.m_fuel_kg * fuel_remaining)
    if fins is not None:
        m += fins.n_fins * 0.20
    L_b = bg.L_total_m
    I_yy = m * L_b ** 2 / 12.0
    I_zz = I_yy                        # axisymmetric

    # --- Side / yaw stiffness from body slender-body theory ---
    # Body alone: CYβ ≈ -CNα_body, Cnβ ≈ -dCM_dα contribution from body.
    body = next((c for c in cps.contributions if c.name == "body"), None)
    inlet = next((c for c in cps.contributions if c.name == "inlet"), None)
    fin = next((c for c in cps.contributions if c.name == "fins"), None)
    CN_a_body = (body.CN_alpha if body else 0.0)
    CN_a_fin  = (fin.CN_alpha  if fin else 0.0)
    CY_beta = -(CN_a_body + 0.5 * CN_a_fin)        # 2 yaw fins ⇒ 0.5×
    # Yaw stiffness from body+inlet+0.5×fins (only the 2 yaw fins act)
    def _cm_contrib(c):
        return -c.CN_alpha * (c.x_CP_m - cps.x_CG_m) / cps.D_max_m
    Cn_beta = 0.0
    for c in cps.contributions:
        if c.name == "fins":
            Cn_beta += 0.5 * _cm_contrib(c)
        else:
            Cn_beta += _cm_contrib(c)
    Cn_beta = -Cn_beta                              # weather-cock: +β → +N

    # --- ∂(CN, CM)/∂ξ at α_trim via finite difference ---
    dxi = 1e-3
    cps_p = cp_state(bg, p, M_trim, min(xi_trim + dxi, 1.0), sched, fins,
                     fuel_remaining, cg_aft_shift_frac=cg_aft_shift_frac)
    cps_m = cp_state(bg, p, M_trim, max(xi_trim - dxi, 0.0), sched, fins,
                     fuel_remaining, cg_aft_shift_frac=cg_aft_shift_frac)
    sum_a = lambda s: sum(c.CN_alpha for c in s.contributions)
    dCN_dxi = (sum_a(cps_p) - sum_a(cps_m)) / (2 * dxi) * tp.alpha_trim_rad
    sum_cm = lambda s: sum(-c.CN_alpha * (c.x_CP_m - s.x_CG_m) / s.D_max_m
                            for c in s.contributions)
    dCM_dxi = (sum_cm(cps_p) - sum_cm(cps_m)) / (2 * dxi) * tp.alpha_trim_rad

    # --- Trim thrust and drag from VehicleSystem ---
    if vs is None:
        vs = VehicleSystem(bg=bg, p=p, cowl_schedule=sched)
    snap = vs.evaluate(M_trim)
    T_trim = float(snap.propulsion.F_thrust_N)
    D_trim = float(snap.aero_drag_total_N) if hasattr(snap, "aero_drag_total_N") else \
             float(getattr(snap.propulsion, "D_total_N", 0.0))
    # Fall back via closure_report if direct field not present
    if D_trim <= 0.0:
        from .closure_audit import closure_report
        rep = closure_report(snap, vs)
        D_trim = float(rep.drag.D_total_N)
        T_trim = float(rep.drag.F_thrust_N)

    return TrimCache(
        M_trim=M_trim, xi_trim=xi_trim,
        V_trim=V, rho=atm.rho_kgpm3, a_inf=atm.a_mps,
        q_bar=tp.q_Pa, S_ref=tp.S_ref_m2, L_ref=cps.D_max_m,
        mass=m, I_yy=I_yy, I_zz=I_zz,
        alpha_trim=tp.alpha_trim_rad,
        CN_alpha=tp.CN_alpha_total,
        dCM_dalpha=tp.dCM_dalpha,
        dCM_ddelta_e=2.0 * tp.dCM_ddelta_per_fin,    # pitch pair
        Cmq=dd.Cmq, Cnr=dd.Cnr,
        Cn_beta=Cn_beta, CY_beta=CY_beta,
        dCN_dxi=dCN_dxi, dCM_dxi=dCM_dxi,
        T_trim=T_trim, D_trim=D_trim,
    )


# ---------------------------------------------------------------------------
# Forces & moments (nonlinear small-angle form)
# ---------------------------------------------------------------------------

def forces_and_moments(state: State6DOF, controls: Controls,
                       tc: TrimCache) -> Forces:
    """Body-axis forces / moments for the reduced 6-DOF model.

    Uses the trim cache as the linearisation centre; α and β come from
    the instantaneous body velocities (small-angle definitions).
    """
    u = max(state.u, 1e-3)
    alpha = np.arctan2(state.w, u)
    beta  = np.arctan2(state.v, u)
    V = float(np.sqrt(state.u ** 2 + state.w ** 2 + state.v ** 2))
    q_bar = 0.5 * tc.rho * V * V if V > 1e-3 else tc.q_bar
    S, L = tc.S_ref, tc.L_ref

    # --- Axial / normal aero ---
    T = tc.T_trim + controls.delta_T
    # Drag scales ~ V²; spillage / inlet contribution captured via δξ
    D = tc.D_trim * (q_bar / max(tc.q_bar, 1.0)) \
        + q_bar * S * tc.dCN_dxi * controls.delta_xi * tc.alpha_trim
    CN = tc.CN_alpha * alpha
    Z_aero = -q_bar * S * CN              # +CN gives lift up ⇒ -Z

    # --- Side force ---
    CY = tc.CY_beta * beta
    Y_aero = q_bar * S * CY

    # --- Body-axis force balance (gravity rotated by θ about pitch only) ---
    sa, ca = np.sin(alpha), np.cos(alpha)
    st, ct = np.sin(state.theta), np.cos(state.theta)
    X_force = T * ca - D - tc.mass * G * st
    Z_force = Z_aero + T * sa + tc.mass * G * ct
    Y_force = Y_aero

    # --- Pitch moment ---
    qhat = state.q * L / (2.0 * max(V, 1.0))
    CM = (tc.dCM_dalpha * alpha
          + tc.dCM_ddelta_e * controls.delta_e
          + tc.dCM_dxi * controls.delta_xi
          + tc.Cmq * qhat)
    M_pitch = q_bar * S * L * CM

    # --- Yaw moment ---
    rhat = state.r * L / (2.0 * max(V, 1.0))
    # Rudder shares the elevator's authority (yaw fin pair)
    CN_yaw = (tc.Cn_beta * beta
              + tc.dCM_ddelta_e * controls.delta_r       # symmetric authority
              + tc.Cnr * rhat)
    N_yaw = q_bar * S * L * CN_yaw

    return Forces(
        X=X_force, Y=Y_force, Z=Z_force,
        L_roll=0.0, M_pitch=M_pitch, N_yaw=N_yaw,
        T_N=T, D_N=D, q_bar_Pa=q_bar,
        alpha_rad=alpha, beta_rad=beta,
    )


# ---------------------------------------------------------------------------
# State derivatives  Ẋ = f(X, U, t)
# ---------------------------------------------------------------------------

def derivatives(state: State6DOF, controls: Controls,
                tc: TrimCache) -> np.ndarray:
    """Reduced 6-DOF EOMs:

        m u̇ = X_force            +  m·(r v − q w)        (cross-coupling)
        m ẇ = Z_force            +  m·(q u − p v)        (p≡0)
        I_yy q̇ = M_pitch
        θ̇ = q
        m v̇ = Y_force            +  m·(p w − r u)
        I_zz ṙ = N_yaw
    """
    f = forces_and_moments(state, controls, tc)
    m, Iy, Iz = tc.mass, tc.I_yy, tc.I_zz
    du = f.X / m + (state.r * state.v - state.q * state.w)
    dw = f.Z / m + (state.q * state.u)
    dq = f.M_pitch / Iy
    dth = state.q
    dv = f.Y / m + (-state.r * state.u)
    dr = f.N_yaw / Iz
    return np.array([du, dw, dq, dth, dv, dr])


# ---------------------------------------------------------------------------
# Linearised small-perturbation form  Ẋ = A·δX + B·U
# ---------------------------------------------------------------------------

def linearize(tc: TrimCache) -> tuple[np.ndarray, np.ndarray,
                                      np.ndarray, np.ndarray]:
    """Return (A_long, B_long, A_lat, B_lat).

    Longitudinal δX = [δu, δw, q, δθ],  U = [δe, δξ, δT].
    Lateral      δX = [v, r],            U = [δr].

    Built by analytic differentiation of `forces_and_moments` /
    `derivatives` about the trim point (uses small-angle linearisation:
    α ≈ w/V, β ≈ v/V, q_bar held at trim, sinθ ≈ θ, cosθ ≈ 1).
    """
    V, m = tc.V_trim, tc.mass
    Iy, Iz = tc.I_yy, tc.I_zz
    qS = tc.q_bar * tc.S_ref
    qSL = qS * tc.L_ref

    # --- Aero stability derivatives (dimensional) ---
    Z_alpha = -qS * tc.CN_alpha          # ∂Z/∂α
    M_alpha =  qSL * tc.dCM_dalpha       # ∂M/∂α
    M_q     =  qSL * tc.Cmq * tc.L_ref / (2.0 * V)
    Y_beta  =  qS * tc.CY_beta
    N_beta  =  qSL * tc.Cn_beta
    N_r     =  qSL * tc.Cnr * tc.L_ref / (2.0 * V)

    # ∂Drag/∂V via D ∝ V² ⇒ dD/dV = 2 D / V
    X_V = -2.0 * tc.D_trim / max(V, 1.0)
    # ∂Z/∂V from lift ∝ V² at trim α
    Z_V = -2.0 * tc.CN_alpha * tc.alpha_trim * qS / max(V, 1.0)

    # Longitudinal A (state order: δu, δw, q, δθ).
    # δα = δw/V, w cross-couples through u̇ = ... + (-q w_trim) ≈ 0 at trim.
    A_long = np.array([
        # δu̇
        [X_V / m,           0.0,                  0.0,           -G ],
        # δẇ ≈ Z_α/m·(δw/V) + V·q   (V·q from kinematic q·u_trim term)
        [Z_V / m,           Z_alpha / (m * V),    V,              0.0],
        # q̇ = M_α/Iy · (δw/V) + M_q/Iy · q
        [0.0,               M_alpha / (Iy * V),   M_q / Iy,       0.0],
        # θ̇ = q
        [0.0,               0.0,                  1.0,            0.0],
    ])

    # Longitudinal B: U = [δe, δξ, δT]
    M_de = qSL * tc.dCM_ddelta_e
    M_dxi = qSL * tc.dCM_dxi
    Z_dxi = -qS * tc.dCN_dxi             # inlet normal-force perturbation
    B_long = np.array([
        [0.0,                 0.0,            1.0 / m],   # δT → δu̇
        [0.0,                 Z_dxi / m,      0.0    ],   # δξ → δẇ
        [M_de / Iy,           M_dxi / Iy,     0.0    ],   # δe, δξ → q̇
        [0.0,                 0.0,            0.0    ],
    ])

    # Lateral A (state: v, r)
    A_lat = np.array([
        [Y_beta / (m * V),    -V              ],   # v̇  (kinematic -V·r)
        [N_beta / (Iz * V),    N_r / Iz       ],   # ṙ
    ])
    # Lateral B: U = [δr]   (yaw rudder pair, same authority as elevator pair)
    N_dr = qSL * tc.dCM_ddelta_e
    B_lat = np.array([
        [0.0       ],
        [N_dr / Iz ],
    ])
    return A_long, B_long, A_lat, B_lat


# ---------------------------------------------------------------------------
# Tiny RK4 integrator (handy for sanity checks / autopilot tuning)
# ---------------------------------------------------------------------------

def step_rk4(state: State6DOF, controls: Controls,
             tc: TrimCache, dt: float) -> State6DOF:
    x = state.to_array()
    def f(xv):
        return derivatives(State6DOF.from_array(xv), controls, tc)
    k1 = f(x)
    k2 = f(x + 0.5 * dt * k1)
    k3 = f(x + 0.5 * dt * k2)
    k4 = f(x +       dt * k3)
    xn = x + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    return State6DOF.from_array(xn)


def simulate(state0: State6DOF, controls: Controls, tc: TrimCache,
             t_end: float, dt: float = 1e-3) -> dict:
    """Fixed-step RK4 simulation with constant controls. Returns dict of
    arrays keyed by state name plus 't_s'."""
    n = int(np.ceil(t_end / dt)) + 1
    t = np.arange(n) * dt
    X = np.zeros((n, 6))
    s = state0
    for i in range(n):
        X[i] = s.to_array()
        if i < n - 1:
            s = step_rk4(s, controls, tc, dt)
    return dict(t_s=t,
                u=X[:, 0], w=X[:, 1], q=X[:, 2], theta=X[:, 3],
                v=X[:, 4], r=X[:, 5])
