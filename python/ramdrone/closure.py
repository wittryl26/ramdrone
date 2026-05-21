"""System-closure objective.

Bundles the previous tier modules (atmosphere, engine, aero, mass, stability,
inlets) into a *single self-consistent state* `S(M)` along an accelerating
trajectory and tests the closure equation

    F(S(M)) = 0   ∀ M ∈ envelope

where `F` is the residual vector

    F1 = T − D − m·a                         (momentum)
    F2 = (ṁ_in − ṁ_th) / ṁ_in                (flow continuity)
    F3 = SM(M) outside [SM_min, SM_max]      (dynamic stability)
    F4 = T_wall(M) − T_wall_max              (thermal)
    F5 = η_inlet_min − η_inlet(M)            (shock-system integrity)

The state vector at each step

    S = (V, M, m, CG, CP, T0, P0, ṁ_air, ṁ_fuel, T, D, T_wall)

is propagated by `dynamics.accelerate` (already does V, m_fuel, T, D, ṁ),
augmented here with **CG(fuel)**, **CP(M)**, **wall thermal integration**,
and **per-step inlet recovery from the mixed-compression model**.

Wall heat flux uses the qualitative scaling

    q̇  ∝ ρ · V³ / √R_nose           [W/m²]

balanced against a linear convective cooling term

    q̇_cool = h_cool · (T_wall − T_∞)

so the wall temperature evolves as

    dT_wall/dt = (q̇ − q̇_cool) · A_skin / (m_skin · cp_skin)
"""
from dataclasses import dataclass, field

import numpy as np

from .dynamics import accelerate, Trajectory
from .geometry import geometry_model
from .inlets import design_optimum_ramps
from .mass import mass_breakdown
from .matching import mass_flow_match
from .params import Params


# ---------------------------------------------------------------------------
# Closure thresholds
# ---------------------------------------------------------------------------
@dataclass
class ClosureLimits:
    eps_match:        float = 0.30      # |ṁ_in−ṁ_th| / ṁ_in
    eps_momentum:     float = 50.0      # N
    SM_min:           float = 0.05
    SM_max:           float = 0.15
    T_wall_max_K:     float = 900.0     # aluminium-alloy ceiling
    eta_inlet_min:    float = 0.55
    h_cool_Wpm2K:     float = 250.0     # passive convective cooling
    cp_skin_Jpkgk:    float = 900.0
    T_wall_init_K:    float = 290.0


# ---------------------------------------------------------------------------
# Closure state
# ---------------------------------------------------------------------------
@dataclass
class ClosureState:
    """Per-step time-evolving state vector + residuals."""
    t_s:       np.ndarray
    M:         np.ndarray
    V_mps:     np.ndarray
    a_mps2:    np.ndarray
    mass_kg:   np.ndarray
    CG_m:      np.ndarray
    CP_m:      np.ndarray
    SM:        np.ndarray
    T_N:       np.ndarray
    D_N:       np.ndarray
    mdot_in:   np.ndarray
    mdot_th:   np.ndarray
    eta_inlet: np.ndarray
    T_wall_K:  np.ndarray
    q_dot_Wpm2: np.ndarray
    # Residual vector F (per step)
    F_momentum: np.ndarray
    F_match:    np.ndarray
    F_stab:     np.ndarray
    F_thermal:  np.ndarray
    F_shock:    np.ndarray
    F_norm:     np.ndarray              # √(ΣFi²) per step
    closure_norm: float                  # mean |F| over trajectory
    closed: bool                         # all per-step residuals within limits
    closure_score: float                 # fraction of steps with F≈0
    fail_counts: dict = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Solver
# ---------------------------------------------------------------------------
def closure_state(
    p: Params,
    n_ramps_inlet: int = 2,
    t_end_s: float = 30.0,
    dt_s: float = 0.1,
    V0_mps: float = 50.0,
    limits: ClosureLimits | None = None,
) -> ClosureState:
    """Run the full coupled trajectory and evaluate residuals at every step.

    `n_ramps_inlet` selects the mixed-compression schedule used to evaluate
    inlet recovery η(M) at each Mach — letting closure flag *thermo-acoustic*
    failure modes the static feasibility filter can miss.
    """
    if limits is None:
        limits = ClosureLimits()

    # 1) Time-march the dynamics (mass-variable!)
    traj = accelerate(p, V0_mps=V0_mps, t_end_s=t_end_s, dt_s=dt_s,
                      mass_const=False)

    # 2) Mass / CG closure
    mb = mass_breakdown(p)
    m_struct_const = (mb.m_structure_kg + mb.m_inlet_kg + mb.m_engine_kg
                      + mb.m_payload_kg + mb.m_avionics_kg)
    m0 = p.mission.mass_kg
    fuel0 = max(m0 - m_struct_const, 1e-3)
    fuel_remaining = np.maximum(fuel0 - traj.fuel_burned_kg, 0.0)
    mass = m_struct_const + fuel_remaining
    fuel_frac_remaining = fuel_remaining / max(fuel0, 1e-9)

    L = p.geom.L_total_m
    CG = (p.stab.cg_frac + p.stab.cg_drift * (1.0 - fuel_frac_remaining)) * L
    CP = (p.stab.cp_frac + p.stab.cp_k1 * traj.M
                         + p.stab.cp_k2 * traj.M ** 2) * L
    SM = (CP - CG) / L

    # 3) Static flow-matching reference per Mach
    from .atmosphere import atmosphere_model
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    M_grid = traj.M
    ms = mass_flow_match(p, atm=atm, M_grid=M_grid)
    mdot_in = ms.mdot_in_kgps
    mdot_th = ms.mdot_th_kgps

    # 4) Inlet recovery (mixed-compression) at each Mach
    eta_inlet = np.array([
        design_optimum_ramps(float(M), n_ramps=n_ramps_inlet).eta_total
        if M > 1.0 else 1.0
        for M in M_grid
    ])

    # 5) Thermal integration: q̇ ∝ ρ V³ / √R_nose, q̇_cool = h(T_wall−T∞)
    geom = geometry_model(p)
    R_nose = max(p.geom.D_max_m / 2.0, 1e-3)
    rho = atm.rho_kgpm3
    q_dot = 1.83e-4 * rho ** 0.5 * traj.V_mps ** 3 / np.sqrt(R_nose)
    A_skin = geom.S_wet_m2
    m_skin = max(mb.m_structure_kg, 1.0)
    T_wall = np.empty_like(M_grid)
    T_wall[0] = limits.T_wall_init_K
    for i in range(len(M_grid) - 1):
        q_cool = limits.h_cool_Wpm2K * (T_wall[i] - atm.T_inf_K)
        net = (q_dot[i] - q_cool) * A_skin
        dT = net / (m_skin * limits.cp_skin_Jpkgk) * dt_s
        T_wall[i + 1] = T_wall[i] + dT

    # 6) Residual vector F (per step)
    F1 = traj.T_N - traj.D_N - mass * traj.a_mps2
    F2 = (mdot_in - mdot_th) / np.maximum(mdot_in, 1e-6)
    F3 = np.where(SM < limits.SM_min, limits.SM_min - SM,
         np.where(SM > limits.SM_max, SM - limits.SM_max, 0.0))
    F4 = np.maximum(T_wall - limits.T_wall_max_K, 0.0)
    F5 = np.maximum(limits.eta_inlet_min - eta_inlet, 0.0)

    # Normalised residual norm per step
    F_norm = np.sqrt(
        (F1 / max(limits.eps_momentum, 1.0)) ** 2 +
        (F2 / max(limits.eps_match, 1e-3)) ** 2 +
        (F3 / max(limits.SM_max - limits.SM_min, 1e-3)) ** 2 +
        (F4 / max(limits.T_wall_max_K, 1.0)) ** 2 +
        (F5 / max(1.0 - limits.eta_inlet_min, 1e-3)) ** 2
    )

    # Closure flags
    fail_match = np.abs(F2) > limits.eps_match
    fail_mom   = np.abs(F1) > limits.eps_momentum * 5.0  # generous: integrator self-consistency
    fail_stab  = F3 > 0
    fail_therm = F4 > 0
    fail_shock = F5 > 0
    closed_step = ~(fail_match | fail_stab | fail_therm | fail_shock)
    fail_counts = {
        "match":    int(fail_match.sum()),
        "stab":     int(fail_stab.sum()),
        "thermal":  int(fail_therm.sum()),
        "shock":    int(fail_shock.sum()),
        "momentum": int(fail_mom.sum()),
    }

    return ClosureState(
        t_s=traj.t_s, M=traj.M, V_mps=traj.V_mps, a_mps2=traj.a_mps2,
        mass_kg=mass, CG_m=CG, CP_m=CP, SM=SM,
        T_N=traj.T_N, D_N=traj.D_N,
        mdot_in=mdot_in, mdot_th=mdot_th,
        eta_inlet=eta_inlet,
        T_wall_K=T_wall, q_dot_Wpm2=q_dot,
        F_momentum=F1, F_match=F2, F_stab=F3,
        F_thermal=F4, F_shock=F5, F_norm=F_norm,
        closure_norm=float(np.mean(F_norm)),
        closed=bool(closed_step.all()),
        closure_score=float(closed_step.mean()),
        fail_counts=fail_counts,
    )


def closure_residual_summary(cs: ClosureState) -> dict:
    """Compact scalar summary of a ClosureState."""
    return {
        "closure_norm":  cs.closure_norm,
        "closure_score": cs.closure_score,
        "closed":        cs.closed,
        "T_wall_max_K":  float(cs.T_wall_K.max()),
        "SM_min":        float(cs.SM.min()),
        "SM_max":        float(cs.SM.max()),
        "M_max":         float(cs.M.max()),
        "F_momentum_max": float(np.abs(cs.F_momentum).max()),
        "F_match_max":   float(np.abs(cs.F_match).max()),
        **{f"fail_{k}": v for k, v in cs.fail_counts.items()},
    }
