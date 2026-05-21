"""Tier 15a — engine internal segmentation: 5-station flowpath physics.

Splits the duct into the four physically meaningful zones

    [ Inlet ] x0 → x1   diffuser
              x1 → x2   diffuser exit / combustor entry
              x2 → x3   combustor (heat addition)
              x3 → x4   nozzle (expansion)

and walks the flow across each station so every per-station thermodynamic
variable (P, T, V, ρ, M, ṁ) is *derived* from the geometry rather than
guessed. Returns a `SegmentState` that the system solver consumes as a
new residual block.
"""
from dataclasses import dataclass

import numpy as np

from .atmosphere import atmosphere_model
from .capture import (CaptureModel, beta_bypass, phi_capture,
                      spillage_drag_N)
from .geometry_basis import STATION_FRACTIONS, BasisGeometry
from .inlets import design_optimum_ramps
from .params import Params


# ---------------------------------------------------------------------------
# Tunable constants
# ---------------------------------------------------------------------------
@dataclass
class CombustorLimits:
    """Combustor sizing & feasibility limits."""
    M_comb_min:    float = 0.30      # tightened design window
    M_comb_max:    float = 0.40
    tau_burn_s:    float = 1.0e-3    # required residence (paired w/ M_comb 0.3-0.4)
    f_stoich:      float = 0.0680    # stoichiometric kerosene/air
    f_cap:         float = 0.028     # Tier 21: tightened from 0.040
    eta_mix_floor: float = 0.70      # min mixing efficiency (else f cap drops)
    eta_inlet_min: float = 0.85      # required minimum inlet recovery
    T_max_K:       float = 2200.0    # combustor wall material limit
    dP_min:        float = 0.02      # minimum frictional/heat-addition loss
    dP_max:        float = 0.10      # max acceptable stagnation-pressure loss
    # Tier 25: explicit nozzle total-pressure recovery and wall heat
    # extraction. `chi_wall_T0` is the fraction of the released combustion
    # enthalpy that is *removed from the gas* before the nozzle stagnation
    # state is set (consistent with χ_struct in `thermal_zones.py`).
    sigma_noz:     float = 0.94      # P0_4 = σ_noz · P0_3 (typ. 0.92–0.97)
    chi_wall_T0:   float = 0.30      # fraction of dh removed by walls (≈χ_struct)


# ---------------------------------------------------------------------------
# Segment / station definitions
# ---------------------------------------------------------------------------
# Normalised axial layout (CAD spine):
#   0.00–0.10  nose / forebody
#   0.10–0.30  inlet + diffuser   →  station 0 = 0.10,  station 1 = 0.30
#   0.30–0.60  combustor          →  station 2 = 0.30,  station 3 = 0.60
#   0.60–0.85  nozzle             →  station 4 = 0.85
#   0.85–1.00  tail / structure
SEGMENT_FRACTIONS = {
    "nose":      (0.00, 0.10),
    "diffuser":  (0.10, 0.30),
    "combustor": (0.30, 0.60),
    "nozzle":    (0.60, 0.85),
    "tail":      (0.85, 1.00),
}
STATION_X_FRAC = (0.10, 0.30, 0.30, 0.60, 0.85)   # x0..x4
STATION_LABELS = ("x0_capture", "x1_diff_exit", "x2_comb_entry",
                  "x3_comb_exit", "x4_nozzle_exit")


@dataclass
class SegmentState:
    """Per-station thermodynamic + geometric snapshot."""
    M_inf:        float
    # Areas at each station
    A:            np.ndarray             # (5,)  m²
    R:            np.ndarray             # (5,)  m
    # Per-station static state
    M_st:         np.ndarray             # Mach at each station
    T_st_K:       np.ndarray             # static temperature
    P_st_Pa:      np.ndarray             # static pressure
    V_st_mps:     np.ndarray             # axial velocity
    rho_st_kgpm3: np.ndarray
    # Per-station stagnation state
    T0_st_K:      np.ndarray
    P0_st_Pa:     np.ndarray
    # Mass flow
    mdot_air_kgps:  float
    mdot_fuel_kgps: float
    f:              float                 # fuel-air ratio actually used
    eta_mix:        float                 # mixing efficiency [0,1]
    # Combustor diagnostics
    L_comb_m:       float
    tau_res_s:      float                 # residence time (combustor)
    dP_comb:        float                 # actual fractional stagnation-P loss
    eta_inlet:      float                 # inlet pressure recovery
    capture_frac:   float                 # A_capture / A_inlet at this M
    D_spillage_N:   float                 # spillage drag at this Mach
    # Nozzle / thrust
    V_exit_mps:     float
    T_exit_K:       float
    P_exit_Pa:      float
    F_thrust_N:     float                 # ṁ(V_e − V_∞) + (P_e − P_∞)A_e
    # Residual block (Tier-15 contribution to R(X))
    R_segments:     np.ndarray
    R_segments_names: tuple
    feasible:       bool
    fail_reasons:   tuple


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _M_from_AR(AR: float, gamma: float = 1.4, branch: str = "sub") -> float:
    """Solve A/A* = f(M) for Mach. Bisection on the appropriate branch."""
    AR = max(AR, 1.0 + 1e-9)

    def f(M):
        return ((1 / M) * ((2 / (gamma + 1)) *
                (1 + 0.5 * (gamma - 1) * M * M)) **
                ((gamma + 1) / (2 * (gamma - 1)))) - AR

    if branch == "sub":
        lo, hi = 1e-3, 1.0 - 1e-6
    else:
        lo, hi = 1.0 + 1e-6, 6.0
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        return 0.05 if branch == "sub" else 3.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if flo * fm < 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def _isentropic_T0_T(M: float, gamma: float = 1.4) -> float:
    return 1.0 + 0.5 * (gamma - 1.0) * M * M


def _isentropic_P0_P(M: float, gamma: float = 1.4) -> float:
    return _isentropic_T0_T(M, gamma) ** (gamma / (gamma - 1.0))


# ---------------------------------------------------------------------------
# Main per-Mach segment solve
# ---------------------------------------------------------------------------
def segment_state(
    bg: BasisGeometry,
    p: Params,
    M_inf: float,
    n_ramps: int = 2,
    f_request: float = 0.030,
    limits: CombustorLimits | None = None,
    capture: CaptureModel | None = None,
    A_throat_override: float | None = None,
    mdot_air_override: float | None = None,
    spill_drag_override_N: float | None = None,
) -> SegmentState:
    """Walk flow through stations 0…4 for one free-stream Mach."""
    if limits is None:
        limits = CombustorLimits()
    gamma = p.const.gamma
    R_gas = p.const.R_J_per_kgK
    cp = p.const.cp_J_per_kgK

    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    T_inf = atm.T_inf_K
    P_inf = atm.p_inf_Pa
    a_inf = float(np.sqrt(gamma * R_gas * T_inf))

    # ---- Station areas (sample BasisGeometry at fractional x positions) ---
    L = bg.L_total_m
    x_st = np.array(STATION_X_FRAC) * L
    R_st = bg.R(x_st)
    A_st = np.pi * R_st ** 2

    # ---- Station 0 — free-stream capture ---------------------------------
    M0 = float(M_inf)
    T0_total = T_inf * _isentropic_T0_T(M0)
    P0_total = P_inf * _isentropic_P0_P(M0)
    V0 = M0 * a_inf

    # Inlet recovery (mixed-comp) gives total-pressure loss across shocks
    if M0 > 1.0:
        eta_inlet = float(design_optimum_ramps(M0, n_ramps=n_ramps).eta_total)
    else:
        eta_inlet = 1.0

    # ---- Station 1 — diffuser exit ---------------------------------------
    # Total temperature conserved (adiabatic), total pressure × η_inlet.
    T0_1 = T0_total
    P0_1 = P0_total * eta_inlet
    # Geometry-driven Mach via A/A* (subsonic branch downstream of throat).
    A_throat_geom = float(np.pi * bg.radii_m[3] ** 2)
    A_throat = float(A_throat_override) if A_throat_override is not None else max(A_throat_geom, 1e-6)
    A_throat = max(A_throat, 1e-6)
    AR_1 = max(A_st[1] / A_throat, 1.001)
    M1 = _M_from_AR(AR_1, gamma, branch="sub")
    T1 = T0_1 / _isentropic_T0_T(M1)
    P1 = P0_1 / _isentropic_P0_P(M1)
    a1 = float(np.sqrt(gamma * R_gas * T1))
    V1 = M1 * a1
    rho1 = P1 / (R_gas * T1)

    # ---- Station 2 — combustor entry (≈ A2 just downstream of diffuser) --
    # Geometry-driven (A2 chosen by basis at 0.30·L)
    AR_2 = max(A_st[2] / A_throat, 1.001)
    M2 = _M_from_AR(AR_2, gamma, branch="sub")
    T0_2 = T0_1
    P0_2 = P0_1
    T2 = T0_2 / _isentropic_T0_T(M2)
    P2 = P0_2 / _isentropic_P0_P(M2)
    rho2 = P2 / (R_gas * T2)
    a2 = float(np.sqrt(gamma * R_gas * T2))
    V2 = M2 * a2

    # ---- Mass flow at the inlet capture ----------------------------------
    # Geometric cowl-lip area is A_st[0] (= A_inlet_max). The passive
    # bypass channel removes a fraction β(x_inlet)=β₀ for the core path,
    # and the Mach-dependent capture φ(M) scales how much of that core
    # area actually swallows freestream air. Inlet recovery η_inlet
    # multiplies once (loss of total pressure → loss of stream-tube area).
    rho_inf = P_inf / (R_gas * T_inf)
    cap_model = capture if capture is not None else CaptureModel()
    A_inlet_max = float(A_st[0])
    # Inlet station per Tier-20 spec: x_inlet = x_inlet_frac · L_total
    x_inlet = float(cap_model.x_inlet_frac * L)
    beta_in = float(beta_bypass(x_inlet, x_inlet, L, cap_model))
    A_core_in = A_inlet_max * (1.0 - beta_in)
    cap_frac = float(phi_capture(M0, cap_model))
    A_capture_eff = A_core_in * cap_frac * eta_inlet
    mdot_air = rho_inf * V0 * A_capture_eff
    if mdot_air_override is not None:
        # Cowl-scheduled engine ingestion (choked-throat capacity)
        mdot_air = float(mdot_air_override)
    mdot_air = max(mdot_air, 1e-3)
    # Spillage drag from un-captured stream-tube (A_inlet_max scale).
    if spill_drag_override_N is not None:
        D_spill = float(spill_drag_override_N)
    else:
        D_spill = spillage_drag_N(M0, A_inlet_max, rho_inf, V0, cap_model)

    # ---- Mixing efficiency & fuel cap ------------------------------------
    L_comb = (SEGMENT_FRACTIONS["combustor"][1]
              - SEGMENT_FRACTIONS["combustor"][0]) * L
    # eta_mix grows with combustor length; saturates by 1.0 at L_comb≥0.7m.
    eta_mix = float(np.clip(0.55 + 0.65 * L_comb, limits.eta_mix_floor, 1.0))
    f_max = min(limits.f_stoich * eta_mix, limits.f_cap)
    f = float(np.clip(f_request, 1e-4, f_max))
    mdot_fuel = f * mdot_air

    # ---- Station 3 — combustor exit (Rayleigh-style heat addition) ------
    dh = f * p.prop.LHV_J_per_kg * p.prop.eta_comb
    # Tier 25: a fraction χ_wall of the released enthalpy is conducted to
    # the structure (matches χ_struct in thermal_zones), so the *gas*
    # only retains (1 − χ_wall)·dh.
    dh_gas = (1.0 - limits.chi_wall_T0) * dh
    T3 = T2 + dh_gas / cp
    # Pressure loss model: friction floor + heat-addition penalty (linear in θ=T3/T2)
    theta = T3 / max(T2, 1e-3)
    dP_comb = float(np.clip(limits.dP_min + 0.04 * (theta - 1.0), 0.0, 0.20))
    P0_3 = P0_2 * (1.0 - dP_comb)
    T0_3 = T0_2 + dh_gas / cp             # stagnation temperature rises (post-Q_wall)
    # Geometry choice for A3: take basis A at fractional 0.60·L
    AR_3 = max(A_st[3] / A_throat, 1.001)
    # After combustion, Mach is set by A/A*-with-heat ≈ subsonic branch on
    # the *new* T0 — but most ramjet combustors keep M≈M2 in the constant-A
    # approximation. Use the geometry-driven solution to stay general.
    M3 = _M_from_AR(AR_3, gamma, branch="sub")
    T3_static = T0_3 / _isentropic_T0_T(M3)
    P3 = P0_3 / _isentropic_P0_P(M3)
    rho3 = P3 / (R_gas * T3_static)
    a3 = float(np.sqrt(gamma * R_gas * T3_static))
    V3 = M3 * a3
    tau_res = L_comb / max(V3, 1.0)

    # ---- Station 4 — nozzle exit -----------------------------------------
    # Choked throat → exit chosen by area ratio; supersonic branch downstream.
    # Tier 25: nozzle total-pressure recovery σ_noz applied to P0 only
    # (T0 conserved across an adiabatic nozzle).
    P0_4 = P0_3 * limits.sigma_noz
    AR_4 = max(A_st[4] / A_throat, 1.001)
    M4 = _M_from_AR(AR_4, gamma, branch="sup")
    T4 = T0_3 / _isentropic_T0_T(M4)
    P4 = P0_4 / _isentropic_P0_P(M4)
    a4 = float(np.sqrt(gamma * R_gas * T4))
    V4 = M4 * a4
    rho4 = P4 / (R_gas * T4)

    # ---- Thrust (real momentum + pressure form, minus spillage drag) ----
    mdot_total = mdot_air + mdot_fuel
    F_thrust = (mdot_total * (V4 - V0)
                + (P4 - P_inf) * A_st[4]
                - D_spill)

    # ---- Residual block -------------------------------------------------
    fails = []
    R_M_comb_lo = max(limits.M_comb_min - M2, 0.0) / limits.M_comb_min
    R_M_comb_hi = max(M2 - limits.M_comb_max, 0.0) / limits.M_comb_max
    R_tau       = max(limits.tau_burn_s - tau_res, 0.0) / limits.tau_burn_s
    R_T_max     = max(T3 - limits.T_max_K, 0.0) / limits.T_max_K
    R_dP        = max(dP_comb - limits.dP_max, 0.0) / limits.dP_max
    R_f         = max(f_request - f_max, 0.0) / max(f_max, 1e-3)
    R_A_diff    = max(A_st[0] - A_st[1], 0.0) / max(A_st[0], 1e-6)  # diffuser must expand
    R_A_exit    = max(A_throat - A_st[4], 0.0) / max(A_throat, 1e-6)  # nozzle must expand
    # eta_inlet only meaningful in supersonic flight; subsonic = 1.0
    R_eta_in    = max(limits.eta_inlet_min - eta_inlet, 0.0) / limits.eta_inlet_min if M0 > 1.05 else 0.0
    R_segments = np.array([R_M_comb_lo, R_M_comb_hi, R_tau, R_T_max,
                           R_dP, R_f, R_A_diff, R_A_exit, R_eta_in])
    R_segments_names = (
        "M_comb_low", "M_comb_high", "tau_residence", "T3_max",
        "dP_combustor", "f_overrun", "A_diffuser_expand", "A_nozzle_expand",
        "eta_inlet_low",
    )
    if R_M_comb_lo > 0: fails.append("M_comb_low")
    if R_M_comb_hi > 0: fails.append("M_comb_high")
    if R_tau       > 0: fails.append("tau_residence")
    if R_T_max     > 0: fails.append("T3_max")
    if R_dP        > 0: fails.append("dP_combustor")
    if R_f         > 0: fails.append("f_overrun")
    if R_A_diff    > 0: fails.append("A_diffuser_no_expand")
    if R_A_exit    > 0: fails.append("A_nozzle_no_expand")
    if R_eta_in    > 0: fails.append("eta_inlet_low")

    return SegmentState(
        M_inf=M0,
        A=A_st, R=R_st,
        M_st=np.array([M0, M1, M2, M3, M4]),
        T_st_K=np.array([T_inf, T1, T2, T3_static, T4]),
        P_st_Pa=np.array([P_inf, P1, P2, P3, P4]),
        V_st_mps=np.array([V0, V1, V2, V3, V4]),
        rho_st_kgpm3=np.array([rho_inf, rho1, rho2, rho3, rho4]),
        T0_st_K=np.array([T0_total, T0_1, T0_2, T0_3, T0_3]),
        P0_st_Pa=np.array([P0_total, P0_1, P0_2, P0_3, P0_3]),
        mdot_air_kgps=mdot_air,
        mdot_fuel_kgps=mdot_fuel,
        f=f, eta_mix=eta_mix,
        L_comb_m=L_comb, tau_res_s=tau_res, dP_comb=dP_comb,
        eta_inlet=eta_inlet, capture_frac=cap_frac, D_spillage_N=D_spill,
        V_exit_mps=V4, T_exit_K=T4, P_exit_Pa=P4,
        F_thrust_N=F_thrust,
        R_segments=R_segments,
        R_segments_names=R_segments_names,
        feasible=(not fails),
        fail_reasons=tuple(fails),
    )


def segment_sweep(
    bg: BasisGeometry, p: Params, M_grid: np.ndarray,
    n_ramps: int = 2, f_request: float = 0.030,
    limits: CombustorLimits | None = None,
    capture: CaptureModel | None = None,
) -> list:
    """Run `segment_state` for every Mach in `M_grid`."""
    return [segment_state(bg, p, float(M), n_ramps=n_ramps,
                          f_request=f_request, limits=limits,
                          capture=capture)
            for M in M_grid]
