"""Tier 22 — End-to-end closure audits (power / mass-flow / drag realism).

Three independent balances that catch optimistic modelling:

  5.1 Power closure
        P_chem_released ≈ Q_wall + ΔKE_jet + ΔH_thermal_exhaust
        and       T·V_∞ ≈ D·V_∞   (steady cruise)

  5.2 Mass-flow closure
        ṁ_engine    vs    ρ_∞·V_∞·A_inlet_max·φ(M)
        ṁ_a + ṁ_f   →     ṁ_e (mass conservation)

  5.3 Drag realism audit
        Full breakdown (friction + wave + transonic + base + spillage)
        plus T/D margin and Cd_wave reality check vs slender-body
        bound  4/(L/D)².
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Sequence
import numpy as np

from .params import Params
from .atmosphere import atmosphere_model
from .aerodynamics import aerodynamics_model
from .capture import phi_capture
from .vehicle import VehicleSystem, VehicleSnapshot


# ---------------------------------------------------------------------------
@dataclass
class PowerBalance:
    M_inf: float
    V_inf_mps: float
    P_chem_in_W: float           # ṁ_f · LHV  (raw chemical)
    P_chem_released_W: float     # · η_comb
    Q_wall_W: float              # 3-zone heat budget Q_struct
    dKE_jet_W: float             # ½(ṁ_e V_e² − ṁ_a V_∞²)
    dH_thermal_exh_W: float      # ṁ_e cp (T_e − T_∞)
    P_thrust_useful_W: float     # T · V_∞
    P_drag_W: float              # D_total · V_∞
    P_acceleration_W: float      # m·V·dV/dt — 0 at steady cruise
    residual_W: float
    closure_pct: float           # |residual| / P_chem_released
    eta_overall: float           # P_thrust / P_chem_in
    eta_thermal_cycle: float     # (dKE_jet + Q_wall) / P_chem_released
    eta_propulsive: float        # P_thrust / dKE_jet
    cruise_TminusD_N: float


@dataclass
class MassFlowClosure:
    M_inf: float
    rho_inf_kgpm3: float
    V_inf_mps: float
    A_inlet_max_m2: float
    phi_M: float
    mdot_capture_ideal_kgps: float
    mdot_air_engine_kgps: float
    mdot_fuel_kgps: float
    mdot_exit_kgps: float
    mdot_residual_kgps: float
    capture_consistency_pct: float
    spillage_implied: float
    spillage_modelled: float


@dataclass
class DragAudit:
    M_inf: float
    q_Pa: float
    A_ref_m2: float
    Cd_friction: float
    Cd_wave: float
    Cd_transonic: float
    Cd_base: float
    Cd_spillage: float
    Cd_total: float
    Cd_wave_slender_bound: float     # 4/(L/D)²
    D_friction_N: float
    D_wave_N: float
    D_transonic_N: float
    D_base_N: float
    D_spillage_N: float
    D_total_N: float
    F_thrust_N: float
    TminusD_N: float
    TtoD_ratio: float
    realism_flags: tuple[str, ...]


@dataclass
class ClosureReport:
    M_inf: float
    power: PowerBalance
    mass:  MassFlowClosure
    drag:  DragAudit
    overall_pass: bool
    fail_reasons: tuple[str, ...]


# ---------------------------------------------------------------------------
def _spillage_frac(snap: VehicleSnapshot, vs: VehicleSystem | None = None) -> float:
    """Spillage = 1 − (engine ṁ_air) / (cowl-captured ṁ_air).

    Uses the inlet-physics estimate ρ_∞·V_∞·A_in·φ(M) when ``vs`` is given;
    otherwise falls back to ``seg.capture_frac`` (which is in fact engine
    throat divided by A_inlet_max, not the true cowl/φ ratio — using it
    alone systematically *underestimates* spillage and was the bug the
    Tier-22 audit caught).
    """
    seg = snap.propulsion.seg
    if vs is None:
        return float(max(1.0 - seg.capture_frac, 0.0))
    atm = atmosphere_model(vs.p.mission.cruise_alt_m, vs.p)
    M = float(snap.M_inf)
    V = M * atm.a_mps
    rho = atm.rho_kgpm3
    A_in = float(snap.geometry.A_capture_m2)
    phi = float(phi_capture(M, vs.capture_model))
    mdot_cap = rho * V * A_in * phi
    return float(max(1.0 - seg.mdot_air_kgps / max(mdot_cap, 1e-9), 0.0))


def power_balance(snap: VehicleSnapshot, vs: VehicleSystem,
                  *, dV_dt_mps2: float = 0.0) -> PowerBalance:
    p = vs.p
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    M = float(snap.M_inf)
    V_inf = M * atm.a_mps
    rho_inf = atm.rho_kgpm3
    cp = p.const.cp_J_per_kgK

    seg = snap.propulsion.seg
    mdot_a = float(seg.mdot_air_kgps)
    mdot_f = float(seg.mdot_fuel_kgps)
    mdot_e = mdot_a + mdot_f
    V_e    = float(seg.V_exit_mps)
    T_e    = float(seg.T_exit_K)
    T_inf  = atm.T_inf_K
    F      = float(snap.propulsion.F_thrust_N)

    sp = _spillage_frac(snap, vs)
    aer = aerodynamics_model(np.array([M]), atm, p, spillage_frac=np.array([sp]))
    D_total = float(aer.D_N[0])

    LHV = p.prop.LHV_J_per_kg
    eta_c = p.prop.eta_comb
    P_chem_in       = mdot_f * LHV
    P_chem_released = P_chem_in * eta_c
    Q_wall          = float(snap.thermal.budget.Q_struct_W)
    dKE_jet         = 0.5 * (mdot_e * V_e**2 - mdot_a * V_inf**2)
    dH_th_exh       = mdot_e * cp * (T_e - T_inf)
    P_thrust_use    = F * V_inf
    P_drag          = D_total * V_inf
    P_accel         = p.mission.mass_kg * V_inf * dV_dt_mps2

    residual = P_chem_released - (Q_wall + dKE_jet + dH_th_exh)
    closure_pct = abs(residual) / max(abs(P_chem_released), 1.0)

    eta_overall = P_thrust_use / max(P_chem_in, 1.0)
    eta_th_c    = (dKE_jet + Q_wall) / max(P_chem_released, 1.0)
    eta_prop    = P_thrust_use / max(dKE_jet, 1.0)

    return PowerBalance(
        M_inf=M, V_inf_mps=V_inf,
        P_chem_in_W=P_chem_in, P_chem_released_W=P_chem_released,
        Q_wall_W=Q_wall, dKE_jet_W=dKE_jet, dH_thermal_exh_W=dH_th_exh,
        P_thrust_useful_W=P_thrust_use, P_drag_W=P_drag,
        P_acceleration_W=P_accel,
        residual_W=residual, closure_pct=closure_pct,
        eta_overall=eta_overall, eta_thermal_cycle=eta_th_c,
        eta_propulsive=eta_prop, cruise_TminusD_N=F - D_total,
    )


def mass_flow_closure(snap: VehicleSnapshot, vs: VehicleSystem) -> MassFlowClosure:
    p = vs.p
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    M = float(snap.M_inf)
    V = M * atm.a_mps
    rho = atm.rho_kgpm3
    A_in = float(snap.geometry.A_capture_m2)
    phi = float(phi_capture(M, vs.capture_model))
    mdot_cap = rho * V * A_in * phi

    seg = snap.propulsion.seg
    mdot_a = float(seg.mdot_air_kgps)
    mdot_f = float(seg.mdot_fuel_kgps)
    mdot_e = mdot_a + mdot_f

    resid = mdot_cap - mdot_a
    pct = abs(resid) / max(mdot_cap, 1e-9)
    sp_imp = max(1.0 - mdot_a / max(mdot_cap, 1e-9), 0.0)
    sp_mod = max(1.0 - float(seg.capture_frac), 0.0)

    return MassFlowClosure(
        M_inf=M, rho_inf_kgpm3=rho, V_inf_mps=V,
        A_inlet_max_m2=A_in, phi_M=phi,
        mdot_capture_ideal_kgps=mdot_cap,
        mdot_air_engine_kgps=mdot_a,
        mdot_fuel_kgps=mdot_f, mdot_exit_kgps=mdot_e,
        mdot_residual_kgps=resid, capture_consistency_pct=pct,
        spillage_implied=sp_imp, spillage_modelled=sp_mod,
    )


def drag_audit(snap: VehicleSnapshot, vs: VehicleSystem) -> DragAudit:
    p = vs.p
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    M = float(snap.M_inf)
    sp = _spillage_frac(snap, vs)
    aer = aerodynamics_model(np.array([M]), atm, p, spillage_frac=np.array([sp]))

    LD = aer.LD_ratio
    Cd_wave_bound = 4.0 / max(LD, 1e-6) ** 2
    F = float(snap.propulsion.F_thrust_N)
    D = float(aer.D_N[0])
    flags = []
    if M > 1.2 and aer.Cd_wave[0] < 0.5 * Cd_wave_bound:
        flags.append("wave_underestimated_vs_slender_bound")
    if aer.Cd_spillage[0] == 0.0 and sp > 0.05:
        flags.append("spillage_not_propagated_to_aero")
    if F > 0 and (F - D) / max(F, 1.0) > 0.85:
        flags.append("thrust_margin_unrealistically_high")
    if (aer.Cd_base[0] == 0.0 and
            float(snap.propulsion.P_exit_Pa) < 0.5 * atm.p_inf_Pa):
        flags.append("base_drag_missed_overexpanded_nozzle")

    return DragAudit(
        M_inf=M, q_Pa=float(aer.q_Pa[0]), A_ref_m2=float(aer.A_ref_m2),
        Cd_friction=float(aer.Cd_friction[0]),
        Cd_wave=float(aer.Cd_wave[0]),
        Cd_transonic=float(aer.Cd_transonic[0]),
        Cd_base=float(aer.Cd_base[0]),
        Cd_spillage=float(aer.Cd_spillage[0]),
        Cd_total=float(aer.Cd_total[0]),
        Cd_wave_slender_bound=Cd_wave_bound,
        D_friction_N=float(aer.D_friction_N[0]),
        D_wave_N=float(aer.D_wave_N[0]),
        D_transonic_N=float(aer.D_transonic_N[0]),
        D_base_N=float(aer.D_base_N[0]),
        D_spillage_N=float(aer.D_spillage_N[0]),
        D_total_N=D, F_thrust_N=F,
        TminusD_N=F - D, TtoD_ratio=F / max(D, 1e-6),
        realism_flags=tuple(flags),
    )


def closure_report(snap: VehicleSnapshot, vs: VehicleSystem,
                   *, closure_tol_pct: float = 0.05) -> ClosureReport:
    pb = power_balance(snap, vs)
    mb = mass_flow_closure(snap, vs)
    dg = drag_audit(snap, vs)
    fails = []
    if pb.closure_pct > closure_tol_pct:
        fails.append(f"power_residual_{pb.closure_pct*100:.1f}%")
    if mb.capture_consistency_pct > closure_tol_pct:
        fails.append(f"mass_residual_{mb.capture_consistency_pct*100:.1f}%")
    fails += list(dg.realism_flags)
    return ClosureReport(M_inf=float(snap.M_inf),
                         power=pb, mass=mb, drag=dg,
                         overall_pass=(len(fails) == 0),
                         fail_reasons=tuple(fails))


def closure_sweep(vs: VehicleSystem, M_grid: Sequence[float]) -> list[ClosureReport]:
    return [closure_report(vs.evaluate(float(M)), vs) for M in M_grid]
