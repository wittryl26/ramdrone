"""1-D acceleration / trajectory integrator (full-physics version).

State: V (m/s), x (m), m_fuel_burned (kg).
Per-step:

    M       = V / a
    eng     = engine_state(M, atm, p)        # full thermo (recovery, choke, ΔP, etc.)
    aero    = aerodynamics_model(M, atm, p,  # includes base + spillage drag
                                 spillage_frac=eng.spillage_frac)
    a       = (T − D) / mass
    V_{n+1} = V_n + a · dt
    x_{n+1} = x_n + V_n · dt
    m_fuel += ṁ_fuel · dt
"""
from dataclasses import dataclass

import numpy as np

from .aerodynamics import aerodynamics_model
from .atmosphere import atmosphere_model
from .engine import engine_state
from .params import Params


@dataclass
class Trajectory:
    t_s: np.ndarray
    x_m: np.ndarray
    V_mps: np.ndarray
    M: np.ndarray
    a_mps2: np.ndarray
    T_N: np.ndarray
    D_N: np.ndarray
    D_friction_N: np.ndarray
    D_wave_N: np.ndarray
    D_transonic_N: np.ndarray
    D_base_N: np.ndarray
    D_spillage_N: np.ndarray
    mdot_air_kgps: np.ndarray
    mdot_fuel_kgps: np.ndarray
    fuel_burned_kg: np.ndarray
    eta_overall: np.ndarray
    T0_out_K: np.ndarray
    P0_out_Pa: np.ndarray
    choked: np.ndarray
    T_limited: np.ndarray
    spillage_frac: np.ndarray
    mode: np.ndarray


def accelerate(
    p: Params,
    V0_mps: float = 0.0,
    t_end_s: float = 60.0,
    dt_s: float = 0.05,
    mass_const: bool = True,
) -> Trajectory:
    atm = atmosphere_model(p.mission.cruise_alt_m, p)

    n = int(np.ceil(t_end_s / dt_s)) + 1
    t  = np.linspace(0.0, (n - 1) * dt_s, n)
    V  = np.zeros(n); x = np.zeros(n); M = np.zeros(n)
    a  = np.zeros(n); T = np.zeros(n); D = np.zeros(n)
    Df = np.zeros(n); Dw = np.zeros(n); Dt = np.zeros(n)
    Db = np.zeros(n); Ds = np.zeros(n)
    mair = np.zeros(n); mf = np.zeros(n); fuel = np.zeros(n); eta = np.zeros(n)
    T0o = np.zeros(n); P0o = np.zeros(n)
    choked = np.zeros(n, dtype=bool); tlim = np.zeros(n, dtype=bool)
    spill = np.zeros(n); mode = np.zeros(n, dtype=int)

    V[0] = V0_mps
    mass = p.mission.mass_kg

    for i in range(n):
        Vi = V[i]
        Mi = Vi / atm.a_mps
        M[i] = Mi

        eng = engine_state([Mi], atm, p)
        aer = aerodynamics_model([Mi], atm, p, spillage_frac=eng.spillage_frac)
        Ti  = float(eng.T_N[0])
        Di  = float(aer.D_N[0])
        ai  = (Ti - Di) / mass

        T[i] = Ti; D[i] = Di; a[i] = ai
        Df[i] = float(aer.D_friction_N[0]); Dw[i] = float(aer.D_wave_N[0])
        Dt[i] = float(aer.D_transonic_N[0]); Db[i] = float(aer.D_base_N[0])
        Ds[i] = float(aer.D_spillage_N[0])
        mair[i] = float(eng.mdot_engine_kgps[0])
        mf[i]   = float(eng.mdot_fuel_kgps[0])
        eta[i]  = float(eng.eta_overall[0])
        T0o[i]  = float(eng.T0_out_K[0]); P0o[i] = float(eng.P0_out_Pa[0])
        choked[i] = bool(eng.choked[0]); tlim[i] = bool(eng.T_limited[0])
        spill[i] = float(eng.spillage_frac[0]); mode[i] = int(eng.mode[0])

        if i + 1 < n:
            V[i + 1]    = Vi + ai * dt_s
            x[i + 1]    = x[i] + Vi * dt_s
            fuel[i + 1] = fuel[i] + mf[i] * dt_s
            if not mass_const:
                mass = max(p.mission.mass_kg - fuel[i + 1], 0.5 * p.mission.mass_kg)

    return Trajectory(
        t_s=t, x_m=x, V_mps=V, M=M, a_mps2=a,
        T_N=T, D_N=D,
        D_friction_N=Df, D_wave_N=Dw, D_transonic_N=Dt, D_base_N=Db, D_spillage_N=Ds,
        mdot_air_kgps=mair, mdot_fuel_kgps=mf, fuel_burned_kg=fuel,
        eta_overall=eta, T0_out_K=T0o, P0_out_Pa=P0o,
        choked=choked, T_limited=tlim, spillage_frac=spill, mode=mode,
    )
