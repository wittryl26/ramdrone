"""Vehicle feasibility envelope.

For a Mach grid, compute Φ(M) = T(M) − D(M) and label each Mach by
operating regime. Also extract the four critical Mach numbers:

    M_boost_end     last Mach where boost thrust still beats drag
    M_transonic_min Mach of minimum Φ within the transonic window [0.8, 1.2]
    M_ramjet_onset  first Mach where ṁ_in ≥ ṁ_max (engine no longer spillage-limited)
                    — i.e. the inlet/throat is "matched"; below this, engine is
                    ingesting less than the inlet captures
    M_max           highest Mach where Φ ≥ 0 above the transonic barrier
"""
from dataclasses import dataclass

import numpy as np

from .aerodynamics import aerodynamics_model
from .atmosphere import Atmosphere, atmosphere_model
from .engine import engine_state
from .params import Params


# Regime codes (kept human-readable).
REGIMES = [
    "impossible",          # 0  — Φ < 0 everywhere on a window we care about
    "boost_only",          # 1  — boost mode, Φ > 0
    "transitional",        # 2  — transonic window, |Φ| small or Φ < 0
    "ramjet_sustained",    # 3  — ramjet mode, Φ > 0, no choke/thermal flag
    "choked",              # 4  — engine throat is choking flow (ṁ_max < ṁ_in)
    "thermal_limit",       # 5  — combustor capped at T_max
    "decelerating",        # 6  — ramjet mode, Φ < 0 outside transonic
]


@dataclass
class Envelope:
    M: np.ndarray
    T_N: np.ndarray
    D_N: np.ndarray
    Phi_N: np.ndarray
    regime: np.ndarray            # int code per Mach
    choked: np.ndarray
    T_limited: np.ndarray
    spillage_frac: np.ndarray
    # Critical Mach numbers (NaN if not found)
    M_boost_end: float
    M_transonic_min: float
    Phi_transonic_min: float
    M_ramjet_onset: float
    M_max: float


def _zero_crossing(M: np.ndarray, y: np.ndarray, lo: float, hi: float,
                   rising: bool) -> float:
    """Linear-interpolated zero crossing of y in [lo, hi].

    rising=True  → look for y crossing 0 going negative→positive
    rising=False → look for y crossing 0 going positive→negative
    """
    mask = (M >= lo) & (M <= hi)
    if mask.sum() < 2:
        return float("nan")
    Mw = M[mask]; yw = y[mask]
    s = np.sign(yw)
    for i in range(len(Mw) - 1):
        if rising and s[i] <= 0 and s[i + 1] > 0:
            return float(Mw[i] - yw[i] * (Mw[i + 1] - Mw[i]) / (yw[i + 1] - yw[i]))
        if (not rising) and s[i] >= 0 and s[i + 1] < 0:
            return float(Mw[i] - yw[i] * (Mw[i + 1] - Mw[i]) / (yw[i + 1] - yw[i]))
    return float("nan")


def feasibility_envelope(p: Params, M_grid=None,
                         transonic_window=(0.8, 1.2)) -> Envelope:
    if M_grid is None:
        M_grid = np.linspace(0.05, 3.0, 600)
    M_grid = np.asarray(M_grid, dtype=float)

    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    eng = engine_state(M_grid, atm, p)
    aer = aerodynamics_model(M_grid, atm, p, spillage_frac=eng.spillage_frac)

    T   = eng.T_N
    D   = aer.D_N
    Phi = T - D

    # --- regime classification ---------------------------------------
    regime = np.full_like(M_grid, REGIMES.index("decelerating"), dtype=int)

    boost = eng.mode == 0
    ramjet = ~boost
    in_trans = (M_grid >= transonic_window[0]) & (M_grid <= transonic_window[1])

    # boost regime
    regime[boost & (Phi > 0)] = REGIMES.index("boost_only")
    regime[boost & (Phi <= 0)] = REGIMES.index("impossible")

    # ramjet regimes
    regime[ramjet & (Phi > 0)] = REGIMES.index("ramjet_sustained")
    regime[ramjet & (Phi <= 0) & in_trans] = REGIMES.index("transitional")
    regime[ramjet & (Phi <= 0) & ~in_trans] = REGIMES.index("decelerating")

    # overlay flags (these win over the green/red labels)
    regime[ramjet & eng.choked & (Phi <= 0)] = REGIMES.index("choked")
    regime[ramjet & eng.T_limited] = REGIMES.index("thermal_limit")

    # --- critical Machs ---------------------------------------------
    # 1. M_boost_end: last boost Mach where Phi > 0
    boost_pos = boost & (Phi > 0)
    M_boost_end = float(M_grid[boost_pos].max()) if boost_pos.any() else float("nan")

    # 2. transonic minimum of Phi
    if in_trans.any():
        i = np.argmin(Phi[in_trans])
        M_trans = float(M_grid[in_trans][i])
        Phi_trans = float(Phi[in_trans][i])
    else:
        M_trans, Phi_trans = float("nan"), float("nan")

    # 3. M_ramjet_onset: first Mach above M_takeover where ṁ_in <= ṁ_max
    matched = ramjet & (eng.mdot_max_kgps >= eng.mdot_in_kgps)
    M_ramjet_onset = float(M_grid[matched].min()) if matched.any() else float("nan")

    # 4. M_max: highest Mach where Phi >= 0 (search the upper half)
    if (Phi > 0).any():
        # walk from the right end, take the largest M where Phi crosses to negative going up
        idx_pos = np.where(Phi >= 0)[0]
        last_pos = idx_pos[-1]
        if last_pos == len(M_grid) - 1:
            # still positive at the top of the grid → unbounded by this sweep
            M_max = float(M_grid[-1])
        else:
            # interpolate the crossing between last_pos and last_pos+1
            M0, M1 = M_grid[last_pos], M_grid[last_pos + 1]
            y0, y1 = Phi[last_pos], Phi[last_pos + 1]
            M_max = float(M0 - y0 * (M1 - M0) / (y1 - y0))
    else:
        M_max = float("nan")

    return Envelope(
        M=M_grid, T_N=T, D_N=D, Phi_N=Phi, regime=regime,
        choked=eng.choked, T_limited=eng.T_limited, spillage_frac=eng.spillage_frac,
        M_boost_end=M_boost_end,
        M_transonic_min=M_trans, Phi_transonic_min=Phi_trans,
        M_ramjet_onset=M_ramjet_onset,
        M_max=M_max,
    )
