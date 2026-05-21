"""Aerodynamics: drag breakdown vs. Mach.

All drag-component formulas come from `Ram-drone - Registry.csv`:

    LD            = L_total / D_max
    Cd_wave       = 4 / LD^2
    ΔCd_max       = 0.25 / LD
    σ             = k · sqrt(LD) · S            (k = 0.14, S from geometry)
    Cd_transonic  = ΔCd_max · exp( -((M-1)/σ)^2 )
    Cf            = 0.455 / log10(Re)^2.58
    Cd_friction   = Cf · S_wet / A_ref
    Cd_base       = (P_ambient − P_exit) / q     (optional)
    Cd_total      = Cd_friction + Cd_wave + Cd_transonic
"""
from dataclasses import dataclass

import numpy as np

from .atmosphere import Atmosphere
from .geometry import geometry_model
from .params import Params


@dataclass
class Aero:
    M: np.ndarray
    V_mps: np.ndarray
    rho_kgpm3: np.ndarray
    Re: np.ndarray
    Cf: np.ndarray
    Cd_friction: np.ndarray
    Cd_wave: np.ndarray
    Cd_base: np.ndarray
    Cd_transonic: np.ndarray
    Cd_spillage: np.ndarray
    Cd_total: np.ndarray
    LD_ratio: float
    sigma: float
    dCd_max: float
    smoothness_S: float
    q_Pa: np.ndarray
    A_ref_m2: float
    D_friction_N: np.ndarray
    D_wave_N: np.ndarray
    D_transonic_N: np.ndarray
    D_base_N: np.ndarray
    D_spillage_N: np.ndarray
    D_N: np.ndarray


def aerodynamics_model(M, atm: Atmosphere, p: Params, spillage_frac=None) -> Aero:
    """Drag breakdown vs. Mach.

    Parameters
    ----------
    spillage_frac : array-like, optional
        Per-Mach mass-flow mismatch fraction (1 − ṁ_engine/ṁ_in) from the
        engine model. If provided, adds a spillage-drag term
        C_D,spill = k · spillage_frac.
    """
    M = np.atleast_1d(np.asarray(M, dtype=float))
    V = M * atm.a_mps
    rho = atm.rho_kgpm3
    mu = atm.mu_kgpms
    L = p.geom.L_total_m

    geom  = geometry_model(p)
    A_ref = geom.A_ref_m2
    LD    = geom.LD_ratio
    S     = geom.smoothness_S

    # Reynolds & friction.
    Re = (rho * V * L) / mu
    Cf = 0.455 / (np.log10(np.maximum(Re, 1.0)) ** 2.58)
    Cd_friction = Cf * geom.S_wet_m2 / A_ref

    # Wave drag (slender-body approximation).
    Cd_wave = np.full_like(M, 4.0 / LD ** 2)

    # Transonic bump.
    sigma   = p.aero.transonic_k * np.sqrt(LD) * S
    dCd_max = 0.25 / LD
    Cd_transonic = dCd_max * np.exp(-((M - 1.0) / sigma) ** 2)

    # Base drag (only when nozzle is overexpanded relative to ambient).
    q = 0.5 * rho * V ** 2
    Cp_base = -(p.aero.p_exit_Pa - atm.p_inf_Pa) / np.where(q > 0, q, 1.0)
    Cd_base = np.maximum(Cp_base, 0.0) * (geom.A_base_m2 / A_ref)

    # Spillage drag (mass-flow mismatch). Zero unless engine info supplied.
    if spillage_frac is None:
        Cd_spill = np.zeros_like(M)
    else:
        sp = np.atleast_1d(np.asarray(spillage_frac, dtype=float))
        Cd_spill = p.prop.spillage_k * np.maximum(sp, 0.0)

    Cd_total = Cd_friction + Cd_wave + Cd_transonic + Cd_base + Cd_spill
    qA = q * A_ref
    D_friction = qA * Cd_friction
    D_wave     = qA * Cd_wave
    D_trans    = qA * Cd_transonic
    D_base     = qA * Cd_base
    D_spill    = qA * Cd_spill
    D = qA * Cd_total

    return Aero(
        M=M, V_mps=V, rho_kgpm3=np.full_like(M, rho), Re=Re, Cf=Cf,
        Cd_friction=Cd_friction, Cd_wave=Cd_wave, Cd_base=Cd_base,
        Cd_transonic=Cd_transonic, Cd_spillage=Cd_spill, Cd_total=Cd_total,
        LD_ratio=LD, sigma=sigma, dCd_max=dCd_max, smoothness_S=S,
        q_Pa=q, A_ref_m2=A_ref,
        D_friction_N=D_friction, D_wave_N=D_wave, D_transonic_N=D_trans,
        D_base_N=D_base, D_spillage_N=D_spill, D_N=D,
    )
