"""Foundational parameters for the ram-drone vehicle.

Mirrors the **Global Constants** and **Length / Diameter Parameters**
sections of `Ram-drone - Registry.csv`. Derived quantities live in
`geometry.py` and `aerodynamics.py`.
"""
from dataclasses import dataclass, field
from typing import Tuple


@dataclass
class Mission:
    # Current baseline from CAD/spec snapshots.
    mass_kg: float = 40.07
    dry_mass_kg: float = 20.6
    fuel_mass_initial_kg: float = 19.47
    cruise_mach: float = 2.3
    cruise_alt_m: float = 8000.0
    range_km: float = 150.0
    endurance_min: float = 5.0
    launch_method: str = "Ground-assisted / boosted"
    fuel_fraction: Tuple[float, float] = (0.45, 0.52)


@dataclass
class Atmo:
    rho_kgpm3: float = 0.525        # registry: rho
    a_mps: float = 308.0            # registry: a
    mu_kgpms: float = 1.5e-5        # registry: mu
    p_ambient_Pa: float = 36000.0   # registry: P_ambient
    T_ambient_K: float = 236.0      # ~ 8 km


@dataclass
class Geom:
    # Length parameters (registry).
    L_total_m: float = 2.34
    # Preserve prior relative partitioning but scaled to L_total=2.34 m.
    L_nose_m: float  = 0.416
    L_inlet_m: float = 0.559
    L_cyl_m: float   = 0.650
    L_nozzle_m: float = 0.715
    L_spike_m: float = 0.494

    # Diameter parameters (registry).
    D_max_m: float    = 0.25
    D_cyl_m: float    = 0.160
    D_throat_m: float = 0.138
    D_exit_m: float   = 0.25

    # Sub-radii (registry overrides — otherwise derived from D_*).
    R1_inlet_m: float  = 0.125
    R2_inlet_m: float  = 0.073
    R1_nozzle_m: float = 0.069
    R2_nozzle_m: float = 0.125
    R_base_m: float    = 0.064


@dataclass
class Aero:
    # CSV legacy "headline" values, kept for the simple Cd*A drag estimate.
    Cd_baseline: float = 0.15
    A_frontal_m2: float = 0.0491

    # Registry constants.
    transonic_k: float = 0.14   # σ = k · sqrt(L/D) · S
    p_exit_Pa: float = 36000.0


@dataclass
class Prop:
    SFC_kg_per_Nhr: float = 1.5  # 1.2 - 2.0 acceptable

    # Ramjet thrust-model constants.
    LHV_J_per_kg: float    = 43.0e6   # hydrocarbon fuel
    eta_comb: float        = 0.90     # combustion efficiency
    fuel_air_ratio: float  = 0.03     # f = mdot_fuel / mdot_air, ~ 0.02–0.05
    inlet_eta_peak: float  = 0.90     # legacy simplified inlet (used by thrust.py)
    inlet_eta_k: float     = 0.20

    # Boost (rocket / external) thrust used below M_takeover.
    M_takeover: float      = 0.5      # ramjet light-off Mach
    T_boost_N: float       = 4000.0   # constant boost thrust below M_takeover

    # Combustor / nozzle (full physics).
    T_max_K: float         = 2000.0   # combustor temperature limit
    dP_comb: float         = 0.07     # stagnation pressure loss across combustor (5–10%)
    A_throat_m2: float     = 0.0      # 0 → derive from R1_nozzle
    A_exit_m2: float       = 0.0      # 0 → derive from R2_nozzle

    # Spillage drag coefficient (mass-flow mismatch penalty).
    spillage_k: float      = 0.5

    # Mass-flow matching design (matching.py).
    # Smooth gaussian inlet recovery: η_in(M) = exp(−α·(M − M_design)²)
    M_design_inlet: float  = 1.8
    alpha_inlet: float     = 0.6
    eta_match: float       = 0.80     # ṁ_target = η_match · ṁ_in (annular-inlet baseline)
    M_match_lo: float      = 0.5      # operating envelope lower Mach
    M_match_hi: float      = 2.6      # operating envelope upper Mach


@dataclass
class Const:
    g_mps2: float = 9.81
    gamma: float  = 1.4
    cp_J_per_kgK: float = 1005.0
    R_J_per_kgK: float  = 287.0


@dataclass
class MassModel:
    """Structural / engine / propellant mass scaling."""
    rho_skin_kgpm3: float    = 2700.0    # aluminium baseline
    t_wall_m: float          = 0.0025    # 2.5 mm skin
    k_engine_kgpm2: float    = 250.0     # mass per m² of throat area (turbomachinery proxy)
    k_inlet_kgpm2: float     = 80.0      # mass per m² of capture area (cowl + ramps)
    k_inlet_complexity: float = 1.0      # 1 = single-shock; ≈1+0.4·(n_ramps−1) for mixed
    m_payload_kg: float      = 5.0
    m_avionics_kg: float     = 3.0
    burn_time_s: float       = 300.0     # 5-minute fixed mission (Tier 18)


@dataclass
class Stability:
    cp_frac: float  = 0.55       # CP location as fraction of L_total
    cg_frac: float  = 0.45       # CG location as fraction of L_total (must be < cp_frac)
    sm_min: float   = 0.05
    sm_max: float   = 0.15
    # CP(M) reduced model: CP(M)/L = cp_frac + k1·M + k2·M²
    cp_k1: float    = 0.02       # subsonic CP-shift coefficient
    cp_k2: float    = -0.015     # transonic shock-movement coefficient
    # CG(M) reduced model: CG(M)/L = cg_frac + cg_drift·(1 − fuel_remaining)
    cg_drift: float = -0.02      # forward CG drift as fuel burns (negative = forward)
    # Inlet shock-recovery floor (normal-shock approximation)
    eta_recovery_min: float = 0.65


@dataclass
class Params:
    mission: Mission = field(default_factory=Mission)
    atmo: Atmo = field(default_factory=Atmo)
    geom: Geom = field(default_factory=Geom)
    aero: Aero = field(default_factory=Aero)
    prop: Prop = field(default_factory=Prop)
    const: Const = field(default_factory=Const)
    stab: Stability = field(default_factory=Stability)
    mass: MassModel = field(default_factory=MassModel)


def ramdrone_params() -> Params:
    """Return a fresh Params struct with the registry defaults."""
    return Params()
