"""Tier 15b — parametric internal layout, component masses, and CG.

Maps the basis A(x) into a fully-defined CAD-spine layout:

    nose(forebody) · diffuser · combustor · nozzle · tail
       ↓             ↓           ↓          ↓
    avionics      ramps        liner       expansion
                  cowl         injectors
                               annular tank
                               outer shell

Each component is a parametric solid (mostly hollow cylinders / lofts);
masses are computed from material density × volume; CG is the
mass-weighted centroid. The result feeds back into the system solver as
the *physical* mass / CG (replacing the legacy thin-skin proxy used by
`mass.py`).
"""
from dataclasses import dataclass, field

import numpy as np

from .geometry_basis import BasisGeometry
from .params import Params
from .segments import SEGMENT_FRACTIONS


# ---------------------------------------------------------------------------
# Material / sizing constants
# ---------------------------------------------------------------------------
@dataclass
class MaterialProps:
    rho_skin_kgpm3:    float = 2700.0     # 6061-Al outer shell
    rho_liner_kgpm3:   float = 8200.0     # nickel-superalloy combustor liner
    rho_fuel_kgpm3:    float = 800.0      # kerosene
    rho_avionics_kgpm3: float = 1500.0    # boxed payload bulk density
    k_struct_t_per_R:  float = 0.012      # t_wall(x) = k · R(x)  (skin scaling)
    t_liner_m:         float = 0.0030     # combustor inner liner thickness
    t_tank_wall_m:     float = 0.0015     # fuel tank wall
    clearance_m:       float = 0.005      # tank inner-radius clearance
    avionics_kg:       float = 3.0        # fixed avionics load (overrides volumetric)
    payload_kg:        float = 5.0        # fixed payload


@dataclass
class Component:
    name:       str
    x_lo:       float                     # axial bounds (m)
    x_hi:       float
    mass_kg:    float
    x_cg_m:     float                     # mass-weighted axial centroid
    volume_m3:  float = 0.0
    detail:     dict = field(default_factory=dict)


@dataclass
class InternalLayout:
    components: list                       # list[Component]
    L_total_m:  float
    m_total_kg: float
    CG_m:       float
    CG_frac:    float                      # CG / L_total
    m_fuel_kg:  float
    m_dry_kg:   float
    fuel_capacity_kg: float                # max kg the annular tank can hold
    # diagnostics
    m_breakdown: dict = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def _annular_volume(R_outer, R_inner, x):
    """∫π(R_o² − R_i²) dx via trapezoid."""
    R_outer = np.maximum(R_outer, 0.0)
    R_inner = np.maximum(R_inner, 0.0)
    da = np.maximum(R_outer ** 2 - R_inner ** 2, 0.0)
    if x.size < 2:
        return 0.0
    return float(np.pi * np.trapezoid(da, x))


def _axial_centroid(R_outer, R_inner, x):
    R_outer = np.maximum(R_outer, 0.0)
    R_inner = np.maximum(R_inner, 0.0)
    da = np.maximum(R_outer ** 2 - R_inner ** 2, 0.0)
    num = float(np.pi * np.trapezoid(da * x, x))
    den = float(np.pi * np.trapezoid(da, x))
    if den < 1e-9:
        return 0.5 * (x[0] + x[-1])
    return num / den


def _segment_mask(x: np.ndarray, frac_lo: float, frac_hi: float, L: float):
    return (x >= frac_lo * L) & (x <= frac_hi * L)


# ---------------------------------------------------------------------------
# Build internal layout from a BasisGeometry
# ---------------------------------------------------------------------------
def internal_layout(
    bg: BasisGeometry,
    p: Params,
    m_fuel_kg: float | None = None,
    materials: MaterialProps | None = None,
    n: int = 401,
) -> InternalLayout:
    """Generate the parametric internal layout & roll up mass + CG.

    `m_fuel_kg=None` → fill the annular tank to capacity.
    """
    if materials is None:
        materials = MaterialProps()
    L = bg.L_total_m
    x = np.linspace(0.0, L, n)
    R_outer_skin = bg.R(x)                    # outer wall (= A(x)/π flowpath wall)

    # Wall thickness scales with local radius
    t_wall = materials.k_struct_t_per_R * R_outer_skin
    R_inner_skin = np.maximum(R_outer_skin - t_wall, 1e-4)

    components = []

    # ---- 1) Outer skin / structure (full length, hollow shell) ----------
    V_skin = _annular_volume(R_outer_skin, R_inner_skin, x)
    cg_skin = _axial_centroid(R_outer_skin, R_inner_skin, x)
    m_skin = materials.rho_skin_kgpm3 * V_skin
    components.append(Component(
        name="outer_skin", x_lo=0.0, x_hi=L,
        mass_kg=m_skin, x_cg_m=cg_skin, volume_m3=V_skin,
    ))

    # ---- 2) Combustor liner (annular, inside flowpath) -------------------
    fc_lo, fc_hi = SEGMENT_FRACTIONS["combustor"]
    mask = _segment_mask(x, fc_lo, fc_hi, L)
    if mask.any():
        x_c = x[mask]
        R_flow_c = R_inner_skin[mask]
        R_liner_inner = np.maximum(R_flow_c - materials.t_liner_m, 1e-4)
        V_liner = _annular_volume(R_flow_c, R_liner_inner, x_c)
        cg_liner = _axial_centroid(R_flow_c, R_liner_inner, x_c)
        m_liner = materials.rho_liner_kgpm3 * V_liner
        components.append(Component(
            name="combustor_liner", x_lo=x_c[0], x_hi=x_c[-1],
            mass_kg=m_liner, x_cg_m=cg_liner, volume_m3=V_liner,
        ))

    # ---- 3) Annular fuel tank (around combustor, inside outer shell) ----
    fuel_cap_kg = 0.0
    if mask.any():
        x_c = x[mask]
        R_tank_outer = np.maximum(
            R_inner_skin[mask] - materials.clearance_m, 1e-4)
        R_tank_inner = np.maximum(
            R_inner_skin[mask] - materials.clearance_m
            - 0.018 * np.ones_like(x_c),       # 18 mm radial fuel band
            1e-4,
        )
        # ensure tank annulus is above combustor flow tube
        R_combustor_outer = np.maximum(
            R_inner_skin[mask] - materials.t_liner_m
            - materials.clearance_m, 1e-4)
        R_tank_inner = np.maximum(R_tank_inner, R_combustor_outer)
        R_tank_outer = np.maximum(R_tank_outer, R_tank_inner + 1e-4)
        V_fuel_max = _annular_volume(R_tank_outer, R_tank_inner, x_c)
        fuel_cap_kg = materials.rho_fuel_kgpm3 * V_fuel_max
        if m_fuel_kg is None:
            m_fuel_use = fuel_cap_kg
        else:
            m_fuel_use = float(min(m_fuel_kg, fuel_cap_kg))
        # Tank walls (outer + inner cylindrical surfaces)
        t = materials.t_tank_wall_m
        V_tank_walls = _annular_volume(
            R_tank_outer + t, R_tank_outer, x_c
        ) + _annular_volume(R_tank_inner, np.maximum(R_tank_inner - t, 1e-4), x_c)
        m_tank = materials.rho_skin_kgpm3 * V_tank_walls
        cg_tank = _axial_centroid(R_tank_outer, R_tank_inner, x_c)
        components.append(Component(
            name="fuel_tank_walls", x_lo=x_c[0], x_hi=x_c[-1],
            mass_kg=m_tank, x_cg_m=cg_tank, volume_m3=V_tank_walls,
        ))
        components.append(Component(
            name="fuel", x_lo=x_c[0], x_hi=x_c[-1],
            mass_kg=m_fuel_use, x_cg_m=cg_tank,
            volume_m3=m_fuel_use / max(materials.rho_fuel_kgpm3, 1e-3),
            detail={"capacity_kg": fuel_cap_kg},
        ))
    else:
        m_fuel_use = 0.0

    # ---- 4) Avionics (forward bay, x ≈ 0.10–0.25 L) ---------------------
    av_lo, av_hi = 0.10 * L, 0.25 * L
    components.append(Component(
        name="avionics", x_lo=av_lo, x_hi=av_hi,
        mass_kg=materials.avionics_kg,
        x_cg_m=0.5 * (av_lo + av_hi),
    ))

    # ---- 5) Payload (just behind avionics) ------------------------------
    pl_lo, pl_hi = 0.25 * L, 0.32 * L
    components.append(Component(
        name="payload", x_lo=pl_lo, x_hi=pl_hi,
        mass_kg=materials.payload_kg,
        x_cg_m=0.5 * (pl_lo + pl_hi),
    ))

    # ---- 6) Inlet ramp / cowl (small fixed mass scaled by capture area) -
    A_cap = np.pi * bg.radii_m[1] ** 2
    m_inlet = max(80.0 * A_cap, 0.5)        # k_inlet_kgpm2 = 80 baseline
    x_cowl = SEGMENT_FRACTIONS["diffuser"][0] * L + 0.5 * (
        SEGMENT_FRACTIONS["diffuser"][1] - SEGMENT_FRACTIONS["diffuser"][0]) * L
    components.append(Component(
        name="inlet_cowl_ramps", x_lo=SEGMENT_FRACTIONS["diffuser"][0] * L,
        x_hi=SEGMENT_FRACTIONS["diffuser"][1] * L,
        mass_kg=m_inlet, x_cg_m=x_cowl,
    ))

    # ---- 7) Nozzle (a thin-wall expansion; mass already in skin) is
    # already counted in outer_skin.

    # ---- Roll-up --------------------------------------------------------
    masses = np.array([c.mass_kg for c in components])
    centroids = np.array([c.x_cg_m for c in components])
    m_total = float(masses.sum())
    CG = float((masses * centroids).sum() / max(m_total, 1e-6))
    m_dry = m_total - m_fuel_use
    breakdown = {c.name: round(c.mass_kg, 3) for c in components}

    return InternalLayout(
        components=components,
        L_total_m=L,
        m_total_kg=m_total,
        CG_m=CG,
        CG_frac=CG / max(L, 1e-6),
        m_fuel_kg=m_fuel_use,
        m_dry_kg=m_dry,
        fuel_capacity_kg=fuel_cap_kg,
        m_breakdown=breakdown,
    )
