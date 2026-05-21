"""Mass model: structural skin + engine + inlet + propellant + payload.

    m_total = m_structure + m_engine + m_inlet + m_fuel + m_payload + m_avionics

Structural skin uses wetted area × wall thickness × material density. Engine
and inlet scale with their reference areas (throat, capture). Inlet mass is
multiplied by `k_inlet_complexity` to capture mixed-compression overhead.

Propellant mass is the integral of fuel-air ratio × air mass-flow over a
nominal burn time, evaluated at cruise.
"""
from dataclasses import dataclass

import numpy as np

from .atmosphere import atmosphere_model
from .engine import engine_state
from .geometry import geometry_model
from .params import Params


@dataclass
class MassBreakdown:
    m_structure_kg: float
    m_inlet_kg: float
    m_engine_kg: float
    m_fuel_kg: float
    m_payload_kg: float
    m_avionics_kg: float
    m_total_kg: float
    # diagnostics
    A_capture_m2: float
    A_throat_m2: float
    S_wet_m2: float
    mdot_air_cruise_kgps: float


def mass_breakdown(p: Params, cruise_M: float | None = None) -> MassBreakdown:
    if cruise_M is None:
        cruise_M = p.mission.cruise_mach

    geom = geometry_model(p)
    A_capture = float(np.pi * p.geom.R1_inlet_m ** 2)
    A_throat  = (p.prop.A_throat_m2
                 if p.prop.A_throat_m2 > 0
                 else float(np.pi * p.geom.R1_nozzle_m ** 2))

    m = p.mass
    m_struct = m.rho_skin_kgpm3 * geom.S_wet_m2 * m.t_wall_m
    m_inlet  = m.k_inlet_kgpm2 * A_capture * m.k_inlet_complexity
    m_engine = m.k_engine_kgpm2 * A_throat

    # Fuel: air mass-flow at cruise × f × burn time
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    eng = engine_state(np.array([cruise_M]), atm, p)
    mdot_air = float(eng.mdot_engine_kgps[0])
    m_fuel = p.prop.fuel_air_ratio * max(mdot_air, 0.0) * m.burn_time_s

    m_total = m_struct + m_inlet + m_engine + m_fuel + m.m_payload_kg + m.m_avionics_kg
    return MassBreakdown(
        m_structure_kg=m_struct,
        m_inlet_kg=m_inlet,
        m_engine_kg=m_engine,
        m_fuel_kg=m_fuel,
        m_payload_kg=m.m_payload_kg,
        m_avionics_kg=m.m_avionics_kg,
        m_total_kg=m_total,
        A_capture_m2=A_capture, A_throat_m2=A_throat,
        S_wet_m2=geom.S_wet_m2,
        mdot_air_cruise_kgps=mdot_air,
    )
