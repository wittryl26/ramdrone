"""Mission: cruise design point."""
from dataclasses import dataclass

from .atmosphere import Atmosphere, atmosphere_model
from .geometry import Geometry, geometry_model
from .params import Params
from .propulsion import propulsion_model


@dataclass
class Mission:
    atm: Atmosphere
    geom: Geometry
    V_mps: float
    q_Pa: float
    drag_N: float
    cruise_thrust_N: float
    weight_N: float
    TW_required: float
    power_kW: float
    mfuel_kg_per_hr: float
    fuel_burn_kg: float
    fuel_fraction_used: float


def mission_model(p: Params) -> Mission:
    atm = atmosphere_model(p.mission.cruise_alt_m, p)
    geom = geometry_model(p)

    V = p.mission.cruise_mach * atm.a_mps
    q = 0.5 * atm.rho_kgpm3 * V ** 2
    D = q * p.aero.Cd_baseline * p.aero.A_frontal_m2
    W = p.mission.mass_kg * p.const.g_mps2

    prop = propulsion_model(D, V, p)
    endurance_hr = p.mission.endurance_min / 60.0
    fuel_burn = float(prop.mfuel_kg_per_hr[0]) * endurance_hr

    return Mission(
        atm=atm,
        geom=geom,
        V_mps=V,
        q_Pa=q,
        drag_N=D,
        cruise_thrust_N=D,
        weight_N=W,
        TW_required=D / W,
        power_kW=float(prop.P_required_kW[0]),
        mfuel_kg_per_hr=float(prop.mfuel_kg_per_hr[0]),
        fuel_burn_kg=fuel_burn,
        fuel_fraction_used=fuel_burn / p.mission.mass_kg,
    )
