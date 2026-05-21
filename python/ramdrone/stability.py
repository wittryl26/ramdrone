"""First-order static stability."""
from dataclasses import dataclass

from .params import Params


@dataclass
class StabilityState:
    L_total_m: float
    CP_m: float
    CG_m: float
    static_margin: float
    sm_min: float
    sm_max: float
    in_band: bool


def stability_state(p: Params) -> StabilityState:
    L = p.geom.L_total_m
    CP = p.stab.cp_frac * L
    CG = p.stab.cg_frac * L
    SM = (CP - CG) / L
    return StabilityState(
        L_total_m=L, CP_m=CP, CG_m=CG, static_margin=SM,
        sm_min=p.stab.sm_min, sm_max=p.stab.sm_max,
        in_band=(p.stab.sm_min < SM < p.stab.sm_max),
    )
