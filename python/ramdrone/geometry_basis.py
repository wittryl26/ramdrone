"""Constrained spline basis for the area function A(x).

Geometry is **never free-form**. The area distribution is

    A(x) = π · R(x)²,
    R(x) = Σ a_i · B_i(x)

where `B_i(x)` is a clamped cubic B-spline basis with `n_ctrl` control
points placed at fixed normalised stations, and `a_i` (control radii)
are the design coefficients.

Hard geometric constraints
--------------------------
(a) `A(x) > 0` everywhere       → enforced via `a_i ≥ R_min`
(b) `dA/dx` continuous          → automatic for cubic B-splines
(c) `|d²A/dx²|` bounded         → checked & penalised, not hard-rejected
(d) Monotonic deceleration in the inlet section (R strictly decreasing)
(e) Monotonic expansion in the nozzle section (R strictly increasing)

The basis is anchored at six fixed stations along ξ = x/L_total:

    s = (0.00, 0.18, 0.40, 0.55, 0.75, 1.00)
        nose-tip · cowl-lip · throat-entry · throat · cyl-end · exit

so the control vector  a = (a₀,…,a₅) directly encodes the meaningful
design radii while the spline keeps `dA/dx` continuous between them.
"""
from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import CubicSpline

from .params import Params, ramdrone_params


# ---------------------------------------------------------------------------
# Basis stations
# ---------------------------------------------------------------------------
STATION_FRACTIONS: tuple = (0.00, 0.18, 0.40, 0.55, 0.75, 1.00)
STATION_NAMES: tuple = ("nose_tip", "cowl_lip", "throat_in",
                        "throat", "cyl_end", "exit")


@dataclass
class BasisGeometry:
    """Spline-parameterised area distribution.

    `radii_m` is a length-6 control vector aligned with `STATION_FRACTIONS`.
    `L_total_m` sets the dimensional x-axis. `n_ramps` and `theta_deg` carry
    the inlet shock-train design alongside the area function.
    """
    radii_m:   np.ndarray            # (6,) control radii
    L_total_m: float
    n_ramps:   int = 2
    theta_deg: float = 7.0           # uniform per-ramp deflection
    fuel_air_ratio: float = 0.030
    # Cached spline (built lazily)
    _spline: CubicSpline | None = field(default=None, repr=False)

    def __post_init__(self):
        self.radii_m = np.asarray(self.radii_m, dtype=float).reshape(-1)
        if self.radii_m.size != len(STATION_FRACTIONS):
            raise ValueError(
                f"radii_m must have length {len(STATION_FRACTIONS)}, "
                f"got {self.radii_m.size}"
            )
        # Clamped cubic spline through the six anchor points.
        s = np.array(STATION_FRACTIONS) * self.L_total_m
        # 'natural' boundary keeps d²R/dx² = 0 at endpoints (= no kinks at tip/exit).
        self._spline = CubicSpline(s, self.radii_m, bc_type="natural")

    # ------------------------------------------------------------------
    # Curve evaluation
    # ------------------------------------------------------------------
    def R(self, x):
        x = np.atleast_1d(np.asarray(x, dtype=float))
        return np.maximum(self._spline(x), 1e-4)

    def A(self, x):
        return np.pi * self.R(x) ** 2

    def dA_dx(self, x):
        x = np.atleast_1d(np.asarray(x, dtype=float))
        return 2.0 * np.pi * self._spline(x) * self._spline(x, 1)

    def d2A_dx2(self, x):
        x = np.atleast_1d(np.asarray(x, dtype=float))
        R = self._spline(x)
        Rp = self._spline(x, 1)
        Rpp = self._spline(x, 2)
        return 2.0 * np.pi * (Rp ** 2 + R * Rpp)

    # ------------------------------------------------------------------
    # Constraint diagnostics
    # ------------------------------------------------------------------
    def constraint_residuals(self, n: int = 401) -> dict:
        x = np.linspace(0.0, self.L_total_m, n)
        A = self.A(x)
        d2 = self.d2A_dx2(x)
        s_cowl    = STATION_FRACTIONS[1] * self.L_total_m
        s_throat  = STATION_FRACTIONS[3] * self.L_total_m
        s_cyl_end = STATION_FRACTIONS[4] * self.L_total_m

        # Inlet contraction: cowl_lip → throat must be monotone-decreasing R.
        in_mask = (x >= s_cowl) & (x <= s_throat)
        nz_mask = x >= s_cyl_end
        dRdx = self._spline(x, 1)
        viol_inlet = float(np.maximum(dRdx[in_mask], 0.0).sum())
        viol_nozzle = float(np.maximum(-dRdx[nz_mask], 0.0).sum())

        return {
            "A_min":         float(A.min()),
            "A_positive":    bool(A.min() > 0),
            "curvature_L2":  float(np.sqrt(np.trapezoid(d2 ** 2, x))),
            "curvature_max": float(np.abs(d2).max()),
            "monotone_inlet_violation":  viol_inlet,
            "monotone_nozzle_violation": viol_nozzle,
            "monotonic_ok": (viol_inlet < 1e-3) and (viol_nozzle < 1e-3),
        }

    # ------------------------------------------------------------------
    # Map to Params
    # ------------------------------------------------------------------
    def to_params(self, p_seed: Params | None = None) -> Params:
        """Project the basis onto the existing dataclass Params model.

        We pick the registry diameter / length scalars from the spline's
        anchor radii so the rest of the package (engine, aero, mass…)
        keeps working unchanged.
        """
        a = self.radii_m
        # Anchor identification:
        #   a[0] nose_tip   ≈ 0   (kept small)
        #   a[1] cowl_lip   = R_capture
        #   a[2] throat_in  ≈ R_throat·1.05
        #   a[3] throat     = R_throat
        #   a[4] cyl_end    = R_cyl
        #   a[5] exit       = R_exit
        R_cap   = float(max(a[1], 1e-3))
        R_throat = float(max(min(a[3], a[1] * 0.99), 1e-3))
        R_cyl   = float(max(a[4], R_throat * 1.0))
        R_exit  = float(max(a[5], 1e-3))

        L = self.L_total_m
        s = np.array(STATION_FRACTIONS) * L
        L_nose  = s[1] - s[0]
        L_inlet = s[3] - s[1]
        L_cyl   = s[4] - s[3]
        L_nozzle = s[5] - s[4]

        p = ramdrone_params() if p_seed is None else p_seed
        p.geom.L_total_m = L
        p.geom.L_nose_m   = L_nose
        p.geom.L_inlet_m  = L_inlet
        p.geom.L_cyl_m    = L_cyl
        p.geom.L_nozzle_m = L_nozzle
        p.geom.D_max_m  = 2.0 * R_cap
        p.geom.D_cyl_m  = 2.0 * R_cyl
        p.geom.D_exit_m = 2.0 * R_exit
        p.geom.D_throat_m  = 2.0 * R_throat
        p.geom.R1_inlet_m  = R_cap
        p.geom.R2_inlet_m  = float(max(a[2], R_throat))
        p.geom.R1_nozzle_m = R_throat
        p.geom.R2_nozzle_m = R_exit
        p.prop.A_throat_m2 = float(np.pi * R_throat ** 2)
        p.prop.A_exit_m2   = float(np.pi * R_exit ** 2)
        p.prop.fuel_air_ratio = float(self.fuel_air_ratio)
        p.mass.k_inlet_complexity = 1.0 + 0.4 * max(self.n_ramps - 1, 0)
        return p


# ---------------------------------------------------------------------------
# Convenience constructors
# ---------------------------------------------------------------------------
def from_seed(p: Params | None = None) -> BasisGeometry:
    """Build a `BasisGeometry` that reproduces the seed-vehicle radii."""
    p = p or ramdrone_params()
    g = p.geom
    radii = np.array([
        1e-3,                 # nose tip
        g.R1_inlet_m,         # cowl lip
        g.R1_nozzle_m * 1.10, # throat entrance
        g.R1_nozzle_m,        # throat
        g.R2_nozzle_m * 0.95, # cyl end (≈ pre-divergent station)
        g.R2_nozzle_m,        # exit
    ])
    return BasisGeometry(radii_m=radii, L_total_m=g.L_total_m,
                         n_ramps=2, theta_deg=7.0,
                         fuel_air_ratio=p.prop.fuel_air_ratio)


def tuned_seed(p: Params | None = None,
               L_scale: float = 1.30,
               nose_R_mm: float = 12.0,
               combustor_A_scale: float = 1.05) -> BasisGeometry:
    """Tier-18 tuned baseline:

    * L_total +25%  (more room for combustor + diffuser)
    * blunter nose (R_nose ≈ 12 mm) → drastically lower stagnation heating
    * combustor radius +~7% (area +~15%) for lower M2
    * cyl_end widened slightly to keep diffuser-throat ratios sane
    """
    p = p or ramdrone_params()
    g = p.geom
    R_throat = g.R1_nozzle_m
    R_comb   = R_throat * np.sqrt(combustor_A_scale)
    # Cowl-lip sized so the *captured* tube ≈ A_throat·~3 for M≈2 design.
    R_cowl   = R_throat * 1.55
    radii = np.array([
        nose_R_mm * 1e-3,                 # blunter nose
        R_cowl,                           # cowl lip (smaller → less averaging)
        R_comb,                           # diffuser exit (= combustor entry)
        R_throat,                         # throat
        R_comb * 0.98,                    # cyl end (≈ post-combustor)
        g.R2_nozzle_m * 1.05,             # exit
    ])
    return BasisGeometry(radii_m=radii,
                         L_total_m=g.L_total_m * L_scale,
                         n_ramps=3, theta_deg=8.0,
                         fuel_air_ratio=min(p.prop.fuel_air_ratio, 0.040))


def tuned_seed_v2(p: Params | None = None,
                  combustor_A_scale: float = 1.40,
                  nose_R_mm: float = 12.0) -> BasisGeometry:
    """Tier-21 retune — targeted combustor widening, NO further L scaling.

    Only the combustor cross-section grows (radius ∝ √scale); length
    stays at the Tier-18 tuned value (1.30·L_seed) so we don't keep
    inflating drag and mass.
    """
    p = p or ramdrone_params()
    g = p.geom
    R_throat = g.R1_nozzle_m
    R_comb   = R_throat * np.sqrt(combustor_A_scale)
    R_cowl   = R_throat * 1.55
    radii = np.array([
        nose_R_mm * 1e-3,
        R_cowl,
        R_comb,                           # widened combustor entry
        R_throat,
        R_comb * 0.98,                    # widened combustor exit
        g.R2_nozzle_m * 1.05,
    ])
    return BasisGeometry(radii_m=radii,
                         L_total_m=g.L_total_m * 1.30,
                         n_ramps=3, theta_deg=8.0,
                         fuel_air_ratio=min(p.prop.fuel_air_ratio, 0.028))


def smoothness_score(bg: BasisGeometry, n: int = 401) -> float:
    """Return a [0,1] smoothness score: low curvature L2 → 1, high → 0."""
    res = bg.constraint_residuals(n=n)
    # Soft squashing: 1 / (1 + L2/L2_ref). L2_ref tuned so the seed sits ≈0.85.
    L2 = res["curvature_L2"]
    return float(1.0 / (1.0 + L2 / 6.0))


def tuned_seed_v3(p: Params | None = None,
                  combustor_A_scale: float = 1.40,
                  nose_R_mm: float = 12.0,
                  R_cowl_factor: float = 1.50,
                  R_throat_in_factor: float = 1.06,
                  R_cyl_end_factor: float = 1.00) -> BasisGeometry:
    """Tier-24 area-rebalance.

    Three principles per the design memo:

    (a) **Flatten the inlet ramp** — `R_cowl` 1.55 → 1.30·R_throat so
        capture grows sub-linearly with cowl extension (dA_cap/dx ↓).
    (b) **Soft-throat plateau** — `R_throat_in ≈ R_throat·1.04` (was
        ~√1.4·R_throat), bringing the upstream throat-entry area very
        close to the throat itself; the duct is nearly flat through the
        contraction so dA_throat/dx is small but the throat is no longer
        a knife-edge.
    (c) **Shift the *effective* throat downstream** — `R_cyl_end ==
        R_throat` (default factor 1.0) keeps the minimum-area plateau
        extending past the throat anchor station, so cowl translation
        actually moves the location of the downstream-min instead of
        just changing its value.

    The combustor cross-section scaling and length factor (1.30·L_seed)
    are inherited from `tuned_seed_v2` for thermal continuity.
    """
    p = p or ramdrone_params()
    g = p.geom
    R_throat = g.R1_nozzle_m
    R_comb   = R_throat * np.sqrt(combustor_A_scale)
    R_cowl   = R_throat * R_cowl_factor
    R_thr_in = R_throat * R_throat_in_factor
    R_cyl_end = R_throat * R_cyl_end_factor
    # Use the larger of (R_cyl_end, post-throat combustor exit) at the
    # cyl-end station so the nozzle mouth still meets the combustor.
    R_cyl_end = max(R_cyl_end, R_comb * 0.98)
    radii = np.array([
        nose_R_mm * 1e-3,
        R_cowl,                     # smaller cowl → flatter dA_cap/dx
        R_thr_in,                   # plateau entrance (≈ R_throat)
        R_throat,                   # throat
        R_cyl_end,                  # plateau exit (≈ R_throat) then expands
        g.R2_nozzle_m * 1.05,
    ])
    return BasisGeometry(radii_m=radii,
                         L_total_m=g.L_total_m * 1.30,
                         n_ramps=3, theta_deg=8.0,
                         fuel_air_ratio=min(p.prop.fuel_air_ratio, 0.028))
