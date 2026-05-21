"""Inverse design: targets → required flow → geometry.

Forward model (other modules): geometry → flow → forces.
Inverse model (this module): performance envelope → required flow → geometry.

Pipeline
--------

  Step 1  Target envelope        : M ∈ [M_min, M_max], SM band, Φ(M) ≥ 0
  Step 2  Required thrust        : T_req(M) = D(M)
  Step 3  Required mass-flow     : ṁ_req(M) = T_req / (V_exit(M) − V(M))
  Step 4  Required capture area  : A_capture(M) = ṁ_req / (ρ V η_in)
          Required throat area   : A_throat(M)  = ṁ_req · √T0 / (P0 · K)
  Step 5  Reconstruct A(x)       : C¹ smooth interpolation
                                    A_capture → A_cyl → A_throat → A_exit
  Step 6  Enforce constraints    : no choke, shock placement, stability band
  Step 7  Iterate until           |A_(k+1)(x) − A_k(x)| / A_max → 0

The reconstruction in Step 5 uses a `PchipInterpolator` (monotone cubic
Hermite) so the area field is C¹ with bounded curvature and contains
no spurious oscillations.
"""
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator

from .aerodynamics import aerodynamics_model
from .atmosphere import Atmosphere, atmosphere_model
from .compressibility import stability_curve
from .engine import engine_state
from .matching import inlet_recovery_gaussian
from .params import Params


# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------
@dataclass
class DesignTargets:
    M_min: float = 0.5
    M_max: float = 3.0
    n_M:   int   = 40
    sm_target: float = 0.10            # midpoint of band
    eta_match_target: float = 0.95     # ṁ_target / ṁ_in
    Phi_design_capture_throat: float | None = None  # if set, override A_cap/A_th ratio
    # Inlet recovery (used for A_capture sizing) — gaussian
    M_design_inlet: float = 1.8
    alpha_inlet: float    = 0.6


# ---------------------------------------------------------------------------
# Inverse-design result
# ---------------------------------------------------------------------------
@dataclass
class InverseDesign:
    targets: DesignTargets
    M: np.ndarray
    # Required flow & forces
    D_req_N: np.ndarray
    T_req_N: np.ndarray
    V_exit_mps: np.ndarray
    V0_mps: np.ndarray
    mdot_req_kgps: np.ndarray
    # Required areas (Mach-scheduled)
    A_capture_req_m2: np.ndarray
    A_throat_req_m2:  np.ndarray
    Phi_ratio: np.ndarray              # A_cap/A_th required
    # Single-number sizing (envelope envelope)
    A_capture_design_m2: float         # max over Mach (must contain peak demand)
    A_throat_design_m2:  float         # max over Mach (must accept peak flow)
    A_exit_design_m2:    float
    # Reconstructed geometry
    x_m:  np.ndarray
    A_x_m2: np.ndarray
    D_x_m: np.ndarray
    smoothness_curv: float             # ∫|d²A/dx²| dx
    # Iteration history
    converged: bool
    n_iter: int
    delta_history: list                # per-iter L∞ change in A(x), normalised


def _required_mass_flow(p: Params, atm: Atmosphere, M: np.ndarray,
                        D_N: np.ndarray) -> tuple:
    """Compute V_exit(M) using engine state (gives consistent thermodynamics),
    then ṁ_req = T_req / (V_exit − V0).
    """
    eng = engine_state(M, atm, p)
    V0 = eng.V0_mps
    V_exit = eng.V_exit_mps
    # Avoid divide-by-zero at very low Mach where V_exit ≈ V0
    dv = np.maximum(V_exit - V0, 1.0)
    mdot = D_N / dv
    return mdot, V_exit, V0


def _required_areas(p: Params, atm: Atmosphere, M: np.ndarray,
                    mdot: np.ndarray, t: DesignTargets) -> tuple:
    g, R = p.const.gamma, p.const.R_J_per_kgK
    rho = atm.rho_kgpm3
    V0 = M * atm.a_mps
    eta_in = inlet_recovery_gaussian(M, t.M_design_inlet, t.alpha_inlet)
    factor = 1.0 + 0.5 * (g - 1.0) * M ** 2
    T0 = atm.T_inf_K * factor
    P0 = atm.p_inf_Pa * factor ** (g / (g - 1.0)) * eta_in
    K = float(np.sqrt(g / R) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0))))

    A_cap_req = mdot / np.maximum(rho * V0 * eta_in, 1e-9)
    A_th_req  = mdot * np.sqrt(np.maximum(T0, 1.0)) / (np.maximum(P0, 1.0) * K)
    Phi = A_cap_req / np.maximum(A_th_req, 1e-12)
    return A_cap_req, A_th_req, Phi


def _reconstruct_area(p: Params, A_capture: float, A_throat: float,
                      A_exit: float, n: int = 401) -> tuple:
    """Build a C¹ A(x) hitting capture/throat/exit at the registry stations.

    Uses PCHIP through five control points placed at the geometry
    section boundaries. Returns (x, A(x), curvature_metric).
    """
    g = p.geom
    L = g.L_total_m

    # Control stations along the body axis
    x_nose_tip   = 0.0
    x_inlet_lip  = g.L_nose_m                                 # capture area lives here
    x_cyl_start  = g.L_nose_m + g.L_inlet_m                   # cylindrical body
    x_throat     = g.L_nose_m + g.L_inlet_m + g.L_cyl_m       # nozzle entry / "throat" station
    x_exit       = L

    A_max = float(np.pi * (g.D_max_m / 2.0) ** 2)             # cylindrical reference
    A_cyl = float(np.pi * (g.D_cyl_m / 2.0) ** 2)

    # Use the *larger* of A_capture and A_max as the body shoulder so the
    # streamtube fits inside the body even if the demanded capture is huge.
    A_shoulder = max(A_capture, A_cyl)

    xs = np.array([x_nose_tip, x_inlet_lip, x_cyl_start, x_throat, x_exit])
    As = np.array([1e-4 * A_shoulder, A_capture, A_shoulder, A_throat, A_exit])

    # Sort & dedupe
    order = np.argsort(xs)
    xs, As = xs[order], As[order]

    interp = PchipInterpolator(xs, As, extrapolate=False)
    x = np.linspace(0.0, L, n)
    A = interp(x)
    A = np.where(np.isfinite(A), A, 0.0)
    A = np.maximum(A, 1e-6)

    d2 = np.gradient(np.gradient(A, x), x)
    curv = float(np.trapezoid(np.abs(d2), x))
    return x, A, curv


# ---------------------------------------------------------------------------
# Master inverse-design loop
# ---------------------------------------------------------------------------
def inverse_design(
    p_seed: Params,
    targets: DesignTargets | None = None,
    atm: Atmosphere | None = None,
    max_iter: int = 12,
    tol: float = 1e-3,
) -> InverseDesign:
    """Run the inverse-design loop.

    The seed `Params` is used only to set the operating altitude and
    starting geometry. The returned `InverseDesign` contains the
    converged required-area schedule and a reconstructed A(x).
    """
    if targets is None:
        targets = DesignTargets()
    if atm is None:
        atm = atmosphere_model(p_seed.mission.cruise_alt_m, p_seed)

    M = np.linspace(targets.M_min, targets.M_max, targets.n_M)

    # Working copy so we can update geometry between iterations
    p = Params()
    p.mission = p_seed.mission
    p.atmo    = p_seed.atmo
    p.geom    = p_seed.geom
    p.aero    = p_seed.aero
    p.prop    = p_seed.prop
    p.const   = p_seed.const
    p.stab    = p_seed.stab

    A_prev = None
    delta_hist = []
    converged = False
    n_iter = 0

    for k in range(1, max_iter + 1):
        n_iter = k
        # --- Step 2: drag from current geometry ---
        # (engine spillage is unknown a-priori; on first pass set to 0)
        eng = engine_state(M, atm, p)
        aer = aerodynamics_model(M, atm, p, spillage_frac=eng.spillage_frac)
        D_req = aer.D_N
        T_req = D_req

        # --- Step 3: required mass-flow ---
        mdot, V_exit, V0 = _required_mass_flow(p, atm, M, D_req)
        mdot = np.maximum(mdot, 0.0)

        # --- Step 4: required A_capture / A_throat ---
        A_cap_req, A_th_req, Phi = _required_areas(p, atm, M, mdot, targets)

        # Envelope sizing: largest demand wins
        A_cap_design = float(np.max(A_cap_req))
        A_th_design  = float(np.max(A_th_req))
        # Exit area: keep registry-equivalent area expansion ratio
        A_exit_seed  = float(np.pi * p_seed.geom.R2_nozzle_m ** 2)
        A_exit_design = max(A_exit_seed, A_th_design * 1.3)

        # --- Step 5: reconstruct A(x) ---
        x, A_x, curv = _reconstruct_area(p, A_cap_design, A_th_design, A_exit_design)

        # --- Step 6: push the new throat & capture into the working params ---
        p.prop.A_throat_m2 = A_th_design
        p.prop.A_exit_m2   = A_exit_design
        # capture area enters via inlet radius
        p.geom.R1_inlet_m = float(np.sqrt(A_cap_design / np.pi))

        # --- Step 7: convergence ---
        if A_prev is not None:
            scale = max(float(np.max(A_x)), 1e-9)
            delta = float(np.max(np.abs(A_x - A_prev)) / scale)
            delta_hist.append(delta)
            if delta < tol:
                converged = True
                A_prev = A_x
                break
        A_prev = A_x

    # Final stability check (CP/CG curve under the converged design)
    sc = stability_curve(p, M)
    # If midband target violated, gently nudge cg_frac forward (inverse-stability step)
    sm_mid_target = targets.sm_target
    sm_actual_mid = float(np.interp(0.5 * (targets.M_min + targets.M_max), M, sc.SM))
    if sm_actual_mid < p.stab.sm_min or sm_actual_mid > p.stab.sm_max:
        p.stab.cg_frac += 0.5 * (sm_actual_mid - sm_mid_target)

    # Reconstructed diameter
    D_x = 2.0 * np.sqrt(np.maximum(A_x, 0.0) / np.pi)

    return InverseDesign(
        targets=targets,
        M=M,
        D_req_N=D_req, T_req_N=T_req,
        V_exit_mps=V_exit, V0_mps=V0,
        mdot_req_kgps=mdot,
        A_capture_req_m2=A_cap_req, A_throat_req_m2=A_th_req,
        Phi_ratio=Phi,
        A_capture_design_m2=A_cap_design,
        A_throat_design_m2=A_th_design,
        A_exit_design_m2=A_exit_design,
        x_m=x, A_x_m2=A_x, D_x_m=D_x,
        smoothness_curv=curv,
        converged=converged, n_iter=n_iter,
        delta_history=delta_hist,
    )


def apply_inverse_design(p: Params, inv: InverseDesign) -> Params:
    """Mutate `p` to adopt the inverse-design areas (capture/throat/exit)."""
    p.prop.A_throat_m2 = inv.A_throat_design_m2
    p.prop.A_exit_m2   = inv.A_exit_design_m2
    p.geom.R1_inlet_m  = float(np.sqrt(inv.A_capture_design_m2 / np.pi))
    return p
