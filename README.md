# RAMDRONE — Air-Breathing Ramjet UAV Model-Based Design Repository

A complete model-based-design (MBD) toolchain for a small, expendable,
solid-fuel-boosted, liquid-fueled **ramjet-powered unmanned aerial vehicle**
(working designation **Ram-drone / RAMDRONE**). The repository spans the full
analysis stack — from a single CSV registry of physical inputs through a
layered Python library, a parallel MATLAB / Simulink implementation,
parametric CAD, and a hierarchy of Jupyter notebooks that progressively close
the design from cruise sizing to full 6-DOF, actuated, sensor-in-the-loop
trajectory simulation.

The codebase is organised as a *research repository* rather than a product:
every notebook captures a numbered design tier, every change to the physical
parameters propagates from one canonical source, and every model layer in
Python has a one-to-one counterpart in MATLAB so cross-platform regression is
possible.

---

## 1. Scope and Design Targets

| Quantity | Symbol | Value | Source |
| --- | --- | --- | --- |
| Cruise Mach | $M_\infty$ | 1.2 (legacy spec); envelope explored to 2.7 | Core Inputs CSV / Tier 25 |
| Cruise altitude | $h$ | 8 000 m | Core Inputs CSV |
| Burn time | $t_b$ | 300 s | Tier 18 lock-in |
| Total mass (4-fin, fueled) | $m_0$ | 27.97 kg | Tier 29 trim cache |
| Body length | $L$ | 2.340 m | Tier 25 frozen geometry |
| Maximum diameter | $D_{\max}$ | 0.1995 m | Tier 25 frozen geometry |
| Reference area | $S_{\mathrm{ref}}$ | $3.126\times10^{-2}\,\mathrm{m^2}$ | $\pi(D_{\max}/2)^2$ |
| Trim thrust @ M=2.0 | $T_{\mathrm{trim}}$ | 1 566 N | Tier 29 cache |

Canonical numerical values for the locked design are maintained as repository
memory under [memories/repo/ramdrone_canonical_values.md](memories/repo/ramdrone_canonical_values.md);
that document is the *de facto* engineering datum sheet.

---

## 2. Repository Layout

```
ramjet/
├── Ram-drone - Core Inputs.csv      Single-source spreadsheet of physical inputs
├── Ram-drone - Registry.csv         Tier registry / configuration provenance
├── cad.py                           Lightweight FreeCAD builder (annular inlet)
├── cad/                             Parametric CAD macros and native FCStd model
│   ├── ramdrone_freecad_macro.FCMacro
│   └── Ramdrone.FCStd
├── python/                          Primary analysis stack (32 notebooks, 37 modules)
│   ├── ramdrone/                    Library: single source of truth
│   ├── notebooks/                   Numbered design-tier notebooks (00–31)
│   ├── requirements.txt
│   └── README.md
├── matlab/                          Mirror MATLAB / Simulink implementation
│   ├── ramdrone_params.m, *_model.m  Layered offline scripts
│   ├── sim/                         Tier-29 actuated 6-DOF Simulink package
│   └── README.md
└── memories/repo/                   Canonical values and rebuild logs
```

### 2.1 Python library (`python/ramdrone/`)

A layered, dataclass-based MBD package. Each module owns one physical
sub-discipline and is consumed by both the notebooks and the MATLAB-side
regression harnesses.

| Layer | Modules |
| --- | --- |
| Inputs / units | [params.py](python/ramdrone/params.py) |
| Atmosphere | [atmosphere.py](python/ramdrone/atmosphere.py) |
| Geometry | [geometry.py](python/ramdrone/geometry.py), [geometry_basis.py](python/ramdrone/geometry_basis.py), [geometry_solver.py](python/ramdrone/geometry_solver.py) |
| Aerodynamics | [aerodynamics.py](python/ramdrone/aerodynamics.py), [compressibility.py](python/ramdrone/compressibility.py), [cp_model.py](python/ramdrone/cp_model.py) |
| Inlet / capture | [inlets.py](python/ramdrone/inlets.py), [capture.py](python/ramdrone/capture.py), [cowl.py](python/ramdrone/cowl.py) |
| Propulsion internals | [engine.py](python/ramdrone/engine.py), [internals.py](python/ramdrone/internals.py), [segments.py](python/ramdrone/segments.py), [thermal.py](python/ramdrone/thermal.py), [thermal_zones.py](python/ramdrone/thermal_zones.py) |
| Thrust / propulsion | [thrust.py](python/ramdrone/thrust.py), [propulsion.py](python/ramdrone/propulsion.py) |
| Mass & mission | [mass.py](python/ramdrone/mass.py), [mission.py](python/ramdrone/mission.py) |
| Closure & matching | [closure.py](python/ramdrone/closure.py), [closure_audit.py](python/ramdrone/closure_audit.py), [matching.py](python/ramdrone/matching.py), [solver.py](python/ramdrone/solver.py), [system_solver.py](python/ramdrone/system_solver.py) |
| Stability & dynamics | [stability.py](python/ramdrone/stability.py), [dyn_stability.py](python/ramdrone/dyn_stability.py), [dynamics.py](python/ramdrone/dynamics.py), [state_model.py](python/ramdrone/state_model.py) |
| Envelope / design space | [envelope.py](python/ramdrone/envelope.py), [design_space.py](python/ramdrone/design_space.py), [pareto.py](python/ramdrone/pareto.py), [optimize.py](python/ramdrone/optimize.py), [inverse.py](python/ramdrone/inverse.py), [sweeps.py](python/ramdrone/sweeps.py) |
| Whole-vehicle | [vehicle.py](python/ramdrone/vehicle.py) |

### 2.2 Notebook hierarchy (`python/notebooks/`)

The notebooks form a directed chain — each tier consumes artefacts and
calibration constants produced by the previous one.

| # | Notebook | Tier focus |
| --- | --- | --- |
| 00 | [00_registry.ipynb](python/notebooks/00_registry.ipynb) | Input registry & provenance check |
| 01 | [01_design_point.ipynb](python/notebooks/01_design_point.ipynb) | Cruise design point + mass sweep |
| 02 | [02_mach_sweep.ipynb](python/notebooks/02_mach_sweep.ipynb) | Drag breakdown vs. Mach |
| 03 | [03_dynamics_sim.ipynb](python/notebooks/03_dynamics_sim.ipynb) | 1-DOF time-domain with PI thrust |
| 04 | [04_thrust_dynamics.ipynb](python/notebooks/04_thrust_dynamics.ipynb) | Thrust transient response |
| 05 | [05_full_physics.ipynb](python/notebooks/05_full_physics.ipynb) | Compressible-flow physics audit |
| 06 | [06_envelope.ipynb](python/notebooks/06_envelope.ipynb) | Feasibility envelope $(M,h)$ |
| 07 | [07_matching.ipynb](python/notebooks/07_matching.ipynb) | Mass-flow / area matching |
| 08 | [08_unified.ipynb](python/notebooks/08_unified.ipynb) | Unified forward model |
| 09 | [09_inverse.ipynb](python/notebooks/09_inverse.ipynb) | Inverse design |
| 10 | [10_optimization.ipynb](python/notebooks/10_optimization.ipynb) | Constrained optimisation |
| 11 | [11_design_space.ipynb](python/notebooks/11_design_space.ipynb) | Pareto sampling |
| 12 | [12_closure.ipynb](python/notebooks/12_closure.ipynb) | Mass / fuel / range closure |
| 13 | [13_geometry_basis.ipynb](python/notebooks/13_geometry_basis.ipynb) | Spline-basis geometry |
| 14 | [14_state_solver.ipynb](python/notebooks/14_state_solver.ipynb) | Levenberg–Marquardt state solver |
| 15 | [15_segments_internals.ipynb](python/notebooks/15_segments_internals.ipynb) | Station-by-station internals |
| 16 | [16_vehicle_system.ipynb](python/notebooks/16_vehicle_system.ipynb) | Whole-vehicle assembly |
| 17 | [17_sweeps_and_regen.ipynb](python/notebooks/17_sweeps_and_regen.ipynb) | Parameter sweep regeneration |
| 18 | [18_tuned_seed_capture_high_mach.ipynb](python/notebooks/18_tuned_seed_capture_high_mach.ipynb) | High-Mach capture seeding |
| 19 | [19_capture_bypass.ipynb](python/notebooks/19_capture_bypass.ipynb) | Bypass / capture trade |
| 20 | [20_anchored_capture_calibration.ipynb](python/notebooks/20_anchored_capture_calibration.ipynb) | Anchored capture model |
| 21 | [21_three_zone_thermal.ipynb](python/notebooks/21_three_zone_thermal.ipynb) | Three-zone thermal model |
| 22 | [22_closure_audit.ipynb](python/notebooks/22_closure_audit.ipynb) | Audited closure residuals |
| 23 | [23_translating_cowl.ipynb](python/notebooks/23_translating_cowl.ipynb) | Translating-cowl actuator |
| 24 | [24_geometry_rebalance.ipynb](python/notebooks/24_geometry_rebalance.ipynb) | Geometry rebalance |
| 25 | [25_tier25_envelope_and_losses.ipynb](python/notebooks/25_tier25_envelope_and_losses.ipynb) | Frozen Tier-25 envelope |
| 26 | [26_cad_layout_and_2d_model.ipynb](python/notebooks/26_cad_layout_and_2d_model.ipynb) | CAD layout + 2-D mould lines |
| 27 | [27_stability_4surface_cp.ipynb](python/notebooks/27_stability_4surface_cp.ipynb) | 4-surface stability / CP / SM |
| 28 | [28_dynamic_envelope.ipynb](python/notebooks/28_dynamic_envelope.ipynb) | Dynamic envelope + short-period |
| 29 | [29_booster_sizing.ipynb](python/notebooks/29_booster_sizing.ipynb) | Solid-booster sizing |
| 30 | [30_trajectory_sweep.ipynb](python/notebooks/30_trajectory_sweep.ipynb) | Trajectory parameter sweep |
| 31 | [31_R_interval_analytic_optimum.ipynb](python/notebooks/31_R_interval_analytic_optimum.ipynb) | Analytic range-interval optimum |

### 2.3 MATLAB / Simulink package (`matlab/`, `matlab/sim/`)

`matlab/` carries the offline analysis chain (`ramdrone_params.m` →
atmosphere → geometry → aero → propulsion → mission) and a programmatic
Simulink builder. `matlab/sim/` extends this to the **Tier-29 actuated 6-DOF
model** with mission management, autopilot, actuators with rate-limit and
first-order lag, fuel-CG migration, sensor models, failure monitor, and
scenario-matrix execution. See [matlab/sim/README.md](matlab/sim/README.md)
for the block-diagram view.

### 2.4 CAD (`cad/`, `cad.py`)

* `cad.py` — minimal annular-inlet ramjet OML builder for FreeCAD's bundled
  Python (`freecadcmd cad.py`).
* `cad/ramdrone_freecad_macro.FCMacro` — full parametric rebuild driven by
  `python/notebooks/mould_lines_v3.csv` and `cad_master_table.csv`, with
  conformal segmented fuel tanks, bleed slots, translating cowl rails, and
  injector ring datums.

---

## 3. Architecture

The MBD philosophy is enforced by funnelling every numerical constant
through a single dataclass / struct, and by giving each layer a *pure*
functional interface:

```
                 ┌────────────────────────────────────────────────┐
                 │   Ram-drone - Core Inputs.csv  +  Registry.csv │
                 └─────────────────────┬──────────────────────────┘
                                       │
                       ┌───────────────┴────────────────┐
                       ▼                                ▼
              ramdrone/params.py              matlab/ramdrone_params.m
                       │                                │
   ┌───────────────────┼────────────────────┐           │
   ▼                   ▼                    ▼           ▼
 atmosphere ─► geometry ─► aerodynamics ─► propulsion ─► mission
                                  ▲
                               capture / inlets / cowl
                                  │
                       engine ◄───┴───► internals / thermal
                                  │
                          stability / dynamics
                                  │
                          state_model / vehicle
                                  │
                 ┌────────────────┴────────────────┐
                 ▼                                 ▼
   Jupyter notebooks (00–31)         Simulink (matlab/sim/*.m → .slx)
```

Cross-platform parity is enforced by the canonical-values memo and by the
notebook regression results in
[python/notebook_regression_results.json](python/notebook_regression_results.json).

---

## 4. Getting Started

### Python

```bash
cd python
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
jupyter lab notebooks/
```

VS Code's Jupyter extension also works — open any `.ipynb` and select the
`.venv` kernel.

### MATLAB

```matlab
cd matlab
run_ramdrone                 % offline analysis + Mach-sweep table + plots
build_ramdrone_simulink      % generates ramdrone_mbd.slx wired to the library
sim('ramdrone_mbd')          % run the layered Simulink model

cd sim
p = ramdrone_params_flat();
assignin('base','p',p);
build_ramjet_simulink_model();    % Tier-29 actuated 6-DOF builder
sim('ramjet_6dof_model','StopTime','30');
```

### CAD

```bash
/Applications/FreeCAD.app/Contents/Resources/bin/freecadcmd cad.py
# or, from inside FreeCAD: open cad/ramdrone_freecad_macro.FCMacro and run
```

---

## 5. Conventions

* **Units.** SI throughout (m, kg, s, N, Pa, K). Angles in radians in code;
  degrees only at human-readable boundaries.
* **Axes.** Body-axis FRD (x-forward, y-right, z-down). Positive $\theta$ is
  nose-up, positive $\alpha$ is velocity tilted toward body +z, and
  $z_{\mathrm{pos}}=-h$. Aerodynamic lift acts in $-z$, hence the $-L$ term
  in $\dot w$.
* **Source of truth.** Numerical constants live *only* in
  [python/ramdrone/params.py](python/ramdrone/params.py) and the mirrored
  [matlab/ramdrone_params.m](matlab/ramdrone_params.m) /
  [matlab/sim/ramdrone_params_flat.m](matlab/sim/ramdrone_params_flat.m).
  All other modules are derivations.
* **Tier numbering.** Notebook prefixes and the canonical-values memo use a
  monotonically increasing *tier* index that records design lock-ins
  (e.g. Tier 18 burn-time descope, Tier 25 propulsion freeze, Tier 27
  4-surface CP, Tier 28 dynamic envelope, Tier 29 actuated 6-DOF).
* **Reproducibility.** Notebook outputs are regression-checked against
  [python/notebook_regression_results.json](python/notebook_regression_results.json);
  parameter overrides for sensitivity studies live in
  [python/overrides.json](python/overrides.json).

---

## 6. Key Results to Date

* **Cruise sustainable** at $M\approx2.3$ with the Tier-31 fuel sizing and
  corrected aerodynamic coefficients (`Cd0 = 0.06`, `k_wave = 0.022`).
* **Endurance** peaks at $m_{\mathrm{fuel}}\approx12.0$ kg
  ($t_{\mathrm{end}}\approx324$ s); heavier fuel loads trigger
  $\gamma$-runaway with current autopilot gains.
* **Passive short-period damping** is insufficient ($\zeta_{sp}\in[0.07,0.22]$);
  a $q\rightarrow\delta_e$ flight-control loop is the documented closure
  path (Tier 28 verdict).
* **Inlet–shock coupling** is low across the envelope
  ($f_{\mathrm{shock}}\in[116,716]$ Hz vs. $f_{sp}\in[0.6,4.4]$ Hz).
* **Control authority** ($\delta_e=\pm15^\circ$, $\eta_c=0.6$) clears the
  $1.5\times$ inlet-upset moment criterion across the envelope (Tier 27).

---

## 7. Repository Memory

Engineering decisions, parameter freezes, and rebuild logs are stored in
repository-scoped memory under `/memories/repo/`:

* `ramdrone_canonical_values.md` — locked numerical values and tier history.
* `cad_macro_rebuild_2026-04-30.md` — CAD rebuild rationale and known issues.

These files are the authoritative record of *why* a number is what it is;
the code is the authoritative record of *what* the number is.

---

## 8. Citation

If this repository is used in academic or technical work, please cite it as:

> *RAMDRONE — Air-Breathing Ramjet UAV Model-Based Design Repository.*
> Internal research codebase, 2024–2026.
