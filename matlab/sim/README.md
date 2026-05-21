# RAMDRONE Simulink — Tier-29 actuated 6-DOF model

## Files

### Plant / propulsion
| File | Purpose |
|---|---|
| `ramdrone_params_flat.m` | Returns `p` struct (all canonical Tier-29 values) |
| `atmosphere.m`, `mach.m`, `alpha_from_uw.m` | Helpers |
| `capture_model.m`, `spillage_frac.m`, `spillage_drag.m` | Inlet |
| `throat_model.m`, `combustor_model.m`, `nozzle_model.m` | Engine internals |
| `thrust_model.m` | Net thrust (now takes `mdot_engine` as input — single source of truth) |
| `aero_model.m`, `moment_model.m` | Forces & pitch |
| `trim_model.m` | Closed-form (α_trim, δ_trim) — debug only |

### Control / mission
| File | Purpose |
|---|---|
| `autopilot_law.m` | δe_cmd = K_θ·(θ_cmd − θ) − K_q·q  (saturation in actuator) |
| `mission_manager.m` | Time-based phase schedule → θ_cmd, throttle_cmd, ξ_use_schedule |
| `xi_schedule.m` | Open-loop ξ(M) cowl schedule |
| `cowl_command.m` | Blends full-open with `xi_schedule` based on phase |
| `control_law.m` | Legacy PD pitch (kept for `vehicle_model.m` standalone tests) |

### Simulators
| File | Purpose |
|---|---|
| `vehicle_model.m` | Self-contained plant (autopilot inside) — for command-line sanity tests |
| `vehicle_plant.m` | **Simulink plant.** External commands (δe, ξ, throttle, m, x_cg) |
| `fuel_mass_to_cg.m` | Maps integrated `mdot_fuel` → instantaneous mass + CG |
| `sensor_passthrough.m` | Ideal sensor (swap in noise/lag externally in Simulink) |
| `make_vehicle_bus.m` | Creates the `VehicleBus` Simulink.Bus object for `y` |
| `build_ramjet_simulink_model.m` | **Programmatically builds the full Simulink model** |

## Architecture (built by `build_ramjet_simulink_model`)

```
[Mission Manager] -theta_cmd--------> [Autopilot] -de_cmd-> [Elevator Actuator] -de--+
        |  -throttle_cmd-------------------------------> [Throttle Actuator] -thr-+
        |  -xi_use_schedule-> [Cowl Command] -xi_cmd--> [Cowl Actuator] -------xi-+
        |                                                                          v
        |                                              .-> [Vehicle Plant] -xdot->[INT]-x-+
        |                                              |    (vehicle_plant.m)             |
        |     .------------------[Sensor Package]<-----+    y bus, mdot_fuel               |
        |     v                                        |                                   |
        +-M, h <--------------------------------------[Sensor Package]<--------------------+
                                                       ^
                       [Fuel System]  m_inst, x_cg ----+
                       INT(mdot_fuel) -> fuel_mass_to_cg
```

Each actuator subsystem is **rate-limit → (saturation) → 1st-order lag** so that
servo dynamics and fuel-valve lag actually appear in the simulation.

## Quick start

```matlab
% from /Users/ryland/ramjet/matlab/sim
addpath(pwd);
p = ramdrone_params_flat();
assignin('base','p',p);
build_ramjet_simulink_model();         % builds ramjet_6dof_model.slx
% In each MATLAB Function block: open it once, Edit Data, set `p` Scope=Parameter
% (the build helper uses evalin('base','p') so any tweaks in `p` take effect immediately).
sim('ramjet_6dof_model','StopTime','30');
```

## Sign convention

Body-axis FRD (x-fwd, y-right, z-down). +α means velocity tilted toward body
+z. +θ is nose-up. zpos = −altitude. Aero `L` is positive in −z, hence the
`−L` term in `wdot`.

## Known closure points

- δe_max = 15° (Tier-27 control authority margin)
- Autopilot gains `K_θ=4.0, K_q=0.6` are placeholder targets for ζ_sp ≈ 0.5
  per Tier-28 verdict — re-tune with eigenvalue analysis when ready.
- Throttle gates `p.f` (fuel/air ratio) inside `vehicle_plant.m`; combustion
  efficiency is unchanged.
- Fuel CG migration: tank centroid `p.fuel.x_tank_m = 1.150 m`; dry CG
  `p.fuel.x_cg_dry_m = 0.828 m`. As fuel burns, CG moves forward.
