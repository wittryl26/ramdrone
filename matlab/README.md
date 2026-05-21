# Ram-drone — MATLAB / Model-Based Design package

Conversion of `Ram-drone - Core Inputs.csv` into a layered MBD package.

## Files

| File | Role |
| --- | --- |
| [matlab/ramdrone_params.m](matlab/ramdrone_params.m) | Single source of truth for all inputs (mission, atmosphere, geometry, aero, propulsion). |
| [matlab/atmosphere_model.m](matlab/atmosphere_model.m) | Atmospheric properties (CSV constants near 8 km, ISA elsewhere). |
| [matlab/geometry_model.m](matlab/geometry_model.m) | Wetted areas, slant lengths, reference areas. |
| [matlab/aerodynamics_model.m](matlab/aerodynamics_model.m) | `Cd_friction + Cd_wave + Cd_base + Cd_transonic` over a Mach vector. |
| [matlab/propulsion_model.m](matlab/propulsion_model.m) | Thrust → power → fuel flow via SFC. |
| [matlab/mission_model.m](matlab/mission_model.m) | Cruise design point (matches CSV "Required thrust / power / fuel"). |
| [matlab/run_ramdrone.m](matlab/run_ramdrone.m) | Driver: prints design point, regenerates the Mach-sweep table, plots. |
| [matlab/build_ramdrone_simulink.m](matlab/build_ramdrone_simulink.m) | Programmatically builds `ramdrone_mbd.slx`. |

## Usage

```matlab
cd matlab
run_ramdrone                 % offline analysis + Mach-sweep table + plots
build_ramdrone_simulink      % creates ramdrone_mbd.slx wired to the same library
sim('ramdrone_mbd')          % run the Simulink model
```

## Architecture

```
ramdrone_params  ──►  atmosphere_model ──►  aerodynamics_model ──►  propulsion_model ──►  mission_model
                          (MATLAB Function blocks wrap each layer in Simulink)
```

The Simulink model and the offline scripts call the **same** library
functions, so changing a coefficient in `ramdrone_params.m` immediately
propagates to both flows — the central goal of model-based design.

## Mapping back to the CSV

* "Core Mission Inputs" → `p.mission.*`
* "Atmosphere" → `p.atmo.*` and `atmosphere_model`
* Geometry block → `p.geom.*` and `geometry_model` (S_wet, A_ref, slant lengths)
* `Cd_*` block + "ΔCd_max·exp(...)" transonic bump → `aerodynamics_model`
* "Required thrust / power / SFC / fuel" → `mission_model` + `propulsion_model`
* Mach sweep table → `run_ramdrone.m` (printed as a MATLAB `table`)

`Cd_base` was `#ERROR!` in the CSV; it is now computed from
`(p_exit − p_∞) / q · A_base/A_ref` (zero by default since the CSV sets
`p_exit = p_ambient`).
