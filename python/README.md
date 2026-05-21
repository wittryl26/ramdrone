# Ram-drone — Python MBD package

Conversion of `Ram-drone - Core Inputs.csv` into a layered model-based-design
package using **Python + Jupyter** (no MATLAB required).

## Layout

```
python/
  ramdrone/                  Library — single source of truth
    params.py                Inputs (dataclass struct, mirrors the CSV)
    atmosphere.py            Atmospheric model (CSV @ 8 km, ISA elsewhere)
    geometry.py              Wetted areas, slant lengths, A_ref
    aerodynamics.py          Cd_friction + Cd_wave + Cd_base + Cd_transonic
    propulsion.py            Thrust → power → fuel flow via SFC
    mission.py               Cruise design point
  notebooks/
    01_design_point.ipynb    Cruise design point + geometry + mass sweep
    02_mach_sweep.ipynb      Full Mach sweep + drag-breakdown plots + CSV export
    03_dynamics_sim.ipynb    1-DOF time-domain sim with PI thrust controller
  requirements.txt
```

## Setup

```bash
cd python
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
jupyter lab notebooks/
```

VS Code's Jupyter extension also works — open any `.ipynb` and pick the
`.venv` kernel.

## Architecture

```
params ──► atmosphere ──► aerodynamics ──► propulsion ──► mission
                              ▲
                          geometry
```

Notebooks import from the library (`from ramdrone import ...`), so changing
a coefficient in `ramdrone/params.py` propagates everywhere — the central
goal of model-based design.

## Mapping back to the CSV

| CSV section | Library |
| --- | --- |
| Core Mission Inputs | `params.Mission` |
| Atmosphere | `params.Atmo`, `atmosphere_model` |
| Geometry block | `params.Geom`, `geometry_model` (S_wet, A_ref, slant lengths) |
| Cd_* + transonic bump | `aerodynamics_model` |
| Required thrust / power / SFC / fuel | `mission_model` + `propulsion_model` |
| Mach sweep table | `notebooks/02_mach_sweep.ipynb` |

`Cd_base` (CSV had `#ERROR!`) is now computed from `(p_exit − p_∞)/q · A_base/A_ref`
and defaults to 0 because `p_exit = p_ambient` at the design point.
