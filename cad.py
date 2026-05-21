"""Ramjet CAD model builder with annular inlet architecture.

Run with FreeCAD's bundled Python, e.g.:
    /Applications/FreeCAD.app/Contents/Resources/bin/freecadcmd cad.py

Outputs (next to this script):
    ramjet.FCStd  - native FreeCAD document
    ramjet.step   - STEP export of assembled solids
"""

import os
from math import pi

import FreeCAD as App
import Part

# =========================
# PARAMETERS (MM)
# =========================
L_total = 1800.0

L_nose = 320.0
L_inlet = 430.0
L_combustor = 500.0
L_nozzle = 550.0

R_outer_max = 155.0
R_outer_exit = 135.0

# Annular inlet geometry.
R_cowl_inner = 140.0         # inner cowl lip radius at inlet plane
R_spike = 58.0               # centerbody radius at inlet lip plane

# Annular flow duct (air passage) radii.
R_flow_outer_diff_exit = 116.0
R_flow_outer_comb = 108.0
R_flow_outer_throat = 78.0
R_flow_outer_exit = 122.0

R_flow_inner_diff_exit = 64.0
R_flow_inner_comb = 54.0
R_flow_inner_throat = 35.0
R_flow_inner_exit = 24.0

# =========================
# DERIVED STATIONS
# =========================
X_LIP = L_nose
X_DIFF_EXIT = L_nose + L_inlet
X_COMB_EXIT = L_nose + L_inlet + L_combustor
X_END = L_total


def annular_capture_area_m2():
    return (pi * (R_cowl_inner ** 2 - R_spike ** 2)) / 1_000_000.0


# =========================
# DOCUMENT
# =========================
doc = App.newDocument("Ramjet")


# =========================
# HELPERS
# =========================
def revolve_solid(points, name):
    """Revolve a closed profile in XZ about X axis to create a solid."""
    pts = [App.Vector(x, 0.0, r) for x, r in points]
    wire = Part.makePolygon(pts + [pts[0]])
    face = Part.Face(wire)
    solid = face.revolve(App.Vector(0, 0, 0), App.Vector(1, 0, 0), 360)
    obj = doc.addObject("Part::Feature", name)
    obj.Shape = solid
    return solid, obj


def revolve_annulus(outer_points, inner_points, name):
    """Revolve an annular cross-section polygon to create duct volume."""
    polygon = list(outer_points) + list(reversed(inner_points))
    return revolve_solid(polygon, name)


def add_axial_cylinder(name, radius, x0, x1):
    """Add a component cylinder aligned with +X (for packaging visibility)."""
    length = max(0.0, x1 - x0)
    solid = Part.makeCylinder(radius, length, App.Vector(x0, 0.0, 0.0), App.Vector(1, 0, 0))
    obj = doc.addObject("Part::Feature", name)
    obj.Shape = solid
    return obj


# =========================
# INLET SUMMARY (FAST, NO EXTERNAL MODEL IMPORTS)
# =========================
print("=== ANNULAR INLET GEOMETRY ===")
print(f"A_capture_available = {annular_capture_area_m2():.6f} m^2")


# =========================
# 1) OUTER MOLD LINE (FOREBODY + COWL + AFT BODY)
# =========================
outer_profile = [
    (0.0, 0.0),
    (80.0, 20.0),
    (160.0, 60.0),
    (X_LIP, R_outer_max),
    (X_DIFF_EXIT, R_outer_max),
    (X_COMB_EXIT, R_outer_max),
    (X_END, R_outer_exit),
    (X_END, 0.0),
]
outer_solid, outer_obj = revolve_solid(outer_profile, "OuterMold")


# =========================
# 2) CENTERBODY / SPIKE
# =========================
spike_profile = [
    (0.0, 0.0),
    (120.0, 22.0),
    (X_LIP, R_spike),
    (X_DIFF_EXIT, R_flow_inner_diff_exit),
    (X_COMB_EXIT, R_flow_inner_throat),
    (X_END, R_flow_inner_exit),
    (X_END, 0.0),
]
spike_solid, spike_obj = revolve_solid(spike_profile, "CenterbodySpike")


# =========================
# 3) ANNULAR DIFFUSER/DUCT AIR VOLUME
# =========================
flow_outer = [
    (X_LIP, R_cowl_inner),
    (X_DIFF_EXIT, R_flow_outer_diff_exit),
    (X_COMB_EXIT - 120.0, R_flow_outer_comb),
    (X_COMB_EXIT, R_flow_outer_throat),
    (X_END, R_flow_outer_exit),
]
flow_inner = [
    (X_LIP, R_spike),
    (X_DIFF_EXIT, R_flow_inner_diff_exit),
    (X_COMB_EXIT - 120.0, R_flow_inner_comb),
    (X_COMB_EXIT, R_flow_inner_throat),
    (X_END, R_flow_inner_exit),
]
flow_duct_solid, flow_duct_obj = revolve_annulus(flow_outer, flow_inner, "AnnularFlowDuct")


# =========================
# 4) STRUCTURAL HULL = OUTER MOLD - ANNULAR DUCT
# =========================
hull_solid = outer_solid.cut(flow_duct_solid)
hull_obj = doc.addObject("Part::Feature", "StructuralHull")
hull_obj.Shape = hull_solid


# =========================
# 5) INTERNAL PAYLOAD PACKAGING (OUT OF INLET PATH)
# =========================
# Keep internals inside centerbody/aft body and aft of inlet lip so they do
# not sit in the direct annular inlet streamtube.
avionics_obj = add_axial_cylinder("AvionicsBay", 16.0, X_DIFF_EXIT + 40.0, X_DIFF_EXIT + 170.0)
battery_obj = add_axial_cylinder("BatteryPack", 18.0, X_DIFF_EXIT + 180.0, X_DIFF_EXIT + 320.0)
fuel_obj = add_axial_cylinder("FuelTankCore", 20.0, X_DIFF_EXIT + 330.0, X_DIFF_EXIT + 560.0)


# =========================
# 6) FIN GEOMETRY (ONE FIN)
# =========================
fin_thickness = 3.0

p1 = App.Vector(1400.0, 0.0, R_outer_max)
p2 = App.Vector(1650.0, 0.0, R_outer_max + 90.0)
p3 = App.Vector(1800.0, 0.0, R_outer_max + 40.0)
p4 = App.Vector(1450.0, 0.0, R_outer_max)

fin_wire = Part.makePolygon([p1, p2, p3, p4, p1])
fin_face = Part.Face(fin_wire)
fin_solid = fin_face.extrude(App.Vector(0.0, fin_thickness, 0.0))
fin_solid.translate(App.Vector(0.0, -fin_thickness / 2.0, 0.0))


# =========================
# 7) FIN ARRAY (4X CRUCIFORM)
# =========================
fin_objs = []
for i in range(4):
    fin = fin_solid.copy()
    fin.rotate(App.Vector(0, 0, 0), App.Vector(1, 0, 0), i * 90.0)
    obj = doc.addObject("Part::Feature", f"Fin_{i}")
    obj.Shape = fin
    fin_objs.append(obj)


# =========================
# FINALIZE
# =========================
doc.recompute()

out_dir = os.path.dirname(os.path.abspath(__file__))
fcstd_path = os.path.join(out_dir, "ramjet.FCStd")
step_path = os.path.join(out_dir, "ramjet.step")

doc.saveAs(fcstd_path)
Part.export(
    [hull_obj, spike_obj, flow_duct_obj, avionics_obj, battery_obj, fuel_obj] + fin_objs,
    step_path,
)

print(f"Saved:         {fcstd_path}")
print(f"Exported STEP: {step_path}")
