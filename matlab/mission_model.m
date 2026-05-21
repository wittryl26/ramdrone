function mission = mission_model(p)
%MISSION_MODEL  Top-level mission performance at the cruise design point.
%   mission = MISSION_MODEL(p) reproduces the "Core Mission Inputs" /
%   "Required thrust" / "Required power" / "Fuel flow" blocks from the CSV.

atm  = atmosphere_model(p.mission.cruise_alt_m, p);
geom = geometry_model(p);

V    = p.mission.cruise_mach * atm.a_mps;
q    = 0.5 * atm.rho_kgpm3 * V^2;

% CSV uses the simple Cd*A formulation for the headline drag number.
D    = q * p.aero.Cd_baseline * p.aero.A_frontal_m2;
W    = p.mission.mass_kg * p.const.g_mps2;

prop = propulsion_model(D, V, p);
endurance_hr = p.mission.endurance_min / 60;

mission.atm                 = atm;
mission.geom                = geom;
mission.V_mps               = V;
mission.q_Pa                = q;
mission.drag_N              = D;
mission.cruise_thrust_N     = D;
mission.weight_N            = W;
mission.TW_required         = D / W;
mission.power_kW            = prop.P_required_kW;
mission.mfuel_kg_per_hr     = prop.mfuel_kg_per_hr;
mission.fuel_burn_kg        = prop.mfuel_kg_per_hr * endurance_hr;
mission.fuel_fraction_used  = mission.fuel_burn_kg / p.mission.mass_kg;

end
