function p = ramdrone_params()
%RAMDRONE_PARAMS  Foundational parameters for the ram-drone vehicle.
%   Returns a struct of all inputs used by the geometry, aerodynamic,
%   propulsion, and mission models. Mirrors "Ram-drone - Core Inputs.csv".

% ---------- Mission ----------
p.mission.mass_kg          = 50;
p.mission.cruise_mach      = 1.2;
p.mission.cruise_alt_m     = 8000;
p.mission.range_km         = 150;
p.mission.endurance_min    = 10;
p.mission.launch_method    = "Ground-assisted / boosted";
p.mission.fuel_fraction    = [0.30 0.40];   % min, max

% ---------- Atmosphere (at cruise altitude; from CSV) ----------
p.atmo.rho_kgpm3           = 0.525;
p.atmo.a_mps               = 308;
p.atmo.mu_kgpms            = 1.5e-5;
p.atmo.p_ambient_Pa        = 36000;

% ---------- Geometry ----------
p.geom.L_total_m           = 1.80;
p.geom.D_max_m             = 0.25;
p.geom.D_cyl_m             = 0.182;
p.geom.L_cyl_m             = 0.50;
p.geom.L_nose_m            = 0.32;
p.geom.L_inlet_m           = 0.43;
p.geom.L_nozzle_m          = 0.55;
p.geom.L_spike_m           = 0.38;
p.geom.R_nose_m            = 0.125;
p.geom.R_base_m            = 0.05;
p.geom.R1_inlet_m          = 0.125;
p.geom.R2_inlet_m          = 0.091;
p.geom.R1_nozzle_m         = 0.0625;
p.geom.R2_nozzle_m         = 0.125;

% ---------- Aerodynamics (baseline / coefficients) ----------
p.aero.Cd_baseline         = 0.15;        % flat number from CSV
p.aero.A_frontal_m2        = 0.02;        % CSV "Frontal area"
p.aero.A_ref_m2            = 0.038;       % used in Mach-sweep table
p.aero.Cd_wave             = 0.05975308642;
p.aero.dCd_max             = 0.03055555556;
p.aero.transonic_k         = 0.14;
p.aero.transonic_alpha     = 0.5;
p.aero.A_smooth_ratio      = 0.7;
p.aero.p_exit_Pa           = 36000;

% ---------- Propulsion ----------
p.prop.SFC_kg_per_Nhr      = 1.5;         % 1.2 - 2.0 acceptable

% ---------- Constants ----------
p.const.g_mps2             = 9.81;

end
