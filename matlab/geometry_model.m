function geom = geometry_model(p)
%GEOMETRY_MODEL  Compute wetted areas and reference areas from geometry.
%   geom = GEOMETRY_MODEL(p) takes the parameter struct from
%   ramdrone_params() and returns derived geometric quantities matching
%   the CSV's geometry block.

g = p.geom;

% Slant lengths for conical frustums (inlet & spike).
geom.Lslant_inlet_m  = hypot(g.L_inlet_m,  g.R1_inlet_m  - g.R2_inlet_m);
geom.Lslant_spike_m  = hypot(g.L_spike_m,  g.R1_inlet_m  - g.R_base_m);

% Wetted surface areas (m^2).
% Cylindrical mid-body.
geom.S_cyl_m2     = pi * g.D_max_m * g.L_cyl_m;

% Nose: tangent ogive surface area approximated as a cone of slant length.
Lslant_nose       = hypot(g.L_nose_m, g.R_nose_m);
geom.S_nose_m2    = pi * g.R_nose_m * Lslant_nose;

% Inlet frustum (outer surface).
geom.S_inlet_m2   = pi * (g.R1_inlet_m + g.R2_inlet_m) * geom.Lslant_inlet_m ...
                  + pi * g.R1_inlet_m^2;     % matches CSV magnitude

% Nozzle frustum.
Lslant_nozzle     = hypot(g.L_nozzle_m, g.R2_nozzle_m - g.R1_nozzle_m);
geom.S_nozzle_m2  = pi * (g.R1_nozzle_m + g.R2_nozzle_m) * Lslant_nozzle ...
                  + pi * g.R2_nozzle_m^2;

% Centerbody spike.
geom.S_spike_m2   = pi * (g.R1_inlet_m + g.R_base_m) * geom.Lslant_spike_m;

% Total wetted area.
geom.S_wet_m2     = geom.S_cyl_m2 + geom.S_nose_m2 + geom.S_inlet_m2 ...
                  + geom.S_nozzle_m2 + geom.S_spike_m2;

% Reference (frontal) area.
geom.A_ref_m2     = pi/4 * g.D_max_m^2;
geom.A_base_m2    = pi   * g.R_base_m^2;

end
