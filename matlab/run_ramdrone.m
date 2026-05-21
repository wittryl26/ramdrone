%% RUN_RAMDRONE  Top-level driver: design point + Mach sweep table.
%   Reproduces the "Core Inputs", geometry, and Mach-sweep portions of
%   "Ram-drone - Core Inputs.csv" using the model-based-design library.

clear; clc;

p   = ramdrone_params();
m   = mission_model(p);

fprintf('--- Cruise Design Point (M = %.2f, h = %.0f m) ---\n', ...
        p.mission.cruise_mach, p.mission.cruise_alt_m);
fprintf('Velocity         : %8.2f m/s\n',  m.V_mps);
fprintf('Drag (Cd*A)      : %8.2f N\n',    m.drag_N);
fprintf('Weight           : %8.2f N\n',    m.weight_N);
fprintf('T/W required     : %8.4f\n',      m.TW_required);
fprintf('Power required   : %8.2f kW\n',   m.power_kW);
fprintf('Fuel flow        : %8.2f kg/hr\n',m.mfuel_kg_per_hr);
fprintf('Fuel @ %.0f min   : %8.2f kg (%.1f%% of vehicle)\n', ...
        p.mission.endurance_min, m.fuel_burn_kg, ...
        100*m.fuel_burn_kg/p.mission.mass_kg);

%% --- Mach sweep ---
M_sweep = [0.3 0.5 0.7 0.9 1.0 1.1 1.3 1.5 1.8 2.0]';
atm     = atmosphere_model(p.mission.cruise_alt_m, p);
aero    = aerodynamics_model(M_sweep, atm, p);
prop    = propulsion_model(aero.D_N, aero.V_mps, p);

T = table(aero.M, aero.V_mps, aero.rho_kgpm3, aero.Re, aero.Cf, ...
          aero.Cd_friction, aero.Cd_wave, aero.Cd_base, ...
          aero.Cd_transonic, aero.Cd_total, aero.D_N, ...
          prop.T_required_N, prop.P_required_W, ...
    'VariableNames', {'Mach','V_mps','rho','Re','Cf','Cd_fric', ...
                      'Cd_wave','Cd_base','Cd_trans','Cd_total', ...
                      'Drag_N','Thrust_N','Power_W'});
disp(' ');
disp(T);

%% --- Plots ---
figure('Name','Ram-drone Mach Sweep');
subplot(2,2,1); plot(M_sweep, aero.Cd_total, '-o'); grid on
xlabel('Mach'); ylabel('C_d total'); title('Drag coefficient');

subplot(2,2,2); plot(M_sweep, aero.D_N, '-o'); grid on
xlabel('Mach'); ylabel('Drag (N)'); title('Drag force');

subplot(2,2,3); plot(M_sweep, prop.P_required_kW, '-o'); grid on
xlabel('Mach'); ylabel('Power (kW)'); title('Required power');

subplot(2,2,4); plot(M_sweep, prop.mfuel_kg_per_hr, '-o'); grid on
xlabel('Mach'); ylabel('Fuel flow (kg/hr)'); title('Fuel burn');
