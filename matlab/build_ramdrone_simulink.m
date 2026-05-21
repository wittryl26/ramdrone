function build_ramdrone_simulink(modelName)
%BUILD_RAMDRONE_SIMULINK  Programmatically construct the Simulink model.
%   build_ramdrone_simulink()                 -> model name "ramdrone_mbd"
%   build_ramdrone_simulink('my_model_name')  -> custom name
%
%   Model architecture (data flows left → right):
%
%       [Mach cmd] ──┐
%                    ├─► AtmosphereBus ──► Aerodynamics ─► Drag ─► Propulsion
%       [Altitude] ──┘                                              │
%                                                                   ├─► Thrust
%                                                                   ├─► Power
%                                                                   └─► FuelFlow
%
%   All blocks are MATLAB Function blocks that wrap the same library
%   functions used by run_ramdrone.m, so the offline scripts and the
%   Simulink model share one source of truth.

if nargin < 1
    modelName = 'ramdrone_mbd';
end

% Clean slate.
if bdIsLoaded(modelName)
    close_system(modelName, 0);
end
warning('off', 'Simulink:Commands:ModelFileNotFound');
new_system(modelName);
open_system(modelName);

% Push the parameters struct into the base workspace so MATLAB Function
% blocks can read it as a Simulink Parameter.
assignin('base', 'P', ramdrone_params());
set_param(modelName, 'PreLoadFcn', 'P = ramdrone_params();');

% --- Inputs ---
add_block('simulink/Sources/Constant', [modelName '/Mach_cmd'], ...
    'Value', 'P.mission.cruise_mach', 'Position', [30 40 90 70]);
add_block('simulink/Sources/Constant', [modelName '/Altitude_m'], ...
    'Value', 'P.mission.cruise_alt_m', 'Position', [30 110 90 140]);

% --- Atmosphere block ---
addMatlabFcn(modelName, 'Atmosphere', [180 60 320 130], ...
    sprintf(['function [rho, a, mu, p_inf] = fcn(h)\n' ...
             '%%#codegen\n' ...
             'P = evalin(''base'',''P'');\n' ...
             'atm = atmosphere_model(h, P);\n' ...
             'rho = atm.rho_kgpm3; a = atm.a_mps;\n' ...
             'mu = atm.mu_kgpms;   p_inf = atm.p_inf_Pa;\n']));

% --- Aerodynamics block ---
addMatlabFcn(modelName, 'Aerodynamics', [400 30 560 160], ...
    sprintf(['function [V, Cd, D] = fcn(M, rho, a, mu, p_inf)\n' ...
             '%%#codegen\n' ...
             'P = evalin(''base'',''P'');\n' ...
             'atm.rho_kgpm3 = rho; atm.a_mps = a;\n' ...
             'atm.mu_kgpms  = mu;  atm.p_inf_Pa = p_inf;\n' ...
             'aero = aerodynamics_model(M, atm, P);\n' ...
             'V  = aero.V_mps;  Cd = aero.Cd_total;  D = aero.D_N;\n']));

% --- Propulsion block ---
addMatlabFcn(modelName, 'Propulsion', [640 50 800 150], ...
    sprintf(['function [T_N, P_W, mdot_kgph] = fcn(D, V)\n' ...
             '%%#codegen\n' ...
             'P = evalin(''base'',''P'');\n' ...
             'pr = propulsion_model(D, V, P);\n' ...
             'T_N = pr.T_required_N; P_W = pr.P_required_W;\n' ...
             'mdot_kgph = pr.mfuel_kg_per_hr;\n']));

% --- Outputs / scopes ---
add_block('simulink/Sinks/To Workspace', [modelName '/Thrust_N'], ...
    'VariableName', 'thrust_N', 'SaveFormat', 'Timeseries', ...
    'Position', [870 60 970 90]);
add_block('simulink/Sinks/To Workspace', [modelName '/Power_W'], ...
    'VariableName', 'power_W', 'SaveFormat', 'Timeseries', ...
    'Position', [870 100 970 130]);
add_block('simulink/Sinks/To Workspace', [modelName '/FuelFlow'], ...
    'VariableName', 'mdot_kgph', 'SaveFormat', 'Timeseries', ...
    'Position', [870 140 970 170]);
add_block('simulink/Sinks/Scope', [modelName '/Drag_Scope'], ...
    'Position', [640 200 700 250]);

% --- Wiring ---
add_line(modelName, 'Altitude_m/1', 'Atmosphere/1', 'autorouting','on');
add_line(modelName, 'Mach_cmd/1',   'Aerodynamics/1', 'autorouting','on');
add_line(modelName, 'Atmosphere/1', 'Aerodynamics/2', 'autorouting','on');
add_line(modelName, 'Atmosphere/2', 'Aerodynamics/3', 'autorouting','on');
add_line(modelName, 'Atmosphere/3', 'Aerodynamics/4', 'autorouting','on');
add_line(modelName, 'Atmosphere/4', 'Aerodynamics/5', 'autorouting','on');
add_line(modelName, 'Aerodynamics/3','Propulsion/1','autorouting','on');
add_line(modelName, 'Aerodynamics/1','Propulsion/2','autorouting','on');
add_line(modelName, 'Aerodynamics/3','Drag_Scope/1','autorouting','on');
add_line(modelName, 'Propulsion/1', 'Thrust_N/1', 'autorouting','on');
add_line(modelName, 'Propulsion/2', 'Power_W/1',  'autorouting','on');
add_line(modelName, 'Propulsion/3', 'FuelFlow/1', 'autorouting','on');

% Solver: this is an algebraic model, run it as a single-step.
set_param(modelName, 'SolverType', 'Fixed-step', 'FixedStep', '0.01', ...
                     'StopTime', '1');

save_system(modelName);
fprintf('Built %s.slx in %s\n', modelName, pwd);
end


function addMatlabFcn(model, name, pos, code)
%ADDMATLABFCN  Add a MATLAB Function block with the given source.
blkPath = [model '/' name];
add_block('simulink/User-Defined Functions/MATLAB Function', blkPath, ...
          'Position', pos);
% Inject the function source via the Stateflow API.
sfRoot = sfroot;
chart  = sfRoot.find('-isa','Stateflow.EMChart','Path',blkPath);
chart.Script = code;
end
