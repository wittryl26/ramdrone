function build_ramjet_simulink_model(modelName)
%BUILD_RAMJET_SIMULINK_MODEL  Programmatically build the Tier-32 ramjet
%   Simulink model with Flight Computer / Autopilot / Actuators / Sensors /
%   Fuel / Ignition / Failure / Power subsystems / Vehicle Plant.
%
%   Architecture:
%
%     [Flight Computer] -- mode, theta_cmd, throttle_cmd, xi_cmd, ignition_cmd -->
%     [Autopilot]       <-- theta_meas, q_meas
%     [Actuators (3)]   -- delta_e, xi, throttle  (rate-limit + sat + lag)
%     [Vehicle Plant]   -- xdot, y(bus), mdot_fuel
%     [Integrator]      -- state x
%     [Sensor Package]  -- measurements (back to autopilot/mission)
%     [Fuel System]     <-- mdot_fuel,  --> m_inst, x_cg_inst (-> plant)
%
%   Usage:
%       p = ramdrone_params_flat();
%       assignin('base','p',p);
%       build_ramjet_simulink_model();
%       sim('ramjet_6dof_model','StopTime','30');

    if nargin < 1, modelName = 'ramjet_6dof_model'; end

    % Refresh `p` in base from the canonical flat-params function.
    p = ramdrone_params_flat();
    assignin('base', 'p', p);

    if bdIsLoaded(modelName), close_system(modelName, 0); end
    new_system(modelName);
    open_system(modelName);

    % ===== top-level subsystems ==========================================
    add_block('built-in/SubSystem',   [modelName '/Flight Computer'],    'Position',[ 50  40  250 260]);
    add_block('built-in/SubSystem',   [modelName '/Autopilot'],          'Position',[280  60  420 140]);
    add_block('built-in/SubSystem',   [modelName '/Elevator Actuator'],  'Position',[520  50  670 120]);
    add_block('built-in/SubSystem',   [modelName '/Cowl Actuator'],      'Position',[520 150  670 220]);
    add_block('built-in/SubSystem',   [modelName '/Throttle Actuator'],  'Position',[520 250  670 320]);
    add_block('built-in/SubSystem',   [modelName '/Vehicle Plant'],      'Position',[780  60  970 280]);
    add_block('built-in/SubSystem',   [modelName '/Sensor Package'],     'Position',[780 320  970 500]);
    add_block('built-in/SubSystem',   [modelName '/Fuel System'],        'Position',[1010 40 1190 240]);
    add_block('built-in/SubSystem',   [modelName '/Ignition Subsystem'], 'Position',[1010 280 1190 430]);
    add_block('built-in/SubSystem',   [modelName '/Failure Monitor'],    'Position',[1010 450 1190 620]);
    add_block('built-in/SubSystem',   [modelName '/Power Bus'],          'Position',[1220 280 1400 430]);
    add_block('simulink/Sinks/Scope', [modelName '/Telemetry'],          'Position',[1240 80 1290 160]);
    add_block('simulink/Sinks/To File', [modelName '/y_log'],            'Position',[1240 200 1300 240], ...
              'Filename','y_log.mat','MatrixName','y_log','SaveFormat','Array');

    % ===== Flight Computer ===============================================
    buildFlightComputer([modelName '/Flight Computer']);
    buildAutopilot     ([modelName '/Autopilot'], p);
    buildActuator      ([modelName '/Elevator Actuator'], ...
                        num2str(p.act_elev.rate_lim_radps,'%.6g'), ...
                        num2str(p.act_elev.tau_s,'%.6g'), ...
                        num2str(p.delta_e_max,'%.6g'), 0.0, num2str(p.power.elev_servo_w_max,'%.6g'));
    buildActuator      ([modelName '/Cowl Actuator'], ...
                        num2str(p.act_cowl.rate_lim,'%.6g'), ...
                        num2str(p.act_cowl.tau_s,'%.6g'), '', 1.0, num2str(p.power.cowl_servo_w_max,'%.6g'));
    buildActuator      ([modelName '/Throttle Actuator'], ...
                        num2str(p.act_thr.rate_lim,'%.6g'), ...
                        num2str(p.act_thr.tau_s,'%.6g'), '', 0.0, num2str(p.power.thr_servo_w_max,'%.6g'));
    buildVehiclePlant  ([modelName '/Vehicle Plant']);
    buildSensorPackage ([modelName '/Sensor Package']);
    buildFuelSystem    ([modelName '/Fuel System'], p);
    buildIgnitionSubsystem([modelName '/Ignition Subsystem']);
    buildFailureMonitor([modelName '/Failure Monitor']);
    buildPowerBus      ([modelName '/Power Bus']);

    % ===== top-level wiring ==============================================
    L = @(s,d) add_line(modelName, s, d, 'autorouting','on');

    % Break algebraic loops for status feedback to Flight Computer using
    % continuous lags (implicit-solver friendly vs. discrete events).
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/IgnLag'], ...
              'Position',[940 540 990 570], 'Numerator','[1]', 'Denominator','[0.05 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/AbortLag'], ...
              'Position',[1210 540 1260 570], 'Numerator','[1]', 'Denominator','[0.15 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/AlphaFlagLag'], ...
              'Position',[1210 580 1260 610], 'Numerator','[1]', 'Denominator','[0.10 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/QFlagLag'], ...
              'Position',[1210 620 1260 650], 'Numerator','[1]', 'Denominator','[0.10 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/LowFuelLag'], ...
              'Position',[1210 660 1260 690], 'Numerator','[1]', 'Denominator','[0.10 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/FlameoutLag'], ...
              'Position',[1210 700 1260 730], 'Numerator','[1]', 'Denominator','[0.08 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/CowlLagFlagLag'], ...
              'Position',[1210 740 1260 770], 'Numerator','[1]', 'Denominator','[0.08 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/ActSatLag'], ...
              'Position',[1210 780 1260 810], 'Numerator','[1]', 'Denominator','[0.08 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/ThermalLag'], ...
              'Position',[1210 820 1260 850], 'Numerator','[1]', 'Denominator','[0.08 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/BusLowLag'], ...
              'Position',[1210 860 1260 890], 'Numerator','[1]', 'Denominator','[0.10 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/ThetaCmdLag'], ...
              'Position',[300 20 350 50], 'Numerator','[1]', 'Denominator','[0.12 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/ThrottleCmdLag'], ...
              'Position',[300 60 350 90], 'Numerator','[1]', 'Denominator','[0.16 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/XiCmdLag'], ...
              'Position',[300 100 350 130], 'Numerator','[1]', 'Denominator','[0.16 1]');
    add_block('simulink/Continuous/Transfer Fcn', [modelName '/QCmdLag'], ...
              'Position',[300 140 350 170], 'Numerator','[1]', 'Denominator','[0.10 1]');

    % Sensor outputs feed back to Flight Computer / Autopilot
    L('Sensor Package/3','Flight Computer/1');   % Mach
    L('Sensor Package/4','Flight Computer/2');   % altitude
    L('Sensor Package/5','Flight Computer/3');   % fuel_mass
    L('Sensor Package/6','Flight Computer/5');   % xi_actual
    L('Sensor Package/1','Flight Computer/6');   % theta
    L('Sensor Package/2','Flight Computer/7');   % q
    L('Sensor Package/10','Flight Computer/8');  % alpha
    L('Sensor Package/9','Flight Computer/9');   % q_bar
    L('Ignition Subsystem/2','IgnLag/1');
    L('IgnLag/1','Flight Computer/4');           % ignition status (lagged flame_on)
    L('Failure Monitor/2','AlphaFlagLag/1');
    L('Failure Monitor/3','QFlagLag/1');
    L('Failure Monitor/4','LowFuelLag/1');
    L('Failure Monitor/5','FlameoutLag/1');
    L('Failure Monitor/6','CowlLagFlagLag/1');
    L('Failure Monitor/7','ActSatLag/1');
    L('Failure Monitor/8','ThermalLag/1');
    L('Failure Monitor/9','BusLowLag/1');
    L('Failure Monitor/10','AbortLag/1');
    L('AlphaFlagLag/1','Flight Computer/10');
    L('QFlagLag/1','Flight Computer/11');
    L('LowFuelLag/1','Flight Computer/12');
    L('FlameoutLag/1','Flight Computer/13');
    L('CowlLagFlagLag/1','Flight Computer/14');
    L('ActSatLag/1','Flight Computer/15');
    L('ThermalLag/1','Flight Computer/16');
    L('BusLowLag/1','Flight Computer/17');
    L('AbortLag/1','Flight Computer/18');

    % Sensor outputs to autopilot feedback inputs
    L('Sensor Package/1','Autopilot/2');         % theta_meas
    L('Sensor Package/2','Autopilot/3');         % q_meas
    L('Sensor Package/3','Autopilot/5');         % M_meas (gain schedule)

    % Flight Computer command outputs (smoothed to reduce transition stiffness)
    L('Flight Computer/1','ThetaCmdLag/1');
    L('Flight Computer/2','ThrottleCmdLag/1');
    L('Flight Computer/3','XiCmdLag/1');
    L('Flight Computer/6','QCmdLag/1');
    L('ThrottleCmdLag/1','Throttle Actuator/1'); % throttle_cmd
    L('ThetaCmdLag/1','Autopilot/1');            % theta_cmd
    L('QCmdLag/1','Autopilot/4');                % q_cmd

    % Autopilot -> Elevator Actuator
    L('Autopilot/1','Elevator Actuator/1');
    % Flight Computer -> Cowl Actuator
    L('XiCmdLag/1','Cowl Actuator/1');           % xi_cmd

    % Actuators + Fuel System -> Vehicle Plant
    L('Elevator Actuator/1','Vehicle Plant/1');
    L('Cowl Actuator/1',    'Vehicle Plant/2');
    L('Throttle Actuator/1','Vehicle Plant/3');
    L('Fuel System/1',      'Vehicle Plant/4');  % m_inst
    L('Fuel System/2',      'Vehicle Plant/5');  % x_cg_inst

    % Vehicle Plant -> Sensor Package + Fuel System
    %  Plant outputs (port order):
    %     1 state(6x1)  2 M  3 alpha  4 h  5 mdot_fuel  8 mdot_air  9 q_bar
    L('Vehicle Plant/1','Sensor Package/1');     % state
    L('Vehicle Plant/2','Sensor Package/2');     % M
    L('Vehicle Plant/3','Sensor Package/3');     % alpha
    L('Vehicle Plant/4','Sensor Package/4');     % h
    L('Fuel System/3',  'Sensor Package/5');     % fuel_mass
    L('Cowl Actuator/1','Sensor Package/6');     % xi_actual
    L('Elevator Actuator/1','Sensor Package/7'); % delta_e_actual
    L('Vehicle Plant/9','Sensor Package/8');     % q_bar
    L('Vehicle Plant/5','Fuel System/1');        % mdot_fuel_demand
    L('ThrottleCmdLag/1','Fuel System/2');       % throttle_cmd (pre-actuator)

    % Fuel / air / mode -> Ignition subsystem
    L('Sensor Package/3',     'Ignition Subsystem/1');  % Mach_meas
    L('Vehicle Plant/8',      'Ignition Subsystem/2');  % mdot_air
    L('Fuel System/4',        'Ignition Subsystem/3');  % mdot_fuel_actual
    L('Fuel System/6',        'Ignition Subsystem/4');  % combustor pressure proxy
    L('Flight Computer/5',    'Ignition Subsystem/5');  % ignition_cmd

    % Failure monitoring inputs
    L('Fuel System/3',          'Failure Monitor/1');   % fuel_mass
    L('Sensor Package/10',      'Failure Monitor/2');   % alpha
    L('Sensor Package/2',       'Failure Monitor/3');   % q
    L('Sensor Package/3',       'Failure Monitor/4');   % mach
    L('Fuel System/4',          'Failure Monitor/5');   % mdot_fuel_actual
    L('Ignition Subsystem/2',   'Failure Monitor/6');   % flame_on
    L('Cowl Actuator/2',        'Failure Monitor/7');   % cowl actuator error
    L('Elevator Actuator/5',    'Failure Monitor/8');   % elevator sat
    L('Cowl Actuator/5',        'Failure Monitor/9');   % cowl sat
    L('Sensor Package/9',       'Failure Monitor/10');  % q_bar
    L('Power Bus/5',            'Failure Monitor/11');  % brownout flag

    % Dynamic loads -> Power bus
    L('Elevator Actuator/4',  'Power Bus/1');           % elevator servo power
    L('Cowl Actuator/4',      'Power Bus/2');           % cowl actuator power
    L('Throttle Actuator/4',  'Power Bus/3');           % throttle actuator power
    L('Fuel System/9',        'Power Bus/4');           % fuel pump power
    L('Ignition Subsystem/4', 'Power Bus/5');           % igniter power

    % Telemetry  (flat compatibility log for quick plotting).
    %  y_log row layout (1-indexed):
    %    1     time (auto by Simulink To-File)
    %    2-7   state vector  [u; w; q; theta; xpos; zpos]
    %    8     M
    %    9     alpha
    %    10    h
    %    11    delta_e
    %    12    xi
    %    13    throttle
    %    14    fuel_mass [kg remaining]
    %    15    m_inst    [kg total vehicle]
    %    16    x_cg_inst [m from nose]
    %    17    T         [N]
    %    18    D         [N]
    %    19    mdot_fuel_actual [kg/s]
    %    20    tank_p           [Pa]
    %    21    fuel_p           [Pa]
    %    22    pump_cmd         [0..1]
    %    23    injector_state   [0/1]
    %    24    pump_power_w     [W]
    %    25    mode
    %    26    igniter_cmd
    %    27    flame_on
    %    28    combustion_valid
    %    29    igniter_power_w
    %    30    delta_e_power_w
    %    31    xi_power_w
    %    32    throttle_power_w
    %    33    bus_voltage
    %    34    power_used
    %    35    battery_energy
    %    36    brownout_flag
    %    37    fuel_depleted
    %    38    alpha_exceed
    %    39    q_exceed
    %    40    low_fuel
    %    41    flameout
    %    42    cowl_lag_exceed
    %    43    actuator_saturation
    %    44    thermal_exceed
    %    45    bus_power_low
    %    46    abort_req
    add_block('simulink/Signal Routing/Mux', [modelName '/TelMux'], ...
              'Position',[1100 240 1110 560], 'Inputs','40');
    L('Vehicle Plant/1','TelMux/1');     % state(6x1)
    L('Vehicle Plant/2','TelMux/2');     % M
    L('Vehicle Plant/3','TelMux/3');     % alpha
    L('Vehicle Plant/4','TelMux/4');     % h
    L('Elevator Actuator/1','TelMux/5'); % delta_e
    L('Cowl Actuator/1','TelMux/6');     % xi
    L('Throttle Actuator/1','TelMux/7'); % throttle
    L('Fuel System/3','TelMux/8');       % fuel_mass
    L('Fuel System/1','TelMux/9');       % m_inst
    L('Fuel System/2','TelMux/10');      % x_cg_inst
    L('Vehicle Plant/6','TelMux/11');    % T
    L('Vehicle Plant/7','TelMux/12');    % D
    L('Fuel System/4','TelMux/13');      % mdot_fuel_actual
    L('Fuel System/5','TelMux/14');      % tank_p
    L('Fuel System/6','TelMux/15');      % fuel_p
    L('Fuel System/7','TelMux/16');      % pump_cmd
    L('Fuel System/8','TelMux/17');      % injector_state
    L('Fuel System/9','TelMux/18');      % pump_power_w
    L('Flight Computer/4','TelMux/19');  % mode
    L('Ignition Subsystem/1','TelMux/20'); % igniter_cmd
    L('Ignition Subsystem/2','TelMux/21'); % flame_on
    L('Ignition Subsystem/3','TelMux/22'); % combustion_valid
    L('Ignition Subsystem/4','TelMux/23'); % igniter_power_w
    L('Elevator Actuator/4','TelMux/24');  % elevator power
    L('Cowl Actuator/4','TelMux/25');      % cowl power
    L('Throttle Actuator/4','TelMux/26');  % throttle power
    L('Power Bus/1','TelMux/27');          % bus voltage
    L('Power Bus/3','TelMux/28');          % power used
    L('Power Bus/4','TelMux/29');          % battery energy
    L('Power Bus/5','TelMux/30');          % brownout
    L('Failure Monitor/1','TelMux/31');    % fuel_depleted
    L('Failure Monitor/2','TelMux/32');    % alpha_exceed
    L('Failure Monitor/3','TelMux/33');    % q_exceed
    L('Failure Monitor/4','TelMux/34');    % low_fuel
    L('Failure Monitor/5','TelMux/35');    % flameout
    L('Failure Monitor/6','TelMux/36');    % cowl_lag_exceed
    L('Failure Monitor/7','TelMux/37');    % actuator_saturation
    L('Failure Monitor/8','TelMux/38');    % thermal_exceed
    L('Failure Monitor/9','TelMux/39');    % bus_power_low
    L('Failure Monitor/10','TelMux/40');   % abort_req
    L('TelMux/1','y_log/1');
    L('Vehicle Plant/2','Telemetry/1');

    % Structured grouped log bus (requested):
    %   log.flight, log.propulsion, log.control, log.power, log.fuel, log.faults
    add_block('simulink/Signal Routing/Bus Creator', [modelName '/LogFlight'], ...
              'Position',[1320 60 1350 130], 'Inputs','10');
    add_block('simulink/Signal Routing/Bus Creator', [modelName '/LogPropulsion'], ...
              'Position',[1320 150 1350 220], 'Inputs','6');
    add_block('simulink/Signal Routing/Bus Creator', [modelName '/LogControl'], ...
              'Position',[1320 240 1350 310], 'Inputs','8');
    add_block('simulink/Signal Routing/Bus Creator', [modelName '/LogPower'], ...
              'Position',[1320 330 1350 390], 'Inputs','4');
    add_block('simulink/Signal Routing/Bus Creator', [modelName '/LogFuel'], ...
              'Position',[1320 410 1350 470], 'Inputs','6');
    add_block('simulink/Signal Routing/Bus Creator', [modelName '/LogFaults'], ...
              'Position',[1320 490 1350 560], 'Inputs','10');
    add_block('simulink/Signal Routing/Bus Creator', [modelName '/LogRoot'], ...
              'Position',[1380 260 1410 340], 'Inputs','6');
    add_block('simulink/Sinks/To Workspace', [modelName '/log'], ...
              'Position',[1440 280 1520 320], 'VariableName','log', ...
              'SaveFormat','Structure With Time');

    L('Flight Computer/4','LogFlight/1');      % mode
    L('Sensor Package/3','LogFlight/2');       % Mach
    L('Sensor Package/4','LogFlight/3');       % h
    L('Flight Computer/1','LogFlight/4');      % theta_cmd
    L('Flight Computer/2','LogFlight/5');      % throttle_cmd
    L('Flight Computer/3','LogFlight/6');      % xi_cmd
    L('Cowl Actuator/1','LogFlight/7');        % xi_actual
    L('Flight Computer/5','LogFlight/8');      % ignition_cmd
    L('Ignition Subsystem/2','LogFlight/9');   % flame_on
    L('Failure Monitor/10','LogFlight/10');    % abort_req

    L('Vehicle Plant/6','LogPropulsion/1');    % thrust
    L('Vehicle Plant/7','LogPropulsion/2');    % drag
    L('Fuel System/4','LogPropulsion/3');      % mdot_fuel_actual
    L('Vehicle Plant/8','LogPropulsion/4');    % mdot_air
    L('Ignition Subsystem/3','LogPropulsion/5');% combustion_valid
    L('Fuel System/6','LogPropulsion/6');      % combustor pressure proxy

    L('Flight Computer/1','LogControl/1');     % theta_cmd
    L('Sensor Package/1','LogControl/2');      % theta_meas
    L('Flight Computer/6','LogControl/3');     % q_cmd
    L('Sensor Package/2','LogControl/4');      % q_meas
    L('Elevator Actuator/1','LogControl/5');   % delta_e_actual
    h = add_line(modelName,'Elevator Actuator/5','LogControl/6','autorouting','on');
    set_param(h,'Name','elev_sat_flag');
    L('Cowl Actuator/2','LogControl/7');       % xi error
    h = add_line(modelName,'Cowl Actuator/5','LogControl/8','autorouting','on');
    set_param(h,'Name','cowl_sat_flag');

    L('Power Bus/1','LogPower/1');             % bus voltage
    L('Power Bus/2','LogPower/2');             % power available
    L('Power Bus/3','LogPower/3');             % power used
    L('Power Bus/4','LogPower/4');             % battery energy

    L('Fuel System/3','LogFuel/1');            % fuel mass
    L('Fuel System/1','LogFuel/2');            % m_inst
    L('Fuel System/2','LogFuel/3');            % x_cg_inst
    L('Fuel System/5','LogFuel/4');            % tank_p
    L('Fuel System/7','LogFuel/5');            % pump_cmd
    L('Fuel System/9','LogFuel/6');            % pump_power

    L('Failure Monitor/1','LogFaults/1');      % fuel_depleted
    L('Failure Monitor/2','LogFaults/2');      % alpha_exceed
    L('Failure Monitor/3','LogFaults/3');      % q_exceed
    L('Failure Monitor/4','LogFaults/4');      % low_fuel
    L('Failure Monitor/5','LogFaults/5');      % flameout
    L('Failure Monitor/6','LogFaults/6');      % cowl_lag_exceed
    L('Failure Monitor/7','LogFaults/7');      % actuator_saturation
    L('Failure Monitor/8','LogFaults/8');      % thermal_exceed
    L('Failure Monitor/9','LogFaults/9');      % bus_power_low
    L('Failure Monitor/10','LogFaults/10');    % abort_req

    L('LogFlight/1','LogRoot/1');
    L('LogPropulsion/1','LogRoot/2');
    L('LogControl/1','LogRoot/3');
    L('LogPower/1','LogRoot/4');
    L('LogFuel/1','LogRoot/5');
    L('LogFaults/1','LogRoot/6');
    L('LogRoot/1','log/1');

    % ===== solver / config ===============================================
    set_param(modelName, 'Solver',         'ode23tb');
    set_param(modelName, 'StopTime',       '300');
    set_param(modelName, 'MaxStep',        '0.005');
    set_param(modelName, 'RelTol',         '3e-3');
    set_param(modelName, 'AbsTol',         '3e-5');
    set_param(modelName, 'MaxConsecutiveMinStep', '20');
    set_param(modelName, 'SignalLogging',  'on');
    set_param(modelName, 'ReturnWorkspaceOutputs', 'off');  % To Workspace writes to base on partial run
    % Build / cache the y bus object
    if exist('make_vehicle_bus','file') == 2
        try
            evalin('base','make_vehicle_bus();');
        catch
            warning('build_ramjet_simulink_model:bus','make_vehicle_bus() failed; configure y bus manually.');
        end
    end

    save_system(modelName);
    fprintf(['Built %s.slx:\n' ...
             '  Flight Computer  ->  mode/theta/throttle/xi/ignition command authority\n' ...
             '  Autopilot        ->  delta_e_cmd  =  K_theta*(theta_cmd-theta) + K_q*(q_cmd-q)\n' ...
             '  Elevator/Cowl/Throttle Actuators:  rate-limit + saturation + 1st-order lag\n' ...
             '  Vehicle Plant    ->  vehicle_plant.m  (external delta_e/xi/throttle/m/x_cg)\n' ...
             '  Sensor Package   ->  lag + noise + quantized measurements\n' ...
             '  Fuel System      ->  tank/pump/regulator/injector monitor\n' ...
             '  Ignition         ->  igniter_cmd / flame_on / combustion_valid\n' ...
             '  Failure Monitor  ->  fuel/alpha/q/flameout/cowl/actuator/thermal/power + abort\n' ...
             '  Power Bus        ->  bus voltage + battery energy + brownout\n'], modelName);
    fprintf('To run:  p = ramdrone_params_flat(); assignin(''base'',''p'',p);\n');
    fprintf('         sim(''%s'',''StopTime'',''30'');\n', modelName);
end


function buildIgnitionSubsystem(path)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1', [path '/Mach_meas'],           'Position',[20  30 50  50],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/mdot_air'],            'Position',[20  70 50  90],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/mdot_fuel'],           'Position',[20 110 50 130],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/combustor_pressure'],  'Position',[20 150 50 170],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/ignition_cmd'],        'Position',[20 190 50 210],'PortDimensions','1');
    add_block('simulink/User-Defined Functions/MATLAB Function', [path '/Ign'], ...
              'Position',[120 30 300 220]);
    add_block('simulink/Sinks/Out1', [path '/igniter_cmd'],      'Position',[360  50 390  70]);
    add_block('simulink/Sinks/Out1', [path '/flame_on'],         'Position',[360  90 390 110]);
    add_block('simulink/Sinks/Out1', [path '/combustion_valid'], 'Position',[360 130 390 150]);
    add_block('simulink/Sinks/Out1', [path '/igniter_power_w'],  'Position',[360 170 390 190]);

    setMatlabFcnCode([path '/Ign'], [
        'function [igniter_cmd, flame_on, combustion_valid, igniter_power_w] = f(Mach_meas, mdot_air, mdot_fuel, combustor_pressure, ignition_cmd)' newline ...
        '%#codegen' newline ...
        'igniter_cmd = 0; flame_on = 0; combustion_valid = 0; igniter_power_w = 0;' newline ...
        'coder.extrinsic(''ignition_logic'',''evalin'');' newline ...
        'p = evalin(''base'',''p'');' newline ...
        '[a, b, c, d] = ignition_logic(Mach_meas, mdot_air, mdot_fuel, combustor_pressure, ignition_cmd, p);' newline ...
        'igniter_cmd = a;' newline ...
        'flame_on = b;' newline ...
        'combustion_valid = c;' newline ...
        'igniter_power_w = d;' newline ...
        'end']);

    add_line(path,'Mach_meas/1','Ign/1','autorouting','on');
    add_line(path,'mdot_air/1','Ign/2','autorouting','on');
    add_line(path,'mdot_fuel/1','Ign/3','autorouting','on');
    add_line(path,'combustor_pressure/1','Ign/4','autorouting','on');
    add_line(path,'ignition_cmd/1','Ign/5','autorouting','on');
    add_line(path,'Ign/1','igniter_cmd/1','autorouting','on');
    add_line(path,'Ign/2','flame_on/1','autorouting','on');
    add_line(path,'Ign/3','combustion_valid/1','autorouting','on');
    add_line(path,'Ign/4','igniter_power_w/1','autorouting','on');
end


function buildPowerBus(path)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1', [path '/p_elevator'], 'Position',[20  40 50  60],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/p_cowl'],     'Position',[20  80 50 100],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/p_throttle'], 'Position',[20 120 50 140],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/p_pump'],     'Position',[20 160 50 180],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/p_igniter'],  'Position',[20 200 50 220],'PortDimensions','1');
    add_block('simulink/Math Operations/Sum', [path '/SumDynLoads'], ...
              'Position',[90 110 120 170], 'Inputs','+++++');
    add_block('simulink/Continuous/Integrator', [path '/BatteryE'], ...
              'Position',[300 110 340 150], 'InitialCondition','p.power.battery_energy_j0');
    add_block('simulink/User-Defined Functions/MATLAB Function', [path '/BusLaw'], ...
              'Position',[170 80 260 210]);
    add_block('simulink/Sinks/Out1', [path '/bus_voltage'],      'Position',[390  70 420  90]);
    add_block('simulink/Sinks/Out1', [path '/power_available'],  'Position',[390 110 420 130]);
    add_block('simulink/Sinks/Out1', [path '/power_used'],       'Position',[390 150 420 170]);
    add_block('simulink/Sinks/Out1', [path '/battery_energy'],   'Position',[390 190 420 210]);
    add_block('simulink/Sinks/Out1', [path '/brownout_flag'],    'Position',[390 230 420 250]);

    setMatlabFcnCode([path '/BusLaw'], [
        'function [bus_voltage, power_available, power_used, battery_edot, brownout_flag] = f(e_batt, p_load_dyn)' newline ...
        '%#codegen' newline ...
        'bus_voltage = 0; power_available = 0; power_used = 0; battery_edot = 0; brownout_flag = 0;' newline ...
        'coder.extrinsic(''power_bus_model'',''evalin'');' newline ...
        'p = evalin(''base'',''p'');' newline ...
        '[bus_voltage, power_available, power_used, battery_edot, brownout_flag] = power_bus_model(e_batt, p_load_dyn, p);' newline ...
        'end']);

    add_line(path,'p_elevator/1','SumDynLoads/1','autorouting','on');
    add_line(path,'p_cowl/1','SumDynLoads/2','autorouting','on');
    add_line(path,'p_throttle/1','SumDynLoads/3','autorouting','on');
    add_line(path,'p_pump/1','SumDynLoads/4','autorouting','on');
    add_line(path,'p_igniter/1','SumDynLoads/5','autorouting','on');
    add_line(path,'BatteryE/1','BusLaw/1','autorouting','on');
    add_line(path,'SumDynLoads/1','BusLaw/2','autorouting','on');
    add_line(path,'BusLaw/4','BatteryE/1','autorouting','on');
    add_line(path,'BusLaw/1','bus_voltage/1','autorouting','on');
    add_line(path,'BusLaw/2','power_available/1','autorouting','on');
    add_line(path,'BusLaw/3','power_used/1','autorouting','on');
    add_line(path,'BatteryE/1','battery_energy/1','autorouting','on');
    add_line(path,'BusLaw/5','brownout_flag/1','autorouting','on');
end


% ============================================================================
% Subsystem builders
% ============================================================================

function buildFlightComputer(path)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/Clock', [path '/Clock'],          'Position',[20  30  50  60]);
    add_block('simulink/Sources/In1',   [path '/Mach_meas'],      'Position',[20  80  50 100],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/altitude_meas'],  'Position',[20 120  50 140],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/fuel_mass_meas'], 'Position',[20 160  50 180],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/ignition_status'],'Position',[20 200  50 220],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/xi_actual'],      'Position',[20 240  50 260],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/theta_meas'],     'Position',[20 280  50 300],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/q_meas'],         'Position',[20 320  50 340],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/alpha_meas'],     'Position',[20 360  50 380],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/qbar_meas'],      'Position',[20 400  50 420],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/alpha_exceed'],   'Position',[20 440  50 460],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/q_exceed'],       'Position',[20 480  50 500],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/low_fuel'],       'Position',[20 520  50 540],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/flameout'],       'Position',[20 560  50 580],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/cowl_lag_exceed'],'Position',[20 600  50 620],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/actuator_saturation'],'Position',[20 640  50 660],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/thermal_exceed'], 'Position',[20 680  50 700],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/bus_power_low'],  'Position',[20 720  50 740],'PortDimensions','1');
    add_block('simulink/Sources/In1',   [path '/abort_req'],      'Position',[20 760  50 780],'PortDimensions','1');
    add_block('simulink/User-Defined Functions/MATLAB Function', ...
              [path '/FC'], 'Position',[120 40 350 780]);
    add_block('simulink/Sinks/Out1', [path '/theta_cmd'],      'Position',[390 100 420 120]);
    add_block('simulink/Sinks/Out1', [path '/throttle_cmd'],   'Position',[390 140 420 160]);
    add_block('simulink/Sinks/Out1', [path '/xi_cmd'],         'Position',[390 180 420 200]);
    add_block('simulink/Sinks/Out1', [path '/mode'],           'Position',[390 220 420 240]);
    add_block('simulink/Sinks/Out1', [path '/ignition_cmd'],   'Position',[390 260 420 280]);
    add_block('simulink/Sinks/Out1', [path '/q_cmd'],          'Position',[390 300 420 320]);
    setMatlabFcnCode([path '/FC'], [
        'function [theta_cmd, throttle_cmd, xi_cmd, mode, ignition_cmd, q_cmd] = f(t, Mach_meas, altitude_meas, fuel_mass_meas, ignition_status, xi_actual, theta_meas, q_meas, alpha_meas, qbar_meas, alpha_exceed, q_exceed, low_fuel, flameout, cowl_lag_exceed, actuator_saturation, thermal_exceed, bus_power_low, abort_req)' newline ...
        '%#codegen' newline ...
        'theta_cmd       = 0;' newline ...
        'throttle_cmd    = 0;' newline ...
        'xi_cmd          = 1;' newline ...
        'mode            = 0;' newline ...
        'ignition_cmd    = 0;' newline ...
        'q_cmd           = 0;' newline ...
        'coder.extrinsic(''flight_computer_state_machine'',''evalin'');' newline ...
        'p  = evalin(''base'',''p'');' newline ...
        '[a,b,c,d,e,fq] = flight_computer_state_machine(t, Mach_meas, altitude_meas, fuel_mass_meas, ignition_status, xi_actual, theta_meas, q_meas, alpha_meas, qbar_meas, alpha_exceed, q_exceed, low_fuel, flameout, cowl_lag_exceed, actuator_saturation, thermal_exceed, bus_power_low, abort_req, p);' newline ...
        'theta_cmd    = a;' newline ...
        'throttle_cmd = b;' newline ...
        'xi_cmd       = c;' newline ...
        'mode         = d;' newline ...
        'ignition_cmd = e;' newline ...
        'q_cmd        = fq;' newline ...
        'end']);
    add_line(path,'Clock/1','FC/1','autorouting','on');
    add_line(path,'Mach_meas/1','FC/2','autorouting','on');
    add_line(path,'altitude_meas/1','FC/3','autorouting','on');
    add_line(path,'fuel_mass_meas/1','FC/4','autorouting','on');
    add_line(path,'ignition_status/1','FC/5','autorouting','on');
    add_line(path,'xi_actual/1','FC/6','autorouting','on');
    add_line(path,'theta_meas/1','FC/7','autorouting','on');
    add_line(path,'q_meas/1','FC/8','autorouting','on');
    add_line(path,'alpha_meas/1','FC/9','autorouting','on');
    add_line(path,'qbar_meas/1','FC/10','autorouting','on');
    add_line(path,'alpha_exceed/1','FC/11','autorouting','on');
    add_line(path,'q_exceed/1','FC/12','autorouting','on');
    add_line(path,'low_fuel/1','FC/13','autorouting','on');
    add_line(path,'flameout/1','FC/14','autorouting','on');
    add_line(path,'cowl_lag_exceed/1','FC/15','autorouting','on');
    add_line(path,'actuator_saturation/1','FC/16','autorouting','on');
    add_line(path,'thermal_exceed/1','FC/17','autorouting','on');
    add_line(path,'bus_power_low/1','FC/18','autorouting','on');
    add_line(path,'abort_req/1','FC/19','autorouting','on');
    add_line(path,'FC/1','theta_cmd/1','autorouting','on');
    add_line(path,'FC/2','throttle_cmd/1','autorouting','on');
    add_line(path,'FC/3','xi_cmd/1','autorouting','on');
    add_line(path,'FC/4','mode/1','autorouting','on');
    add_line(path,'FC/5','ignition_cmd/1','autorouting','on');
    add_line(path,'FC/6','q_cmd/1','autorouting','on');
end


function buildFailureMonitor(path)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1', [path '/fuel_mass'],        'Position',[20  20 50  40],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/alpha'],            'Position',[20  50 50  70],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/q'],                'Position',[20  80 50 100],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/mach'],             'Position',[20 110 50 130],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/mdot_fuel_actual'], 'Position',[20 140 50 160],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/flame_on'],         'Position',[20 170 50 190],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/cowl_err'],         'Position',[20 200 50 220],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/elev_sat'],         'Position',[20 230 50 250],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/cowl_sat'],         'Position',[20 260 50 280],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/q_bar'],            'Position',[20 290 50 310],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/brownout_flag'],    'Position',[20 320 50 340],'PortDimensions','1');
    add_block('simulink/User-Defined Functions/MATLAB Function', [path '/Flags'], ...
              'Position',[110 20 320 350]);
    add_block('simulink/Sinks/Out1', [path '/fuel_depleted'],       'Position',[380  20 410  40]);
    add_block('simulink/Sinks/Out1', [path '/alpha_exceed'],        'Position',[380  50 410  70]);
    add_block('simulink/Sinks/Out1', [path '/q_exceed'],            'Position',[380  80 410 100]);
    add_block('simulink/Sinks/Out1', [path '/low_fuel'],            'Position',[380 110 410 130]);
    add_block('simulink/Sinks/Out1', [path '/flameout'],            'Position',[380 140 410 160]);
    add_block('simulink/Sinks/Out1', [path '/cowl_lag_exceed'],     'Position',[380 170 410 190]);
    add_block('simulink/Sinks/Out1', [path '/actuator_saturation'], 'Position',[380 200 410 220]);
    add_block('simulink/Sinks/Out1', [path '/thermal_exceed'],      'Position',[380 230 410 250]);
    add_block('simulink/Sinks/Out1', [path '/bus_power_low'],       'Position',[380 260 410 280]);
    add_block('simulink/Sinks/Out1', [path '/abort_req'],           'Position',[380 290 410 310]);

    setMatlabFcnCode([path '/Flags'], [
        'function [fuel_depleted, alpha_exceed, q_exceed, low_fuel, flameout, cowl_lag_exceed, actuator_saturation, thermal_exceed, bus_power_low, abort_req] = f(fuel_mass, alpha, q, mach, mdot_fuel_actual, flame_on, cowl_err, elev_sat, cowl_sat, q_bar, brownout_flag)' newline ...
        '%#codegen' newline ...
        'fuel_depleted = 0; alpha_exceed = 0; q_exceed = 0; low_fuel = 0; flameout = 0; cowl_lag_exceed = 0; actuator_saturation = 0; thermal_exceed = 0; bus_power_low = 0; abort_req = 0;' newline ...
        'coder.extrinsic(''failure_monitor'',''evalin'');' newline ...
        'p = evalin(''base'',''p'');' newline ...
        '[fuel_depleted, alpha_exceed, q_exceed, low_fuel, flameout, cowl_lag_exceed, actuator_saturation, thermal_exceed, bus_power_low, abort_req] = failure_monitor(fuel_mass, alpha, q, mach, mdot_fuel_actual, flame_on, cowl_err, elev_sat, cowl_sat, q_bar, brownout_flag, p);' newline ...
        'end']);

    add_line(path,'fuel_mass/1','Flags/1','autorouting','on');
    add_line(path,'alpha/1','Flags/2','autorouting','on');
    add_line(path,'q/1','Flags/3','autorouting','on');
    add_line(path,'mach/1','Flags/4','autorouting','on');
    add_line(path,'mdot_fuel_actual/1','Flags/5','autorouting','on');
    add_line(path,'flame_on/1','Flags/6','autorouting','on');
    add_line(path,'cowl_err/1','Flags/7','autorouting','on');
    add_line(path,'elev_sat/1','Flags/8','autorouting','on');
    add_line(path,'cowl_sat/1','Flags/9','autorouting','on');
    add_line(path,'q_bar/1','Flags/10','autorouting','on');
    add_line(path,'brownout_flag/1','Flags/11','autorouting','on');
    add_line(path,'Flags/1','fuel_depleted/1','autorouting','on');
    add_line(path,'Flags/2','alpha_exceed/1','autorouting','on');
    add_line(path,'Flags/3','q_exceed/1','autorouting','on');
    add_line(path,'Flags/4','low_fuel/1','autorouting','on');
    add_line(path,'Flags/5','flameout/1','autorouting','on');
    add_line(path,'Flags/6','cowl_lag_exceed/1','autorouting','on');
    add_line(path,'Flags/7','actuator_saturation/1','autorouting','on');
    add_line(path,'Flags/8','thermal_exceed/1','autorouting','on');
    add_line(path,'Flags/9','bus_power_low/1','autorouting','on');
    add_line(path,'Flags/10','abort_req/1','autorouting','on');
end


function buildAutopilot(path, p)
    % Tier-31 mode-based autopilot.  Mach modes:
    %   t < t_handoff_s           : BOOST       Kt = K_theta_kick (=0), Kq = K_q_kick
    %   M < M_mode23              : LAUNCH/TR.  Kt = K_theta_launch, Kq = K_q_launch
    %                                            de_max = de_max_launch (larger)
    %   M >= M_mode23             : CRUISE      Kt = K_theta_cruise, Kq = K_q_cruise
    %                                            de_max = de_max_cruise (smaller)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1', [path '/theta_cmd'], 'Position',[20  30  50  50],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/theta_meas'],'Position',[20  70  50  90],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/q_meas'],    'Position',[20 110  50 130],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/q_cmd'],     'Position',[20 150  50 170],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/M_meas'],    'Position',[20 190  50 210],'PortDimensions','1');
    add_block('simulink/Sources/Clock',[path '/Clock'],    'Position',[20 230  50 250]);
    add_block('simulink/User-Defined Functions/MATLAB Function', ...
              [path '/Law'], 'Position',[120 40 240 240]);
    add_block('simulink/Sinks/Out1', [path '/delta_e_cmd'],'Position',[310 70 340 90]);
    setMatlabFcnCode([path '/Law'], sprintf([ ...
        'function delta_e_cmd = f(theta_cmd, theta_meas, q_meas, q_cmd, M_meas, t)\n' ...
        '%%#codegen\n' ...
        'delta_e_cmd     = 0.0;\n' ...
        'K_theta_kick    = %.10g;\n' ...
        'K_q_kick        = %.10g;\n' ...
        'K_theta_launch  = %.10g;\n' ...
        'K_q_launch      = %.10g;\n' ...
        'K_theta_cruise  = %.10g;\n' ...
        'K_q_cruise      = %.10g;\n' ...
        't_handoff       = %.10g;\n' ...
        'M_mode23        = %.10g;\n' ...
        'de_max_launch   = %.10g;\n' ...
        'de_max_cruise   = %.10g;\n' ...
        'w_t             = 0.40;\n' ...
        'w_m             = 0.08;\n' ...
        'tc = double(theta_cmd(1));\n' ...
        'tm = double(theta_meas(1));\n' ...
        'qm = double(q_meas(1));\n' ...
        'qc = double(q_cmd(1));\n' ...
        'Mm = double(M_meas(1));\n' ...
        'tt = double(t(1));\n' ...
        's_t = 0.5*(1.0 + tanh((tt - t_handoff)/w_t));\n' ...
        's_m = 0.5*(1.0 + tanh((Mm - M_mode23)/w_m));\n' ...
        'Kt_boost_to_launch = (1.0-s_t)*K_theta_kick + s_t*K_theta_launch;\n' ...
        'Kq_boost_to_launch = (1.0-s_t)*K_q_kick     + s_t*K_q_launch;\n' ...
        'Kt = (1.0-s_m)*Kt_boost_to_launch + s_m*K_theta_cruise;\n' ...
        'Kq = (1.0-s_m)*Kq_boost_to_launch + s_m*K_q_cruise;\n' ...
        'de_max = (1.0-s_m)*de_max_launch + s_m*de_max_cruise;\n' ...
        'de_max = max(de_max, 1e-4);\n' ...
        'u  = Kt*(tc - tm) + Kq*(qc - qm);\n' ...
        'delta_e_cmd = de_max * tanh(u / de_max);\n' ...
        'end\n'], ...
        p.K_theta_kick, p.K_q_kick, ...
        p.K_theta_launch, p.K_q_launch, ...
        p.K_theta_cruise, p.K_q_cruise, ...
        p.t_handoff_s, p.mis.M_mode23, ...
        p.delta_e_max_launch, p.delta_e_max_cruise));
    add_line(path,'theta_cmd/1','Law/1','autorouting','on');
    add_line(path,'theta_meas/1','Law/2','autorouting','on');
    add_line(path,'q_meas/1','Law/3','autorouting','on');
    add_line(path,'q_cmd/1','Law/4','autorouting','on');
    add_line(path,'M_meas/1','Law/5','autorouting','on');
    add_line(path,'Clock/1','Law/6','autorouting','on');
    add_line(path,'Law/1','delta_e_cmd/1','autorouting','on');
end


function buildCowlCommand(path)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1', [path '/M_meas'],         'Position',[20  30 50  50],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/xi_use_schedule'],'Position',[20  70 50  90],'PortDimensions','1');
    add_block('simulink/User-Defined Functions/MATLAB Function', ...
              [path '/Cmd'],'Position',[120 30 240 100]);
    add_block('simulink/Sinks/Out1', [path '/xi_cmd'], 'Position',[310 50 340 70]);
    setMatlabFcnCode([path '/Cmd'], [
        'function xi_cmd = f(M_meas, xi_use_schedule)' newline ...
        '%#codegen' newline ...
        'xi_cmd = 0;' newline ...
        'coder.extrinsic(''cowl_command'',''evalin'');' newline ...
        'p = evalin(''base'',''p'');' newline ...
        'r = cowl_command(M_meas, xi_use_schedule, p);' newline ...
        'xi_cmd = r;' newline ...
        'end']);
    add_line(path,'M_meas/1','Cmd/1','autorouting','on');
    add_line(path,'xi_use_schedule/1','Cmd/2','autorouting','on');
    add_line(path,'Cmd/1','xi_cmd/1','autorouting','on');
end


function buildActuator(path, rateLimParam, tauParam, satParam, icVal, powerMaxParam)
    %  cmd ─► Rate Limiter ─► (Sat) ─► 1/(tau s+1) ─► out
    %  icVal: initial condition for the lag (steady output at t=0)
    if nargin < 5, icVal = 0.0; end
    if nargin < 6 || isempty(powerMaxParam), powerMaxParam = '120'; end
    icStr = num2str(icVal,'%.6g');
    satForMon = satParam;
    if isempty(satForMon), satForMon = '1e9'; end
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1', [path '/cmd'], 'Position',[20 50 50 70],'PortDimensions','1');
    add_block('simulink/Discontinuities/Rate Limiter', [path '/RL'], ...
              'Position',[90 45 130 75], ...
              'RisingSlewLimit',rateLimParam, ...
              'FallingSlewLimit',['-(' rateLimParam ')'], ...
              'InitialCondition', icStr);
    if isempty(satParam)
        add_block('simulink/Continuous/Transfer Fcn', [path '/Lag'], ...
                  'Position',[160 40 230 80], ...
                  'Numerator','[1]', 'Denominator',['[' tauParam ' 1]']);
        add_block('simulink/User-Defined Functions/MATLAB Function', [path '/Mon'], ...
                  'Position',[260 20 380 120]);
        add_block('simulink/Sinks/Out1', [path '/out'],       'Position',[420  30 450  50]);
        add_block('simulink/Sinks/Out1', [path '/error'],     'Position',[420  70 450  90]);
        add_block('simulink/Sinks/Out1', [path '/rate'],      'Position',[420 110 450 130]);
        add_block('simulink/Sinks/Out1', [path '/power_w'],   'Position',[420 150 450 170]);
        add_block('simulink/Sinks/Out1', [path '/sat_flag'],  'Position',[420 190 450 210]);
        setMatlabFcnCode([path '/Mon'], sprintf([ ...
            'function [e, r, pwr, sat] = f(cmd, out)\n' ...
            '%%#codegen\n' ...
            'e = 0; r = 0; pwr = 0; sat = 0;\n' ...
            'coder.extrinsic(''actuator_monitor'');\n' ...
            '[e, r, pwr, sat] = actuator_monitor(cmd, out, %.10g, %.10g, %.10g, %.10g);\n' ...
            'end\n'], str2double(tauParam), str2double(rateLimParam), str2double(satForMon), str2double(powerMaxParam)));
        add_line(path,'cmd/1','RL/1');
        add_line(path,'RL/1','Lag/1');
        add_line(path,'Lag/1','out/1');
        add_line(path,'cmd/1','Mon/1');
        add_line(path,'Lag/1','Mon/2');
        add_line(path,'Mon/1','error/1');
        add_line(path,'Mon/2','rate/1');
        add_line(path,'Mon/3','power_w/1');
        add_line(path,'Mon/4','sat_flag/1');
    else
        add_block('simulink/Discontinuities/Saturation', [path '/Sat'], ...
                  'Position',[160 45 200 75], ...
                  'UpperLimit',satParam, ...
                  'LowerLimit',['-(' satParam ')']);
        add_block('simulink/Continuous/Transfer Fcn', [path '/Lag'], ...
                  'Position',[230 40 300 80], ...
                  'Numerator','[1]', 'Denominator',['[' tauParam ' 1]']);
        add_block('simulink/User-Defined Functions/MATLAB Function', [path '/Mon'], ...
                  'Position',[330 20 450 120]);
        add_block('simulink/Sinks/Out1', [path '/out'],       'Position',[490  30 520  50]);
        add_block('simulink/Sinks/Out1', [path '/error'],     'Position',[490  70 520  90]);
        add_block('simulink/Sinks/Out1', [path '/rate'],      'Position',[490 110 520 130]);
        add_block('simulink/Sinks/Out1', [path '/power_w'],   'Position',[490 150 520 170]);
        add_block('simulink/Sinks/Out1', [path '/sat_flag'],  'Position',[490 190 520 210]);
        setMatlabFcnCode([path '/Mon'], sprintf([ ...
            'function [e, r, pwr, sat] = f(cmd, out)\n' ...
            '%%#codegen\n' ...
            'e = 0; r = 0; pwr = 0; sat = 0;\n' ...
            'coder.extrinsic(''actuator_monitor'');\n' ...
            '[e, r, pwr, sat] = actuator_monitor(cmd, out, %.10g, %.10g, %.10g, %.10g);\n' ...
            'end\n'], str2double(tauParam), str2double(rateLimParam), str2double(satForMon), str2double(powerMaxParam)));
        add_line(path,'cmd/1','RL/1');
        add_line(path,'RL/1','Sat/1');
        add_line(path,'Sat/1','Lag/1');
        add_line(path,'Lag/1','out/1');
        add_line(path,'cmd/1','Mon/1');
        add_line(path,'Lag/1','Mon/2');
        add_line(path,'Mon/1','error/1');
        add_line(path,'Mon/2','rate/1');
        add_line(path,'Mon/3','power_w/1');
        add_line(path,'Mon/4','sat_flag/1');
    end
end


function buildVehiclePlant(path)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1',  [path '/delta_e'],  'Position',[20  30 50  50],'PortDimensions','1');
    add_block('simulink/Sources/In1',  [path '/xi'],       'Position',[20  70 50  90],'PortDimensions','1');
    add_block('simulink/Sources/In1',  [path '/throttle'], 'Position',[20 110 50 130],'PortDimensions','1');
    add_block('simulink/Sources/In1',  [path '/m_inst'],   'Position',[20 150 50 170],'PortDimensions','1');
    add_block('simulink/Sources/In1',  [path '/x_cg_inst'],'Position',[20 190 50 210],'PortDimensions','1');
    add_block('simulink/Sources/Clock',[path '/Clock'],    'Position',[20 230 50 250]);
    add_block('simulink/User-Defined Functions/MATLAB Function', ...
              [path '/Plant'], 'Position',[140 20 320 280]);
    add_block('simulink/Continuous/Integrator', [path '/IntX'], ...
              'Position',[380 60 415 100], ...
              'InitialCondition','[1.0; 0; 0; 1.48352986; 0; 0]');   % ground launch: V~0, theta=85deg, h=0
    add_block('simulink/Sinks/Out1', [path '/state'],     'Position',[460  60 490  80]);
    add_block('simulink/Sinks/Out1', [path '/M'],         'Position',[460 110 490 130]);
    add_block('simulink/Sinks/Out1', [path '/alpha'],     'Position',[460 150 490 170]);
    add_block('simulink/Sinks/Out1', [path '/h'],         'Position',[460 190 490 210]);
    add_block('simulink/Sinks/Out1', [path '/mdot_fuel'], 'Position',[460 230 490 250]);
    add_block('simulink/Sinks/Out1', [path '/T'],         'Position',[460 270 490 290]);
    add_block('simulink/Sinks/Out1', [path '/D'],         'Position',[460 310 490 330]);
    add_block('simulink/Sinks/Out1', [path '/mdot_air'],  'Position',[460 350 490 370]);
    add_block('simulink/Sinks/Out1', [path '/q_bar'],     'Position',[460 390 490 410]);
    setMatlabFcnCode([path '/Plant'], [
        'function [xdot, M, alpha, h, mdot_fuel, T, D, mdot_air, q_bar] = f(t, delta_e, xi, throttle, m, xcg, x)' newline ...
        '%#codegen' newline ...
        'xdot = zeros(6,1);' newline ...
        'M = 0; alpha = 0; h = 0; mdot_fuel = 0; T = 0; D = 0; mdot_air = 0; q_bar = 0;' newline ...
        'coder.extrinsic(''vehicle_plant_flat'',''evalin'');' newline ...
        'p = evalin(''base'',''p'');' newline ...
        'xd = zeros(6,1); Mo = 0; ao = 0; ho = 0; mdo = 0; To = 0; Do = 0; mao = 0; qbo = 0;' newline ...
        '[xd, Mo, ao, ho, mdo, To, Do, mao, qbo] = vehicle_plant_flat(t, x, [delta_e; xi; throttle; m; xcg], p);' newline ...
        'xdot      = xd;' newline ...
        'M         = Mo;' newline ...
        'alpha     = ao;' newline ...
        'h         = ho;' newline ...
        'mdot_fuel = mdo;' newline ...
        'T         = To;' newline ...
        'D         = Do;' newline ...
        'mdot_air  = mao;' newline ...
        'q_bar     = qbo;' newline ...
        'end']);
    add_line(path,'Clock/1',    'Plant/1','autorouting','on');
    add_line(path,'delta_e/1',  'Plant/2','autorouting','on');
    add_line(path,'xi/1',       'Plant/3','autorouting','on');
    add_line(path,'throttle/1', 'Plant/4','autorouting','on');
    add_line(path,'m_inst/1',   'Plant/5','autorouting','on');
    add_line(path,'x_cg_inst/1','Plant/6','autorouting','on');
    add_line(path,'Plant/1','IntX/1','autorouting','on');
    add_line(path,'IntX/1','state/1','autorouting','on');
    add_line(path,'IntX/1','Plant/7','autorouting','on');   % state feedback
    add_line(path,'Plant/2','M/1','autorouting','on');
    add_line(path,'Plant/3','alpha/1','autorouting','on');
    add_line(path,'Plant/4','h/1','autorouting','on');
    add_line(path,'Plant/5','mdot_fuel/1','autorouting','on');
    add_line(path,'Plant/6','T/1','autorouting','on');
    add_line(path,'Plant/7','D/1','autorouting','on');
    add_line(path,'Plant/8','mdot_air/1','autorouting','on');
    add_line(path,'Plant/9','q_bar/1','autorouting','on');
end


function buildSensorPackage(path)
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/Clock', [path '/Clock'], 'Position',[20  20 50  40]);
    add_block('simulink/Sources/In1', [path '/state'], 'Position',[20  20 50  40],'PortDimensions','6');
    add_block('simulink/Sources/In1', [path '/M'],     'Position',[20  60 50  80],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/alpha'], 'Position',[20 100 50 120],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/h'],     'Position',[20 140 50 160],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/fuel_mass'], 'Position',[20 180 50 200],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/xi_actual'], 'Position',[20 220 50 240],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/delta_e_actual'], 'Position',[20 260 50 280],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/q_bar'], 'Position',[20 300 50 320],'PortDimensions','1');
    add_block('simulink/User-Defined Functions/MATLAB Function', ...
              [path '/Sense'], 'Position',[120 20 300 330]);
    add_block('simulink/Sinks/Out1', [path '/theta_meas'], 'Position',[310  20 340  40]);
    add_block('simulink/Sinks/Out1', [path '/q_meas'],     'Position',[310  60 340  80]);
    add_block('simulink/Sinks/Out1', [path '/M_meas'],     'Position',[310 100 340 120]);
    add_block('simulink/Sinks/Out1', [path '/h_meas'],     'Position',[310 140 340 160]);
    add_block('simulink/Sinks/Out1', [path '/fuel_mass_meas'], 'Position',[310 180 340 200]);
    add_block('simulink/Sinks/Out1', [path '/xi_meas'],    'Position',[310 220 340 240]);
    add_block('simulink/Sinks/Out1', [path '/delta_e_meas'],'Position',[310 260 340 280]);
    add_block('simulink/Sinks/Out1', [path '/gamma_meas'], 'Position',[310 300 340 320]);
    add_block('simulink/Sinks/Out1', [path '/qbar_meas'],  'Position',[310 340 340 360]);
    add_block('simulink/Sinks/Out1', [path '/alpha_meas'], 'Position',[310 380 340 400]);
    setMatlabFcnCode([path '/Sense'], [
        'function [theta_meas, q_meas, M_meas, h_meas, fuel_mass_meas, xi_meas, delta_e_meas, gamma_meas, qbar_meas, alpha_meas] = f(t, state, M, alpha, h, fuel_mass, xi_actual, delta_e_actual, q_bar)' newline ...
        '%#codegen' newline ...
        'theta_meas = 0; q_meas = 0; M_meas = 0; h_meas = 0;' newline ...
        'fuel_mass_meas = 0; xi_meas = 0; delta_e_meas = 0; gamma_meas = 0; qbar_meas = 0; alpha_meas = 0;' newline ...
        'coder.extrinsic(''sensor_model'');' newline ...
        '[theta_meas, q_meas, M_meas, h_meas, fuel_mass_meas, xi_meas, delta_e_meas, gamma_meas, qbar_meas, alpha_meas] = sensor_model(t, state, M, alpha, h, fuel_mass, xi_actual, delta_e_actual, q_bar);' newline ...
        'end']);
    add_line(path,'Clock/1','Sense/1','autorouting','on');
    add_line(path,'state/1','Sense/2','autorouting','on');
    add_line(path,'M/1',    'Sense/3','autorouting','on');
    add_line(path,'alpha/1','Sense/4','autorouting','on');
    add_line(path,'h/1',    'Sense/5','autorouting','on');
    add_line(path,'fuel_mass/1','Sense/6','autorouting','on');
    add_line(path,'xi_actual/1','Sense/7','autorouting','on');
    add_line(path,'delta_e_actual/1','Sense/8','autorouting','on');
    add_line(path,'q_bar/1','Sense/9','autorouting','on');
    add_line(path,'Sense/1','theta_meas/1','autorouting','on');
    add_line(path,'Sense/2','q_meas/1','autorouting','on');
    add_line(path,'Sense/3','M_meas/1','autorouting','on');
    add_line(path,'Sense/4','h_meas/1','autorouting','on');
    add_line(path,'Sense/5','fuel_mass_meas/1','autorouting','on');
    add_line(path,'Sense/6','xi_meas/1','autorouting','on');
    add_line(path,'Sense/7','delta_e_meas/1','autorouting','on');
    add_line(path,'Sense/8','gamma_meas/1','autorouting','on');
    add_line(path,'Sense/9','qbar_meas/1','autorouting','on');
    add_line(path,'Sense/10','alpha_meas/1','autorouting','on');
end


function buildFuelSystem(path, p)
    %  Fuel System (Tier-32):
    %    Inputs:
    %      1  mdot_fuel_demand   (from Vehicle Plant)
    %      2  throttle_cmd       (from Flight Computer, pre-actuator)
    %    Internal:
    %      Burn integrator (m_consumed) drives MassCG (m_inst, x_cg, fuel_mass)
    %      Plumbing block algebraically computes pump/regulator/injector state
    %    Outputs:
    %      1  m_inst              [kg]   total vehicle mass
    %      2  x_cg_inst           [m]    instantaneous CG station
    %      3  fuel_mass           [kg]   remaining fuel
    %      4  mdot_fuel_actual    [kg/s] saturated/gated fuel flow
    %      5  tank_p              [Pa]
    %      6  fuel_p              [Pa]   downstream of regulator
    %      7  pump_cmd            [0..1]
    %      8  injector_state      [0/1]
    %      9  pump_power_w        [W]
    Simulink.SubSystem.deleteContents(path);
    add_block('simulink/Sources/In1', [path '/mdot_fuel_demand'], 'Position',[20  60  50  80],'PortDimensions','1');
    add_block('simulink/Sources/In1', [path '/throttle_cmd'],     'Position',[20 120  50 140],'PortDimensions','1');
    add_block('simulink/Continuous/Integrator', [path '/Burn'], ...
              'Position',[110 55 145 95], 'InitialCondition','0');
    add_block('simulink/User-Defined Functions/MATLAB Function', ...
              [path '/MassCG'], 'Position',[200 40 320 130]);
    add_block('simulink/User-Defined Functions/MATLAB Function', ...
              [path '/Plumbing'], 'Position',[380 60 520 230]);
    add_block('simulink/Sinks/Out1', [path '/m_inst'],           'Position',[600  50 630  70]);
    add_block('simulink/Sinks/Out1', [path '/x_cg_inst'],        'Position',[600  90 630 110]);
    add_block('simulink/Sinks/Out1', [path '/fuel_mass'],        'Position',[600 130 630 150]);
    add_block('simulink/Sinks/Out1', [path '/mdot_fuel_actual'], 'Position',[600 170 630 190]);
    add_block('simulink/Sinks/Out1', [path '/tank_p'],           'Position',[600 210 630 230]);
    add_block('simulink/Sinks/Out1', [path '/fuel_p'],           'Position',[600 250 630 270]);
    add_block('simulink/Sinks/Out1', [path '/pump_cmd'],         'Position',[600 290 630 310]);
    add_block('simulink/Sinks/Out1', [path '/injector_state'],   'Position',[600 330 630 350]);
    add_block('simulink/Sinks/Out1', [path '/pump_power_w'],     'Position',[600 370 630 390]);

    setMatlabFcnCode([path '/MassCG'], [
        'function [m_inst, x_cg_inst, fuel_mass] = f(m_consumed)' newline ...
        '%#codegen' newline ...
        'm_inst = 0; x_cg_inst = 0; fuel_mass = 0;' newline ...
        'coder.extrinsic(''fuel_mass_to_cg'',''evalin'');' newline ...
        'p = evalin(''base'',''p'');' newline ...
        'mi = 0; xc = 0; fm = 0;' newline ...
        '[mi, xc, fm] = fuel_mass_to_cg(m_consumed, p);' newline ...
        'm_inst    = mi;' newline ...
        'x_cg_inst = xc;' newline ...
        'fuel_mass = fm;' newline ...
        'end']);

    setMatlabFcnCode([path '/Plumbing'], [
        'function [mdot_fuel_actual, tank_p, fuel_p, pump_cmd, ' ...
            'injector_state, pump_power_w] = f(mdot_fuel_demand, throttle_cmd, fuel_mass)' newline ...
        '%#codegen' newline ...
        'mdot_fuel_actual = 0; tank_p = 0; fuel_p = 0;' newline ...
        'pump_cmd = 0; injector_state = 0; pump_power_w = 0;' newline ...
        'coder.extrinsic(''fuel_plumbing'',''evalin'');' newline ...
        'p = evalin(''base'',''p'');' newline ...
        'a = 0; b = 0; c = 0; d = 0; e = 0; f = 0; g = 0;' newline ...
        '[a, b, c, d, e, f, g] = fuel_plumbing(mdot_fuel_demand, throttle_cmd, fuel_mass, p);' newline ...
        'mdot_fuel_actual = a;' newline ...
        'tank_p           = b;' newline ...
        'fuel_p           = c;' newline ...
        'pump_cmd         = d;' newline ...
        'injector_state   = e;' newline ...
        'pump_power_w     = g;' newline ...
        'end']);

    add_line(path,'mdot_fuel_demand/1','Burn/1','autorouting','on');
    add_line(path,'Burn/1','MassCG/1','autorouting','on');
    add_line(path,'MassCG/1','m_inst/1','autorouting','on');
    add_line(path,'MassCG/2','x_cg_inst/1','autorouting','on');
    add_line(path,'MassCG/3','fuel_mass/1','autorouting','on');

    add_line(path,'mdot_fuel_demand/1','Plumbing/1','autorouting','on');
    add_line(path,'throttle_cmd/1',    'Plumbing/2','autorouting','on');
    add_line(path,'MassCG/3',          'Plumbing/3','autorouting','on');
    add_line(path,'Plumbing/1','mdot_fuel_actual/1','autorouting','on');
    add_line(path,'Plumbing/2','tank_p/1','autorouting','on');
    add_line(path,'Plumbing/3','fuel_p/1','autorouting','on');
    add_line(path,'Plumbing/4','pump_cmd/1','autorouting','on');
    add_line(path,'Plumbing/5','injector_state/1','autorouting','on');
    add_line(path,'Plumbing/6','pump_power_w/1','autorouting','on');
end


% ============================================================================
% Helper: set MATLAB Function block source code via Stateflow API
% ============================================================================
function setMatlabFcnCode(blockPath, code)
    rt    = sfroot;
    chart = rt.find('-isa','Stateflow.EMChart','-and','Path',blockPath);
    if isempty(chart)
        % Force chart creation by opening the block briefly
        open_system(blockPath);
        chart = rt.find('-isa','Stateflow.EMChart','-and','Path',blockPath);
    end
    chart.Script = code;
end
