function VehicleBus = make_vehicle_bus()
%MAKE_VEHICLE_BUS  Create the Simulink.Bus object for vehicle_model's `y`.
%   Run once before opening the Simulink model:
%       make_vehicle_bus();          % puts `VehicleBus` in base workspace
%   Then in the MATLAB Function block, set output `y` data type to:
%       Bus: VehicleBus
%
%   Re-run whenever you add/remove fields from the `y` struct.

    % Build a sample y by calling vehicle_plant once with safe inputs.
    % vehicle_plant takes external commands (delta_e, xi, throttle, m, x_cg)
    % and is the function actually invoked by the Simulink build.
    p   = ramdrone_params_flat();
    x0  = [600; 0; 0; deg2rad(2); 0; -8000];
    u0  = [deg2rad(0); 1.0; 0.0; p.m; p.x_cg];
    [~, y] = vehicle_plant(0, x0, u0, p);

    % Auto-create a Bus object from that struct
    busInfo = Simulink.Bus.createObject(y);                 %#ok<NASGU>
    % Simulink names it 'slBus1' by default; rename and clean up
    VehicleBus = evalin('base', busInfo.busName);
    evalin('base', sprintf('clear %s', busInfo.busName));
    assignin('base', 'VehicleBus', VehicleBus);
    fprintf('Created Simulink.Bus "VehicleBus" with %d elements.\n', ...
            numel(VehicleBus.Elements));
end
