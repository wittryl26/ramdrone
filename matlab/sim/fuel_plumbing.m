function [mdot_fuel_actual, tank_p_pa, fuel_p_pa, pump_cmd, ...
          injector_state, pump_power_w, pressure_ok] = ...
        fuel_plumbing(mdot_fuel_demand_kgps, throttle_cmd, fuel_mass_kg, p)
%FUEL_PLUMBING  Fuel-system plumbing model: tank → pump → regulator → injector.
%
%   Monitoring-style: in the nominal regime (pump_cap > demand AND fuel
%   present AND regulator above injector minimum), mdot_fuel_actual ==
%   mdot_fuel_demand and the propulsion path is unchanged.  The block
%   produces diagnostic signals (tank_p, fuel_p, pump_cmd, injector_state,
%   pump_power) that are logged into telemetry and are available to the
%   ignition / mode-FSM logic.
%
%   Inputs
%     mdot_fuel_demand_kgps : what the combustor wants now
%     throttle_cmd          : 0..1 commanded throttle (drives pump_cmd)
%     fuel_mass_kg          : remaining fuel in tank
%     p                     : ramdrone params (uses p.fuel.*)
%
%   Outputs
%     mdot_fuel_actual : min(demand, pump capacity) gated by fuel availability
%     tank_p_pa        : current tank pressure (linear blowdown vs fuel level)
%     fuel_p_pa        : downstream of regulator (clamped to setpoint)
%     pump_cmd         : 0..1, scaled with throttle command
%     injector_state   : 1 if fuel_p > injector_p_min and tank_p > tank_p_min, else 0
%     pump_power_w     : electrical draw of the pump (idle + duty)
%     pressure_ok      : 1 if both tank and injector pressures meet thresholds
%
%   This is a lightweight algebraic model — no extra integrators are
%   added (fuel mass is already integrated by the Fuel System burn
%   integrator).  Add a tank-pressure dynamic later if needed.

    % Tank pressure: linear blowdown vs remaining fuel fraction
    fill = fuel_mass_kg / max(p.fuel.m_initial_kg, 1e-3);
    fill = max(min(fill, 1.0), 0.0);
    tank_p_pa = p.fuel.tank_p_min_pa + ...
                fill * (p.fuel.tank_p_full_pa - p.fuel.tank_p_min_pa);

    % Pump command tracks throttle (0..1)
    pump_cmd = max(min(throttle_cmd, 1.0), 0.0);

    % Pump capacity is full-rated when commanded; effective deliverable
    % flow is reduced when tank pressure drops below the regulator
    % setpoint (cavitation / starvation proxy).
    if tank_p_pa >= p.fuel.regulator_p_set_pa
        pump_cap_eff = p.fuel.pump_cap_kgps;
    else
        % linear de-rate from full at p_set down to 0 at p_min
        denom = max(p.fuel.regulator_p_set_pa - p.fuel.tank_p_min_pa, 1.0);
        derate = max((tank_p_pa - p.fuel.tank_p_min_pa) / denom, 0.0);
        pump_cap_eff = p.fuel.pump_cap_kgps * derate;
    end

    % Regulator clamps downstream to setpoint (or tank_p if tank is below)
    fuel_p_pa = min(tank_p_pa, p.fuel.regulator_p_set_pa);

    % Fuel-empty hard gate
    if fuel_mass_kg <= 0.0
        pump_cap_eff = 0.0;
        fuel_p_pa    = 0.0;
    end

    % Saturate demand against pump capacity
    mdot_fuel_actual = min(max(mdot_fuel_demand_kgps, 0.0), pump_cap_eff);

    % Injector state: 1 if downstream pressure adequate AND tank not collapsed
    if fuel_p_pa >= p.fuel.injector_p_min_pa && tank_p_pa >= p.fuel.tank_p_min_pa
        injector_state = 1.0;
        pressure_ok    = 1.0;
    else
        injector_state = 0.0;
        pressure_ok    = 0.0;
    end

    % Pump electrical power: idle + linear with duty
    pump_power_w = p.fuel.pump_idle_w + ...
                   pump_cmd * (p.fuel.pump_power_w_max - p.fuel.pump_idle_w);
end
