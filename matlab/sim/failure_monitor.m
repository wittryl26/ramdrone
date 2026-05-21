function [fuel_depleted, alpha_exceed, q_exceed, low_fuel, flameout, ...
        cowl_lag_exceed, actuator_saturation, thermal_exceed, ...
        bus_power_low, abort_req] = ...
    failure_monitor(fuel_mass, alpha, q, mach, mdot_fuel_actual, flame_on, ...
              cowl_err, elev_sat, cowl_sat, q_bar, brownout_flag, p)
%FAILURE_MONITOR  Consolidate flight/propulsion/power limits into normalized
%fault flags and a single abort request.

    s = @(x,x0,w) 0.5*(1.0 + tanh((x - x0)/max(w,1e-9)));

    fuel_depleted = s(-fuel_mass, 0.0, 0.02);
    low_fuel = s(max(0.10*p.fuel.m_initial_kg,0.25) - fuel_mass, 0.0, 0.05);
    sat_e = s(elev_sat, 0.5, 0.05);
    sat_c = s(cowl_sat, 0.5, 0.05);
    actuator_saturation = max(sat_e, sat_c);
    cowl_lag_exceed = s(abs(cowl_err), 0.15, 0.03);

    alpha_lim = deg2rad(20.0);
    q_lim = deg2rad(140.0);
    qbar_lim = 420e3;

    alpha_exceed = s(abs(alpha), alpha_lim, deg2rad(0.6));
    q_exceed = s(abs(q), q_lim, deg2rad(4.0));
    thermal_exceed = s(q_bar, qbar_lim, 1.2e4);

    flameout = s(mdot_fuel_actual, 0.01, 0.003) * s(mach, 1.1, 0.08) * ...
               (1.0 - s(flame_on, 0.5, 0.1));

    bus_power_low = s(brownout_flag, 0.5, 0.1);

    safety_gate = 1.0;
    if isfield(p,'mis') && isfield(p.mis,'safety_enable')
        safety_gate = double(p.mis.safety_enable);
    end
    abort_req = max([alpha_exceed, q_exceed, thermal_exceed, bus_power_low, ...
                     safety_gate*fuel_depleted]);
end
