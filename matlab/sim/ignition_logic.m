function [igniter_cmd, flame_on, combustion_valid, igniter_power_w] = ...
    ignition_logic(M_meas, mdot_air, mdot_fuel, combustor_pressure, ignition_cmd_in, p)
%IGNITION_LOGIC  Igniter arm/command and flame-valid logic.

    s = @(x,x0,w) 0.5*(1.0 + tanh((x - x0)/max(w,1e-9)));

    igniter_cmd = s(ignition_cmd_in, 0.5, 0.10);

    air_ok    = s(mdot_air, p.ign.mdot_air_min_kgps, 0.05*max(p.ign.mdot_air_min_kgps,1e-3));
    fuel_ok   = s(mdot_fuel, p.ign.mdot_fuel_min_kgps, 0.05*max(p.ign.mdot_fuel_min_kgps,1e-5));
    mach_low  = s(M_meas, p.ign.M_min, 0.03);
    mach_high = 1.0 - s(M_meas, p.ign.M_max, 0.03);
    press_ok  = s(combustor_pressure, p.ign.comb_p_min_pa, 0.10*max(p.ign.comb_p_min_pa,1e3));

    flame_on = igniter_cmd .* air_ok .* fuel_ok .* mach_low .* mach_high .* press_ok;
    combustion_valid = flame_on;
    igniter_power_w = p.ign.power_w_on * igniter_cmd;
end
