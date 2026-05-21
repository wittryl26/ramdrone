function [bus_voltage, power_available, power_used, battery_edot, brownout_flag] = ...
    power_bus_model(e_batt, p_load_dyn, p)
%POWER_BUS_MODEL  First-order battery + bus availability model.

    soc = max(min(e_batt / max(p.power.battery_energy_j0, 1.0), 1.0), 0.0);
    bus_voltage = p.power.bus_v_min + soc * (p.power.bus_v_nom - p.power.bus_v_min);

    power_available = p.power.available_w_max * max(soc, 0.05);

    p_const = p.power.fc_w + p.power.sensors_w + p.power.telemetry_w;
    power_used = p_const + max(p_load_dyn, 0.0);

    battery_edot = -power_used;
    brownout_flag = double(bus_voltage < p.power.bus_v_min || power_used > power_available);
end
