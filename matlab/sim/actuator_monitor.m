function [act_error, actuator_rate, actuator_power_w, saturation_flag] = ...
    actuator_monitor(cmd, actual, tau_s, rate_lim, sat_lim, power_w_max)
%ACTUATOR_MONITOR  Estimate actuator tracking error, rate, power, saturation.

    act_error = cmd - actual;

    tau_use = max(tau_s, 1e-3);
    actuator_rate = act_error / tau_use;

    rate_use = max(rate_lim, 1e-3);
    duty = min(abs(actuator_rate) / rate_use, 1.0);
    actuator_power_w = duty * max(power_w_max, 0.0);

    if sat_lim > 0 && sat_lim < 1e8
        saturation_flag = double(abs(cmd) >= 0.995 * sat_lim);
    else
        saturation_flag = 0.0;
    end
end
