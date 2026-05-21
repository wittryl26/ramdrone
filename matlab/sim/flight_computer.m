function [theta_cmd, throttle_cmd, xi_use_schedule, phase, q_cmd, mode] = ...
    flight_computer(t, M_meas, h_meas, gamma_meas, fuel_mass_meas, p)
%FLIGHT_COMPUTER  Wrapper that keeps existing guidance/control outputs and
%adds avionics mode logic for downstream subsystems.

    [theta_cmd, throttle_cmd, xi_use_schedule, phase, q_cmd] = ...
        mission_manager(t, M_meas, h_meas, gamma_meas, p);

    mode = flight_mode_logic(t, M_meas, h_meas, fuel_mass_meas, p);
end
