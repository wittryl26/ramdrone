function [theta_cmd, throttle_cmd, xi_cmd, mode, ignition_cmd, q_cmd] = ...
    flight_computer_state_machine(t, Mach_meas, altitude_meas, fuel_mass_meas, ...
    ignition_status, xi_actual, theta_meas, q_meas, alpha_meas, qbar_meas, ...
    alpha_exceed, q_exceed, low_fuel, flameout, cowl_lag_exceed, ...
    actuator_saturation, thermal_exceed, bus_power_low, abort_req, p)
%FLIGHT_COMPUTER_STATE_MACHINE  Central avionics authority manager.
%  Modes:
%    1 LAUNCH, 2 TRANSITION, 3 RAMJET STARTUP, 4 CRUISE, 5 ENDURANCE, 6 ABORT

    % Restore optimized command dynamics: use mission_manager directly for
    % theta/throttle/q and xi schedule, then layer FC mode + ignition/abort
    % authority on top.
    % Clamp measured flight-path angle fed to mission manager so short
    % transition spikes do not create pathological command jumps.
    gamma_meas = theta_meas - alpha_meas;
    gamma_meas = max(min(gamma_meas, deg2rad(89.0)), deg2rad(-89.0));
    [theta_cmd, throttle_cmd, xi_use_schedule, phase, q_cmd] = ...
        mission_manager(t, Mach_meas, altitude_meas, gamma_meas, p);
    xi_cmd = cowl_command(Mach_meas, xi_use_schedule, p);

    % Mode decode (explicit FC states requested by architecture).
    % Add a small dwell/hysteresis so phase boundary chatter does not
    % create rapid mode toggling near boost handoff.
    persistent mode_prev t_mode_prev ign_low_since
    if isempty(mode_prev) || t < p.mis.t_kick_end_s
        mode_prev = 1;
        t_mode_prev = t;
        ign_low_since = -inf;
    end

    fuel_low = max(low_fuel, double(fuel_mass_meas <= max(0.25, 0.10 * p.fuel.m_initial_kg)));
    if abort_req > 0.5 || fuel_mass_meas <= 0.0 || alpha_exceed > 0.8 || q_exceed > 0.8
        mode_target = 6; % ABORT/SAFE
    elseif fuel_low > 0.5 || bus_power_low > 0.5
        mode_target = 5; % ENDURANCE
    elseif phase <= 0.5
        mode_target = 1; % LAUNCH
    elseif phase <= 1.5
        mode_target = 2; % TRANSITION
    else
        % Schmitt band around STARTUP<->CRUISE boundary to suppress
        % threshold chatter when phase hovers near the handoff point.
        if mode_prev >= 4
            % One-way nominal progression: once in CRUISE, remain there
            % unless explicit fault-recovery logic later forces STARTUP.
            mode_target = 4;
        else
            if phase <= 2.65
                mode_target = 3; % RAMJET STARTUP
            else
                % Do not promote to CRUISE unless ignition/flame are actually
                % established; this blocks 3->4 flips while flame is off.
                if (ignition_status > 0.8) && (flameout < 0.30)
                    mode_target = 4; % CRUISE
                else
                    mode_target = 3; % stay STARTUP until lit
                end
            end
        end
    end

    % Startup settle guard: after boost handoff, keep nominal logic in
    % LAUNCH/TRANSITION until states settle, avoiding stiff mode forcing.
    t_settle_end = max(p.mis.t_kick_end_s + 4.0, 12.0);
    t_unlock_end = t_settle_end + 3.0;
    if (t < t_settle_end) && (mode_target < 5)
        mode_target = min(mode_target, 2);
    elseif (t < t_unlock_end) && (mode_target < 5)
        mode_target = min(mode_target, 3);
    end

    hold_s = 0.30;
    if mode_target >= 5
        % Safety/energy modes take immediate priority.
        mode_prev = mode_target;
        t_mode_prev = t;
    elseif mode_target > mode_prev
        if (t - t_mode_prev) >= hold_s
            mode_prev = min(mode_prev + 1, mode_target);
            t_mode_prev = t;
        end
    elseif mode_target < mode_prev
        % Do not downshift between nominal ladder states once advanced.
        if mode_prev >= 5
            mode_prev = mode_target;
            t_mode_prev = t;
        end
    end
    mode = mode_prev;

    % Ignition authority from FC mode + envelope.
    mach_ign_ok = (Mach_meas >= p.ign.M_min) && (Mach_meas <= p.ign.M_max);
    ignition_cmd = double(mode == 3 && mach_ign_ok);

    % Fault policy map (requested):
    % alpha_exceed/q_exceed  -> ABORT
    % low_fuel               -> ENDURANCE
    % flameout               -> reignite support (without mode rewrite)
    % cowl_lag_exceed        -> cap pitch and throttle, keep inlet open
    % actuator_saturation    -> reduce q_cmd aggressiveness
    % thermal_exceed         -> throttle cap
    % bus_power_low          -> endurance-like power-saving profile
    % Flameout handling: do not rewrite mode (avoids 3<->4 chatter), but
    % reinforce ignition/throttle when sustained ignition loss is detected.
    if (t >= t_unlock_end) && (mode >= 3) && (mode < 6)
        % Require sustained ignition loss to avoid reacting to brief chatter.
        if ignition_status < 0.5
            if ~isfinite(ign_low_since)
                ign_low_since = t;
            end
        else
            ign_low_since = -inf;
        end

        sustained_ign_loss = isfinite(ign_low_since) && ((t - ign_low_since) >= 0.40);
        if (flameout > 0.55) && sustained_ign_loss
            ignition_cmd = double(mach_ign_ok);
            throttle_cmd = max(throttle_cmd, 0.45);
            q_cmd = 0.6 * q_cmd;
        end
    end

    if (t < t_unlock_end) && (mode < 5)
        % During startup lock/unlock, ramp command authority in smoothly to
        % avoid a single stiff transition edge.
        s_unlock = (t - t_settle_end) / max(t_unlock_end - t_settle_end, 1e-6);
        s_unlock = min(max(s_unlock, 0.0), 1.0);
        s_unlock = s_unlock * s_unlock * (3.0 - 2.0 * s_unlock);
        q_cmd = s_unlock * q_cmd;
        theta_hi = (1.0 - s_unlock) * deg2rad(75.0) + s_unlock * deg2rad(60.0);
        throttle_cap = (1.0 - s_unlock) * 0.75 + s_unlock * 0.90;
        theta_cmd = min(max(theta_cmd, deg2rad(8.0)), theta_hi);
        throttle_cmd = min(throttle_cmd, throttle_cap);
    end

    if cowl_lag_exceed > 0.5
        theta_cmd = min(theta_cmd, deg2rad(8.0));
        throttle_cmd = min(throttle_cmd, 0.65);
        xi_cmd = 1.0;
    end

    if actuator_saturation > 0.5
        q_cmd = 0.5 * q_cmd;
    end

    if thermal_exceed > 0.5
        throttle_cmd = min(throttle_cmd, 0.55);
    end

    if bus_power_low > 0.5
        throttle_cmd = min(throttle_cmd, 0.50);
        ignition_cmd = 0.0;
    end

    % Endurance mode trims throttle but keeps mission-manager flight profile.
    if mode == 5
        throttle_cmd = min(max(throttle_cmd, p.mis.throttle_min), 0.75);
        ignition_cmd = 0.0;
    end

    % Abort/safe has highest authority.
    if mode == 6
        theta_cmd = 0.0;
        throttle_cmd = 0.0;
        xi_cmd = 1.0;
        ignition_cmd = 0.0;
        q_cmd = 0.0;
    end

    mode = round(mode);
end
