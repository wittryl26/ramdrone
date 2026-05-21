function [theta_cmd, throttle_cmd, xi_use_schedule, phase, q_cmd] = ...
        mission_manager(t, M_meas, h_meas, gamma_meas, p)
%MISSION_MANAGER  Mach-mode scheduler (Tier-31).
%
%   Modes by Mach (hard guards):
%     1  LAUNCH      M < M_mode12         gamma_cmd = theta_kick (vertical)
%     2  TRANSITION  M_mode12..M_mode23   smooth gamma_cmd schedule
%     3  CRUISE      M >= M_mode23        altitude/Mach hold
%
%   Architecture:
%     gamma_cmd = pitch_program(M_meas)
%     alpha_cmd = clamp(K_gamma*(gamma_cmd - gamma_meas), +/- alpha_limit_deg)
%     theta_cmd = gamma_meas + alpha_cmd
%     q_cmd     = -g*cos(gamma)/V                   % gravity-turn FF
%
%   Bounding alpha_cmd hard-caps the per-step lift command, so positive
%   feedback through lift cannot diverge.  Previous Tier-30 architectures
%   commanded theta directly and tumbled at t~25s when AP lag let alpha
%   grow unbounded.
%
%   Phase code returned (for booster/telemetry gating, NOT control):
%     0  ground/boost  (t < t_kick_end_s)
%     1  Mach mode 1   (LAUNCH, post-boost)
%     2  Mach mode 2   (TRANSITION)
%     3  Mach mode 3   (CRUISE)
    g0           = 9.81;
    theta_kick   = deg2rad(p.mis.theta_kick_deg);
    theta_cruise = deg2rad(p.mis.theta_cruise_deg);

    % ---------- Safety stops (Tier-31) -----------------------------------
    %   Trip the sim if the trajectory leaves the controllable envelope.
    %   gamma is a proxy for trajectory state; we don't have alpha/q here
    %   directly so we bound what we have plus check sanity.
    if isfield(p.mis,'safety_enable') && p.mis.safety_enable
        if M_meas > p.mis.safety_M_max
            error('mission_manager:M_runaway','Safety stop: M=%.2f > %.1f at t=%.2fs', M_meas, p.mis.safety_M_max, t);
        end
        if h_meas < p.mis.safety_h_min
            error('mission_manager:h_negative','Safety stop: h=%.1fm < %.1f at t=%.2fs', h_meas, p.mis.safety_h_min, t);
        end
        % Gamma can briefly overshoot during boost->handoff while states
        % settle; only enforce hard stop after the blend window.
        t_gamma_guard = p.mis.t_kick_end_s + max(p.mis.t_handoff_blend_s, 0.0) + 2.0;
        if (t > t_gamma_guard) && (abs(gamma_meas) > deg2rad(p.mis.safety_gamma_abs_deg))
            error('mission_manager:gamma_runaway','Safety stop: |gamma|=%.1fdeg > %.1f at t=%.2fs', rad2deg(abs(gamma_meas)), p.mis.safety_gamma_abs_deg, t);
        end
    end

    % ---------- Booster phase: hardcoded vertical hold -------------------
    if t < p.mis.t_kick_end_s
        phase           = 0;
        theta_cmd       = theta_kick;
        if t < p.mis.t_throttle_start_s
            s_thr0 = 0.0;
        else
            s_thr0 = (t - p.mis.t_throttle_start_s) / max(p.mis.t_throttle_ramp_s, 1e-3);
            s_thr0 = min(max(s_thr0,0),1);
            s_thr0 = s_thr0*s_thr0*(3 - 2*s_thr0);
        end
        throttle_cmd    = s_thr0 * p.mis.throttle_cruise;
        xi_use_schedule = s_thr0;
        q_cmd           = 0.0;
        return;
    end

    % ---------- gamma_cmd from smooth MACH-based pitch program -----------
    %   M < 0.6       : gamma_cmd = 85 deg (vertical hold)
    %   0.6 .. 1.2    : smoothstep 85 -> 55 deg
    %   1.2 .. 1.8    : smoothstep 55 -> 20 deg
    %   1.8 .. 2.1    : smoothstep 20 -> 5 deg
    %   M > 2.1       : altitude-hold around theta_cruise (LATCHED)
    %
    %   Cruise latch (Tier-31F): once we have ever reached M >= M_mode23
    %   we lock into cruise law (gamma_lo + altitude bias) regardless of
    %   subsequent Mach decay.  Without the latch, deceleration through
    %   the Mach breakpoints walks gamma_cmd back UP (5 -> 20 -> 55 deg)
    %   right when the vehicle is low-energy near apogee, saturating the
    %   AP and pushing q to limit-cycle.  Reset on next sim by t<t_kick.
    persistent cruise_latched
    if isempty(cruise_latched) || t < p.mis.t_kick_end_s
        cruise_latched = false;
    end

    M12       = p.mis.M_mode12;
    M23       = p.mis.M_mode23;
    gamma_hi  = theta_kick;                      % 85 deg
    gamma_a   = deg2rad(p.mis.gamma_a_deg);      % 55 deg @ M=1.2
    gamma_b   = deg2rad(p.mis.gamma_b_deg);      % 20 deg @ M=1.8
    gamma_lo  = theta_cruise;                    % 5 deg

    if M_meas >= M23
        cruise_latched = true;
    end

    if cruise_latched
        % Cruise law: altitude-hold around theta_cruise, regardless of M.
        h_err     = p.mis.h_target_m - h_meas;
        bias      = max(min(p.mis.K_h * h_err, p.mis.theta_bias_max), -p.mis.theta_bias_max);
        gamma_cmd = gamma_lo + bias;
        phase     = 3;
    elseif M_meas < 0.6
        gamma_cmd = gamma_hi;
        phase     = 1;
    elseif M_meas < M12                          % 1.2
        s = (M_meas - 0.6) / (M12 - 0.6);
        s = s*s*(3 - 2*s);
        gamma_cmd = gamma_hi + s * (gamma_a - gamma_hi);
        phase     = 1;
    elseif M_meas < p.mis.M_mode_b               % 1.8
        s = (M_meas - M12) / (p.mis.M_mode_b - M12);
        s = s*s*(3 - 2*s);
        gamma_cmd = gamma_a + s * (gamma_b - gamma_a);
        phase     = 2;
    else                                          % M_mode_b .. M_mode23
        s = (M_meas - p.mis.M_mode_b) / (M23 - p.mis.M_mode_b);
        s = s*s*(3 - 2*s);
        gamma_cmd = gamma_b + s * (gamma_lo - gamma_b);
        phase     = 2;
    end

    %#ok<*NASGU>
    t_p0 = p.mis.t_kick_end_s;       %#ok<NASGU>
    t_p1 = p.mis.t_pitchover_end_s;  %#ok<NASGU>
    t_p2 = p.mis.t_transition_end;   %#ok<NASGU>

    % ---------- alpha command with hard limit + handoff blend ------------
    % Limit how far gamma_cmd is allowed to lead gamma_meas.  Without this,
    % at boost-end the Mach schedule asks for gamma_cmd=20deg while gamma
    % is still 83deg (60deg error), and the moment AP K_theta switches on
    % the 8deg theta error slams elevator and the boost-mass-jettison
    % transient diverges.
    %
    % Handoff blend (Tier-31E):
    %   Two compounding problems at boost end:
    %     (a) command-path discontinuity at t=t_kick_end_s
    %         (theta_cmd jumps from 85deg hard hold to gamma_meas+alpha_cmd)
    %     (b) Mach schedule asks for gamma_cmd~5deg as soon as M>=1.8,
    %         which arrives ~0.5s after handoff at q_bar~245 kPa.  If AP
    %         authority is full at that moment we get a -8deg theta_cmd
    %         step at high q_bar -> elevator slam -> q runaway.
    %   Solution:
    %     1. blend in alpha_limit, gamma_lead_max and q_cmd FF over
    %        t_handoff_blend_s using a smoothstep -> theta_cmd is
    %        continuous at handoff (matches gamma_meas).
    %     2. ALSO freeze gamma_cmd at theta_kick during the blend window,
    %        so even after blend authority climbs the AP isn't fighting
    %        a 78deg schedule mismatch.  Effective gamma_cmd smooths from
    %        theta_kick (vertical) -> Mach-schedule output over the blend.
    t_blend = max(p.mis.t_handoff_blend_s, 1e-3);
    s_blend = (t - p.mis.t_kick_end_s) / t_blend;
    s_blend = min(max(s_blend, 0.0), 1.0);
    s_blend = s_blend*s_blend*(3 - 2*s_blend);          % smoothstep

    gamma_cmd_eff  = (1.0 - s_blend) * theta_kick + s_blend * gamma_cmd;

    gamma_lead_max = s_blend * deg2rad(p.mis.gamma_lead_max_deg);
    gamma_err_raw  = gamma_cmd_eff - gamma_meas;
    gamma_err      = max(min(gamma_err_raw, gamma_lead_max), -gamma_lead_max);

    alpha_limit = s_blend * deg2rad(p.mis.alpha_limit_deg);
    alpha_cmd   = p.mis.K_gamma * gamma_err;
    alpha_cmd   = max(min(alpha_cmd, alpha_limit), -alpha_limit);
    theta_cmd   = gamma_meas + alpha_cmd;

    % ---------- pitch-rate feed-forward (gravity-turn kinematics) --------
    V_est       = max(M_meas * 300.0, 50.0);
    q_cmd       = s_blend * (-g0 * cos(gamma_meas) / V_est);

    % ---------- throttle / cowl per mode ---------------------------------
    if phase == 1
        if t < p.mis.t_throttle_start_s
            s_thr = 0.0;
        else
            s_thr = (t - p.mis.t_throttle_start_s) / max(p.mis.t_throttle_ramp_s, 1e-3);
            s_thr = min(max(s_thr,0),1);
        end
        throttle_cmd    = s_thr * p.mis.throttle_cruise;
        xi_use_schedule = s_thr;
    elseif phase == 2
        throttle_cmd    = p.mis.throttle_cruise;
        xi_use_schedule = 1.0;
    else
        w_M             = 0.10;
        excess_M        = w_M * log1p(exp(min((M_meas - p.mis.M_target)/w_M, 50)));
        thr_raw         = p.mis.throttle_cruise - p.mis.K_thr_M * excess_M;
        throttle_cmd    = max(min(thr_raw, p.mis.throttle_max), p.mis.throttle_min);
        xi_use_schedule = 1.0;
    end

    h_meas = h_meas; %#ok<NASGU,ASGSL>
end

