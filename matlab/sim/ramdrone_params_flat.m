function p = ramdrone_params_flat()
%RAMDRONE_PARAMS_FLAT  Flat parameter struct matching the Simulink spec.
%   Use:  p = ramdrone_params_flat();  load_system('ramdrone_sim'); sim('ramdrone_sim');
%
%   All values are scalar doubles unless noted; SI units throughout.

% ---------- Geometry (upsized diameter baseline for fuel-volume recovery study) ----------
p.L_total        = 2.340;         % vehicle length              [m]
p.D_max          = 0.2500;        % max diameter (= D_exit)     [m]
p.A_capture_max  = 0.03108;       % max effective capture area  [m^2]  (scaled from Tier-25)
p.A_throat_max   = 0.00950;       % max throat area             [m^2]  (R_thr=55 mm)
p.A_exit         = pi*(p.D_max/2)^2; % nozzle exit area         [m^2]  (R_exit=125 mm)

% ---------- Mass / Inertia (Tier-29 trim cache, M=2.0, fuel sized for 300 s burn) ----------
p.m              = 27.97;         % current mass (incl. 4 fins) [kg]
p.Iyy            = 12.76;         % pitch inertia (m*L^2/12)    [kg m^2]
p.Izz            = 12.76;         % yaw inertia (axisymmetric)  [kg m^2]
p.x_cg           = 0.828;         % CG station from nose        [m]
p.t_mission_s    = 300.0;         % Tier-18 canonical burn time [s]

% ---------- Aerodynamics ----------
p.S_ref          = pi*(p.D_max/2)^2;  % ref area                 [m^2]
p.L_ref          = p.D_max;           % ref length              [m]
p.Cd0            = 0.06;          % zero-lift drag (slender body, skin friction + base)
p.k_wave         = 0.022;         % wave-drag coeff: Cd_w(M=2)~0.066 matches Python
p.k_spill        = 1.20;          % spillage drag multiplier (used ONLY in spillage_drag.m)
% CN_alpha(M) = a0 + a1*M + a2*M^2  (clipped to [3, 18])
p.CN_alpha_params = [3.50, 6.20, -1.05];

% ---------- Inlet / Flow ----------
p.sigma_comp        = 0.85;       % total-pressure recovery
p.beta0             = 0.30;       % bypass amplitude
p.k_sharp           = 0.30;       % bypass width  (Mach) — wider = smoother transient
p.M_start           = 1.20;       % bypass center Mach
p.eta_bypass        = 0.97;       % bleed Pt penalty
p.epsilon_spill_min = 0.07;       % min margin to choke

% ---------- Combustion ----------
p.f               = 0.025;        % fuel/air ratio
p.eta_comb        = 0.92;         % combustion efficiency
p.Q_LHV           = 43.0e6;       % Jet-A LHV                   [J/kg]
p.chi             = 1.30;         % gamma_combustion ratio param

% ---------- Nozzle ----------
p.sigma_noz       = 0.97;         % nozzle Pt recovery

% ---------- Thermal ----------
p.Q_allowable     = 50e3;         % wall heat flux limit        [W]

% ---------- Control / Autopilot (Tier-31 mode-based) ----------
% AP gains scheduled by Mach mode (set in build_ramjet_simulink_model.m).
%   Mode 1 LAUNCH (post-boost, M<1.5):    high gains, large delta_e
%   Mode 2 TRANSITION   (1.5<=M<2.0):     high gains, large delta_e
%   Mode 3 CRUISE       (M>=2.0):         nominal gains, smaller delta_e
% During boost (t<t_handoff_s) AP is rate-damping only (K_theta_kick=0)
% so the statically-stable vehicle weathercocks freely.
p.K_theta_kick    = 0.0;
p.K_q_kick        = 2.0;
p.K_theta_launch  = 0.4;          % LAUNCH/TRANSITION outer loop (Tier-31C: dropped
%                                  % from 0.8.  At boost end with gamma_lead clamped
%                                  % at 20 deg, max alpha_cmd = 8 deg -> max theta
%                                  % error ~8 deg.  K_theta=0.8 -> 6.4 deg elevator
%                                  % slam through booster mass-jettison transient
%                                  % diverged the solver; K_theta=0.4 rides it.)
p.K_q_launch      = 2.5;          % LAUNCH/TRANSITION rate damping
p.K_theta_cruise  = 1.5;          % CRUISE outer loop
p.K_q_cruise      = 2.0;          % CRUISE rate damping
p.t_handoff_s     = 4.0;          % boost -> mode-based AP transition
p.delta_e_max_launch = deg2rad(20);
p.delta_e_max_cruise = deg2rad(15);
% Aliases (legacy / non-Simulink callers)
p.K_theta         = p.K_theta_cruise;
p.K_q             = p.K_q_cruise;
p.delta_e_max     = p.delta_e_max_cruise;
p.Kp              = p.K_theta;
p.Kd              = p.K_q;

% ---------- Actuators (rate / position / first-order lag) ----------
p.act_elev.rate_lim_radps = deg2rad(200); % servo rate limit         [rad/s]
p.act_elev.tau_s          = 0.080;        % first-order lag tau      [s]
p.act_cowl.rate_lim       = 1.0;          % xi rate limit            [1/s]
p.act_cowl.tau_s          = 0.080;        % cowl actuator tau        [s]
p.act_thr.rate_lim        = 2.0;          % throttle rate limit      [1/s]
p.act_thr.tau_s           = 0.050;        % fuel valve tau           [s]

% ---------- Sensors (placeholder noise / lag — set 0 to disable) ----------
p.sens.theta_tau_s    = 0.005;
p.sens.q_tau_s        = 0.005;
p.sens.alt_tau_s      = 0.050;
p.sens.M_tau_s        = 0.020;
p.sens.enable_noise   = false;        % set true for non-ideal perturbation injection

% ---------- Fuel system (Tier-18 sized) ----------
% Adjust p.fuel.m_initial_kg to sweep fuel load.  Dry mass is held fixed
% at the as-built airframe + payload + avionics + engine + tank structure.
p.fuel.m_dry_kg       = 27.970 - 7.370;   % fixed dry weight (m_total_design - m_fuel_design)
p.fuel.m_initial_kg   = 12.000;           % chosen: endurance optimum at current AP gains (~324s vs 217s baseline)
p.m                   = p.fuel.m_dry_kg + p.fuel.m_initial_kg;   % update total
p.fuel.x_tank_m       = 1.150;            % fuel tank centroid station from nose
p.fuel.x_cg_dry_m     = 0.828;            % CG with empty tank (≈ p.x_cg)

% ---------- Fuel plumbing (Tier-32, monitoring overlay) ----------
% Sized so pump capacity exceeds peak combustion demand at M_max with margin.
% Peak mdot_fuel ~ p.f * mdot_air_max ≈ 0.025 * 8 kg/s = 0.20 kg/s. Pump cap
% sized 3× peak = 0.60 kg/s.  Tank pressure declines linearly with fill level
% (cheap blowdown approximation); regulator clamps to a fixed downstream set
% point until the tank can no longer support it.
p.fuel.pump_cap_kgps     = 0.60;          % max steady mdot the pump can deliver
p.fuel.tank_p_full_pa    = 3.0e6;         % fully-charged tank pressure   [3 MPa]
p.fuel.tank_p_min_pa     = 0.5e6;         % minimum acceptable tank pressure
p.fuel.regulator_p_set_pa = 1.5e6;        % regulator downstream setpoint [1.5 MPa]
p.fuel.injector_p_min_pa  = 1.0e6;        % min P for stable atomisation  [1.0 MPa]
p.fuel.pump_power_w_max   = 200.0;        % electrical power draw at full pump
p.fuel.pump_idle_w        = 5.0;          % idle draw when armed

% ---------- Ignition subsystem (Tier-32 scaffold) ----------
p.ign.M_min               = 0.35;         % ignition Mach lower bound
p.ign.M_max               = 3.20;         % ignition Mach upper bound
p.ign.mdot_air_min_kgps   = 0.20;         % min captured-air flow for flame hold
p.ign.mdot_fuel_min_kgps  = 0.002;        % min fuel flow for ignition/hold
p.ign.comb_p_min_pa       = 4.0e4;        % combustor pressure proxy threshold
p.ign.power_w_on          = 120.0;        % igniter power when commanded on

% ---------- Electrical power subsystem (Tier-32 scaffold) ----------
p.power.fc_w              = 40.0;         % flight computer constant draw
p.power.sensors_w         = 25.0;         % sensor suite constant draw
p.power.telemetry_w       = 15.0;         % telemetry link + logging draw
p.power.elev_servo_w_max  = 250.0;        % elevator servo max electrical draw
p.power.cowl_servo_w_max  = 180.0;        % cowl actuator max draw
p.power.thr_servo_w_max   = 120.0;        % throttle actuator max draw
p.power.battery_energy_j0 = 2.5e6;        % initial battery energy [J]
p.power.bus_v_nom         = 28.0;         % nominal DC bus voltage
p.power.bus_v_min         = 20.0;         % brownout threshold
p.power.available_w_max   = 1400.0;       % max bus deliverable power

% ---------- Mission Manager ----------
% Mission profile: vertical kick (pitch=85deg) for 1 s, then gravity-turn
% blending pitch from 85deg down to cruise (5deg) over the next ~14 s.
% Boost-to-ramjet handoff (Tier-30D): both engines overlap.
%   Booster: full thrust 0..3 s, cosine tail-off 3..5 s (centered on t_burn_s = 4)
%   Ramjet:  fuel valve opens at t = t_throttle_start_s = 2 s, full by t = 4 s
%   Cowl:    opens on same schedule as ramjet throttle (inlet ready before air
%            mass-flow is needed)
%   Net effect: vehicle has continuous axial thrust from t=0 (booster full) to
%            wherever the ramjet sustains it, no gap.
p.mis.t_kick_end_s      = 4.0;            % vertical kick attitude phase
p.mis.t_boost_end_s     = 4.0;            % nominal booster cutoff (tail-off centered here)
p.mis.t_throttle_start_s = 2.0;           % open fuel valve so ramjet is ~full by booster fade
p.mis.t_throttle_ramp_s = 2.0;            % ramp duration (matches booster tail-off width)
% Tier-30 schedule: longer pitchover (60 s vs 34 s) and shallower climb angle
% (30 deg vs 40 deg). Sandbox found pitch_end < 45 s tumbles even with the
% softened static margin; 60+ s gives the gamma vector time to bend without
% letting alpha exceed ~5 deg.
p.mis.t_pitchover_end_s = 60.0;           % theta 85 -> theta_climb over 56 s
p.mis.t_transition_end  = 90.0;           % theta_climb -> theta_cruise over next 30 s
p.mis.t_cruise_end_s    = 300.0;          % Tier-18 burn time
p.mis.theta_kick_deg    = 85.0;           % near-vertical launch (hardcoded in model IC)
p.mis.theta_climb_deg   = 30.0;           % climb-out angle after pitchover
p.mis.alpha_pitchover_deg = 0.0;          % Tier-30F: ZERO bias.  A nose-down bias
%                                          % at high q_bar drives lift downward,
%                                          % which makes gamma drop faster, which
%                                          % makes MM command theta lower, which
%                                          % drives alpha MORE negative -- positive
%                                          % feedback that diverged at t~19s with
%                                          % alpha = -6 deg.  With the boost-to-
%                                          % ramjet handoff fixed, T/W ~20 in climb
%                                          % so gravity loss is not a concern;
%                                          % pure gamma-tracking (alpha~0) is stable.
p.mis.t_alpha_ramp_s    = 6.0;            % ramp alpha bias in over this duration after kick
p.mis.theta_cruise_deg  = 5.0;            % nominal cruise pitch (altitude-hold trims around this)
p.mis.throttle_cruise   = 1.0;
% ---------- Tier-31B Mach-based pitch program ----------
p.mis.M_mode12          = 1.2;            % LAUNCH -> TRANSITION (start hard pitchover)
p.mis.M_mode_b          = 1.8;            % mid-transition breakpoint
p.mis.M_mode23          = 2.1;            % TRANSITION -> CRUISE
p.mis.gamma_mid_deg     = 45.0;           % (legacy, unused by Mach prog)
p.mis.gamma_a_deg       = 55.0;           % gamma_cmd at M=M_mode12 (1.2)
p.mis.gamma_b_deg       = 20.0;           % gamma_cmd at M=M_mode_b (1.8)
p.mis.alpha_limit_deg   = 8.0;            % hard alpha command cap
p.mis.K_gamma           = 0.4;            % gamma-error gain (rad alpha per rad gamma error)
p.mis.gamma_lead_max_deg = 20.0;          % max (gamma_cmd - gamma_meas) lead.
%                                          % At boost end the Mach schedule asks for
%                                          % gamma_cmd=20 deg while gamma_meas=83 deg
%                                          % (a 63 deg error).  Clamping the lead at
%                                          % +/-20 deg keeps the AP in a bounded
%                                          % tracking regime regardless of how fast
%                                          % Mach jumps the raw schedule.
p.mis.t_handoff_blend_s = 4.0;            % Tier-31E: smooth handoff from booster
%                                          % (theta_cmd=85 deg hard) to gamma-tracking
%                                          % law.  alpha_limit, gamma_lead_max, and
%                                          % q_cmd FF are all multiplied by smoothstep
%                                          % from 0->1 over t_kick_end_s..+blend_s,
%                                          % so at t=t_kick_end_s the new theta_cmd
%                                          % equals gamma_meas (smooth match to the
%                                          % booster hold) and the bend-over opens
%                                          % up gradually instead of a -10 deg step.
% ---------- Safety stops ----------
p.mis.safety_enable     = true;
p.mis.safety_M_max      = 4.0;
p.mis.safety_h_min      = -10.0;
p.mis.safety_gamma_abs_deg = 100.0;       % gamma should stay in [-90,+90]; 100 = blew up
% Cruise throttle modulation (Tier-30): the ramjet at full throttle drives
% the vehicle past its design Mach. In cruise we close the throttle around a
% Mach setpoint so the engine doesn't keep accelerating us into the stiff
% high-Mach pitch regime.  K_thr_M = 2.0 was tuned to fully cut throttle by
% M_target + 0.5 (softplus width 0.10) -- the original 0.5 was far too soft
% and let M climb past 4 by t~19s, hitting the brittle high-M pitch regime.
p.mis.M_target          = 2.0;            % cruise Mach setpoint (peak ramjet T/D ~ M=2.3)
p.mis.K_thr_M           = 2.0;            % throttle change per unit Mach error
p.mis.throttle_min      = 0.10;           % keep combustor lit
p.mis.throttle_max      = 1.0;
% Backward-compat alias (some old code reads p.mis.theta_boost_deg)
p.mis.theta_boost_deg   = p.mis.theta_kick_deg;

% ---------- Altitude-hold outer loop ----------
p.mis.h_target_m        = 9000.0;         % Tier-30F: cruise where the vehicle
%                                          % naturally arrives.  Forcing a dive
%                                          % from 9.5 km to 6 km at M~2 requires
%                                          % sustained negative-alpha push-over
%                                          % at very high q_bar -- exactly the
%                                          % maneuver that's brittle.  9 km gives
%                                          % gentle level-off.
p.mis.K_h               = 0.0015;         % rad theta-bias per metre h-error
p.mis.theta_bias_max    = deg2rad(10);    % cap on outer-loop pitch bias

% ---------- Booster (notebook 29 — solid strap, jettisoned at t_boost_end) ----------
p.boost.m_prop_kg     = 14.357;           % propellant mass
p.boost.m_inert_kg    = 2.534;            % inert structure (jettisoned at burnout)
p.boost.t_burn_s      = 4.0;              % burn duration
p.boost.F_thrust_N    = 8095.6;           % constant axial thrust during burn
p.boost.mdot_kgps     = 3.589;            % propellant mass-flow during burn

% ---------- Environment ----------
p.g               = 9.80665;      % gravity                     [m/s^2]
p.rho0            = 0.525;        % cruise density (8 km std)   [kg/m^3]
p.a0              = 308.0;        % cruise speed of sound       [m/s]

end
