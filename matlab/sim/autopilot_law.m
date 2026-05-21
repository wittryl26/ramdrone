function delta_e_cmd = autopilot_law(theta_cmd, theta_meas, q_meas, p, varargin)
%AUTOPILOT_LAW  Outer-loop pitch-attitude + inner-loop pitch-rate damping.
%   delta_e_cmd = K_theta*(theta_cmd - theta_meas) - K_q * q_meas
%
%   Tier-30 split-gain support: optional 5th argument t (seconds).
%   When provided and t < p.t_handoff_s, uses K_theta_kick/K_q_kick instead
%   of K_theta/K_q (rate-damp-only during boost).
%
%   Saturation is performed in the elevator-actuator subsystem (so the
%   autopilot can be tested independently of the actuator limit). This
%   function returns an unsaturated command.
    Kt = p.K_theta;
    Kq = p.K_q;
    if ~isempty(varargin) && isfield(p, 'K_theta_kick') && isfield(p, 't_handoff_s')
        t = varargin{1};
        if t < p.t_handoff_s
            Kt = p.K_theta_kick;
            Kq = p.K_q_kick;
        end
    end
    delta_e_cmd = Kt .* (theta_cmd - theta_meas) - Kq .* q_meas;
end
