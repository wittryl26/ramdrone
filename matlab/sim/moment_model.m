function M_pitch = moment_model(M, alpha, q_pitch, delta_e, V, q_bar, p)
%MOMENT_MODEL  Pitch moment about CG.
%   M_pitch = q_bar*S*L_ref*( -CN_a*(x_cp-x_cg)/L_ref*alpha
%                             + Cm_de*delta_e
%                             + Cmq*q_hat )
%   x_cp(M) is a simple linear ramp from 0.55 L (subsonic) to 0.62 L (M=3).
%   Cmq ≈ -200/rad for slender axisymmetric body with fins.
    CN_a = polyval(fliplr(p.CN_alpha_params), M);
    CN_a = min(max(CN_a, 3.0), 18.0);
    % Tier-30 static-margin reduction.  The original (0.55, 0.07) ramp gave
    % subsonic sm = 2.30 cal and high-M sm = 3.12 cal, which leaves the
    % +/-10 deg elevator (Cm_de = 10.5) with only ~2 deg of controllable
    % alpha at high Mach -- the closed loop diverges as soon as a small
    % perturbation eats that margin.  New (0.48, 0.035) ramp:
    %     subsonic sm = 1.47 cal,  high-M sm = 1.88 cal
    % which matches typical tail-controlled missile values and gives the
    % AP ~5 deg of alpha headroom before elevator saturation.
    x_cp = (0.48 + 0.035*min(max((M-0.8)/2.2, 0), 1)) * p.L_total;
    sm   = (x_cp - p.x_cg) / p.L_ref;        % static margin (per L_ref)

    Cm_alpha = -CN_a * sm;
    Cm_de    = +10.5;                        % +delta_e_cmd = nose-up (matches autopilot sign)
    Cmq      = -200.0;
    qhat     = q_pitch * p.L_ref / max(2*V, 1.0);

    Cm = Cm_alpha*alpha + Cm_de*delta_e + Cmq*qhat;
    M_pitch = q_bar * p.S_ref * p.L_ref * Cm;
end
