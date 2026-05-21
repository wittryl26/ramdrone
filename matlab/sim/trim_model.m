function [alpha_trim, delta_trim] = trim_model(M, h, p)
%TRIM_MODEL  Solve for steady level-flight (1-g) alpha and elevator.
%   Closed-form linear trim:
%     L = m*g            ->  alpha_trim = m*g / (q_bar*S*CN_a)
%     M = 0              ->  delta_trim = -Cm_alpha*alpha / Cm_de
    [rho, a, p_amb] = atmosphere(h, p);                                 %#ok<ASGLU>
    V     = M * a;
    q_bar = 0.5*rho*V*V;
    CN_a  = polyval(fliplr(p.CN_alpha_params), M);
    CN_a  = min(max(CN_a, 3.0), 18.0);
    alpha_trim = (p.m*p.g) / max(q_bar*p.S_ref*CN_a, 1e-3);

    x_cp = (0.55 + 0.07*min(max((M-0.8)/2.2, 0), 1)) * p.L_total;
    sm   = (x_cp - p.x_cg) / p.L_ref;
    Cm_alpha = -CN_a * sm;
    Cm_de    = -10.5;
    delta_trim = -Cm_alpha*alpha_trim / Cm_de;
    delta_trim = min(max(delta_trim, -p.delta_e_max), p.delta_e_max);
end
