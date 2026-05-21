function [T, T_grossN, mdot_fuel] = thrust_model(M, xi, V, rho, p_amb, mdot_engine, p)
%THRUST_MODEL  Net thrust through the full propulsion chain.
%   T = mdot_engine*(V_exit - V) + (p_exit - p_amb)*A_exit
%
%   mdot_engine MUST be supplied by the caller (typically computed via
%   capture_model -> throat_model) so that mass-flow closure is honest
%   between the spillage model and the thrust model.
    % Free-stream static temperature from atmosphere (rho, p_amb -> T via R)
    R_air = 287.05;
    T_inf = max(p_amb ./ max(rho.*R_air, 1e-3), 180);    % static T floor
    T_t_inlet = T_inf .* (1 + 0.2.*M.^2) .* p.sigma_comp;
    [T_t_exit, mdot_fuel] = combustor_model(mdot_engine, T_t_inlet, p);
    p_t = p.sigma_comp .* p_amb .* (1 + 0.2.*M.^2).^(1.4/0.4);
    [V_exit, p_exit] = nozzle_model(T_t_exit, p_t, p_amb, p);
    T_grossN = mdot_engine.*V_exit + (p_exit - p_amb).*p.A_exit;
    T        = T_grossN - mdot_engine.*V;
end
