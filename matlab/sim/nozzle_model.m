function [V_exit, p_exit] = nozzle_model(T_t, p_t, p_amb, p)
%NOZZLE_MODEL  Isentropic ideally-expanded exit velocity & static pressure.
%   gamma = p.chi  (≈1.30 for hot products)
%   V_e   = sqrt( 2 cp T_t [1 - (p_amb/p_t)^((g-1)/g)] ) * sigma_noz
%   p_exit ≈ p_amb (assume ideal expansion at design)
    cp = 1150.0;
    g  = p.chi;
    pr = max(p_amb ./ max(p_t,1.0), 1e-3);
    V_exit = p.sigma_noz .* sqrt( 2*cp*T_t .* max(1.0 - pr.^((g-1)./g), 0.0) );
    p_exit = p_amb;        % matched-exit assumption
end
