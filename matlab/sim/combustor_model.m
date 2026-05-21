function [T_t, mdot_fuel] = combustor_model(mdot_engine, T_in, p)
%COMBUSTOR_MODEL  Total temperature rise from heat-of-combustion balance.
%   mdot_fuel = f * mdot_engine
%   q_dot     = mdot_fuel * eta_comb * Q_LHV
%   T_t       = T_in + q_dot / (mdot_engine * cp)
%   cp ≈ 1150 J/kg/K (hot products).
    cp = 1150.0;
    mdot_fuel = p.f .* mdot_engine;
    q_dot     = mdot_fuel .* p.eta_comb .* p.Q_LHV;
    T_t       = T_in + q_dot ./ max(mdot_engine.*cp, 1e-6);
end
