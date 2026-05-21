function [A_thr, mdot_engine] = throat_model(M, xi, mdot_cap, p)
%THROAT_MODEL  Throat area & engine mass flow with bypass + bleed.
%   Bypass ramps from 0 outside the start window up to beta0 at M_start.
    beta = p.beta0 .* exp( -((M - p.M_start)./max(p.k_sharp,1e-3)).^2 );
    A_thr = p.A_throat_max * (1.0 - beta);                      % effective throat
    mdot_engine = mdot_cap .* (1.0 - beta) .* p.eta_bypass;
end
