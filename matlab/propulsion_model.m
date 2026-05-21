function prop = propulsion_model(thrust_required_N, V_mps, p)
%PROPULSION_MODEL  Thrust, power, and fuel-flow estimates.
%   prop = PROPULSION_MODEL(T_req, V, p) computes propulsive power and
%   fuel mass flow given a required thrust and flight velocity using the
%   SFC method from the CSV.

prop.T_required_N      = thrust_required_N(:);
prop.V_mps             = V_mps(:);
prop.P_required_W      = prop.T_required_N .* prop.V_mps;
prop.P_required_kW     = prop.P_required_W / 1000;

% SFC is in kg / (N * hr).
prop.mfuel_kg_per_hr   = p.prop.SFC_kg_per_Nhr .* prop.T_required_N;
prop.mfuel_kg_per_s    = prop.mfuel_kg_per_hr / 3600;

end
