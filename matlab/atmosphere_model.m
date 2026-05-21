function atm = atmosphere_model(altitude_m, p)
%ATMOSPHERE_MODEL  Atmospheric properties at altitude.
%   atm = ATMOSPHERE_MODEL(h, p) returns rho [kg/m^3], a [m/s], mu [kg/m*s],
%   and p_inf [Pa]. For altitudes near 8 km uses the CSV-supplied constants;
%   otherwise applies an ISA approximation in the troposphere.

if nargin < 2
    p = ramdrone_params();
end

if abs(altitude_m - p.mission.cruise_alt_m) < 50
    atm.rho_kgpm3   = p.atmo.rho_kgpm3;
    atm.a_mps       = p.atmo.a_mps;
    atm.mu_kgpms    = p.atmo.mu_kgpms;
    atm.p_inf_Pa    = p.atmo.p_ambient_Pa;
    return;
end

% --- ISA troposphere (h <= 11 000 m) ---
T0  = 288.15;       % K
P0  = 101325;       % Pa
L   = 0.0065;       % K/m
R   = 287.05;       % J/(kg*K)
gma = 1.4;
g0  = 9.80665;

T   = T0 - L*altitude_m;
P   = P0 * (T/T0).^(g0/(R*L));
rho = P ./ (R*T);
a   = sqrt(gma*R*T);

% Sutherland's law for viscosity.
mu_ref = 1.716e-5;  T_ref = 273.15;  S = 110.4;
mu = mu_ref .* (T/T_ref).^1.5 .* (T_ref + S)./(T + S);

atm.rho_kgpm3 = rho;
atm.a_mps     = a;
atm.mu_kgpms  = mu;
atm.p_inf_Pa  = P;

end
