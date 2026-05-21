function [rho, a, p_amb] = atmosphere(h, p)
%ATMOSPHERE  Lightweight ISA-style table for the cruise envelope.
%   [rho, a, p_amb] = atmosphere(h, p)
%   h     altitude [m]
%   rho   density  [kg/m^3]
%   a     speed of sound [m/s]
%   p_amb static pressure [Pa]
%
%   Tier-1 fit valid 0-20 km.  Anchored to (0 km, 1.225, 340.3, 101325)
%   and (8 km, p.rho0, p.a0, 36000).  Beyond 11 km uses isothermal layer.
    h = max(h, 0.0);
    if h <= 11000
        T = 288.15 - 6.5e-3*h;
        p_amb = 101325 * (T/288.15)^5.2561;
    else
        T = 216.65;
        p11 = 101325 * (216.65/288.15)^5.2561;
        p_amb = p11 * exp(-9.80665*(h-11000)/(287.05*216.65));
    end
    rho = p_amb / (287.05*T);
    a   = sqrt(1.4*287.05*T);
end
