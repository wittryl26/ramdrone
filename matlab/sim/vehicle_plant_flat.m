function [xdot, M, alpha, h, mdot_fuel, T, D, mdot_air, q_bar] = vehicle_plant_flat(t, x, u_in, p)
%VEHICLE_PLANT_FLAT  Thin wrapper around vehicle_plant that returns the
%   handful of telemetry fields Simulink needs as separate scalars (rather
%   than a struct), so the calling MATLAB Function block can run with
%   coder.extrinsic and still pin its output sizes/types.
    [xd, y]   = vehicle_plant(t, x, u_in, p);
    xdot      = xd;
    M         = y.M;
    alpha     = y.alpha;
    h         = y.h;
    mdot_fuel = y.mdot_fuel;
    T         = y.T;
    D         = y.D;
    mdot_air  = y.mdot_air;
    q_bar     = y.q_bar;
end
