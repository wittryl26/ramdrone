function [theta_meas, q_meas, M_meas, h_meas, fuel_mass_meas, xi_meas, ...
          delta_e_meas, gamma_meas, qbar_meas, alpha_meas] = ...
    sensor_model(t, state, M, alpha, h, fuel_mass, xi_actual, delta_e_actual, q_bar)
%SENSOR_MODEL  Non-ideal sensor model: first-order lag + smooth perturbation
%and quantization. IMPORTANT: this function must be side-effect free for
%implicit solvers; do not keep call-history state here.

    xtrue = [state(4); state(3); M; h; fuel_mass; xi_actual; delta_e_actual; q_bar; alpha];

        try
            p = evalin('base','p');
            noise_on = isfield(p,'sens') && isfield(p.sens,'enable_noise') && p.sens.enable_noise;
        catch
            noise_on = false;
        end

        if noise_on
            % Smooth pseudo-noise (continuous in time) to preserve solver speed.
            n = [deg2rad(0.03)*sin(2*pi*17.0*t + 0.1); ...
                 deg2rad(0.08)*sin(2*pi*21.0*t + 0.7); ...
                 0.003*sin(2*pi*11.0*t + 0.3); ...
                 0.40*sin(2*pi*3.0*t + 1.1); ...
                 0.01*sin(2*pi*1.5*t + 0.2); ...
                 0.002*sin(2*pi*13.0*t + 2.0); ...
                 deg2rad(0.03)*sin(2*pi*19.0*t + 0.9); ...
                 15.0*sin(2*pi*7.0*t + 0.5); ...
                 deg2rad(0.03)*sin(2*pi*16.0*t + 1.7)];
               xm = xtrue + n;

            % Quantization (optional but useful for controller realism).
            q = [deg2rad(0.01); deg2rad(0.02); 0.001; 0.10; 0.01; 0.001; deg2rad(0.01); 10.0; deg2rad(0.01)];
            xm = round(xm ./ q) .* q;
        else
            xm = xtrue;
        end

    theta_meas     = xm(1);
    q_meas         = xm(2);
    M_meas         = max(xm(3), 0.01);
    h_meas         = xm(4);
    fuel_mass_meas = max(xm(5), 0.0);
    xi_meas        = min(max(xm(6), 0.0), 1.0);
    delta_e_meas   = xm(7);
    qbar_meas      = max(xm(8), 0.0);
    alpha_meas     = xm(9);
    gamma_meas     = theta_meas - alpha_meas;
end
