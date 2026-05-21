function [theta_meas, q_meas, M_meas, alpha_meas, h_meas] = ...
        sensor_passthrough(theta, q, M, alpha, h)
%SENSOR_PASSTHROUGH  Ideal-sensor wrapper used by Simulink wrapper block.
%   First-order lag and noise are added by Simulink primitives outside
%   this function (Transfer Fcn + Band-Limited White Noise). Keeping the
%   "physical" measurement chain explicit makes it easy to swap in IMU /
%   ADS noise models later.
    theta_meas = theta;
    q_meas     = q;
    M_meas     = M;
    alpha_meas = alpha;
    h_meas     = h;
end
