function delta_e = control_law(theta_cmd, theta, q_pitch, p)
%CONTROL_LAW  PD pitch autopilot with elevator saturation.
%   delta_e = sat( Kp*(theta_cmd - theta) - Kd*q_pitch , ±delta_e_max )
    e = theta_cmd - theta;
    delta_e = p.Kp*e - p.Kd*q_pitch;
    delta_e = min(max(delta_e, -p.delta_e_max), p.delta_e_max);
end
