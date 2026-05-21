function xi_cmd = cowl_command(M_meas, xi_use_schedule, p)
%COWL_COMMAND  Blend full-open (xi=1) with open-loop xi_schedule(M).
    xi_sched = xi_schedule(M_meas, p);
    xi_cmd   = (1 - xi_use_schedule) * 1.0 + xi_use_schedule * xi_sched;
    xi_cmd   = min(max(xi_cmd, 0.0), 1.0);
end
