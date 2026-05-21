function mode = flight_mode_logic(t, M_meas, h_meas, fuel_mass_meas, p)
%FLIGHT_MODE_LOGIC  Lightweight avionics mode selector.
%  Mode codes:
%    1 LAUNCH, 2 IGNITION, 3 TRANSITION, 4 CRUISE, 5 FUEL_LOW, 6 ABORT

    if h_meas < p.mis.safety_h_min
        mode = 6;
        return;
    end

    if fuel_mass_meas <= max(0.25, 0.05 * p.fuel.m_initial_kg)
        mode = 5;
        return;
    end

    if t < p.mis.t_kick_end_s
        mode = 1;
    elseif M_meas < p.mis.M_mode12
        mode = 2;
    elseif M_meas < p.mis.M_mode23
        mode = 3;
    else
        mode = 4;
    end
end
