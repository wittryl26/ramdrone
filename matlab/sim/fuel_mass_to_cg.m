function [m_inst, x_cg_inst, fuel_mass] = fuel_mass_to_cg(m_fuel_consumed, p)
%FUEL_MASS_TO_CG  Convert running fuel-burn integrator state into instantaneous
%   vehicle mass, CG location, and remaining fuel mass.
    fuel_mass = max(p.fuel.m_initial_kg - m_fuel_consumed, 0.0);
    m_inst = p.fuel.m_dry_kg + fuel_mass;
    x_cg_inst = (p.fuel.m_dry_kg * p.fuel.x_cg_dry_m + ...
                 fuel_mass     * p.fuel.x_tank_m) / max(m_inst, 1e-3);
end
