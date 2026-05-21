function f_spill = spillage_frac(mdot_cap, mdot_engine)
%SPILLAGE_FRAC  Fraction of captured air that spills overboard.
    if mdot_cap <= 1e-9
        f_spill = 0.0;
    else
        f_spill = max(0.0, (mdot_cap - mdot_engine) ./ mdot_cap);
    end
end
