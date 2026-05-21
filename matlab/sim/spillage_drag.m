function D_spill = spillage_drag(f_spill, mdot_cap, V, p)
%SPILLAGE_DRAG  Momentum loss of un-ingested stream-tube.
%   D_spill = k_spill * f_spill * mdot_cap * V
    D_spill = p.k_spill .* f_spill .* mdot_cap .* V;
end
