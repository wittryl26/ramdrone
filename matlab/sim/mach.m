function M = mach(V, a)
%MACH  Mach number from speed and local speed of sound.
    M = V ./ max(a, 1.0);
end
