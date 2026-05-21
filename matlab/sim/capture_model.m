function [A_cap, mdot_cap] = capture_model(M, xi, rho, V, p)
%CAPTURE_MODEL  Inlet capture area and mass flow.
%   xi in [0,1] is the cowl translation fraction (0 = retracted, 1 = full).
%   A_cap  = phi(M) * (xi-modulated capture area)
%   mdot   = rho * V * A_cap
    phi = capture_efficiency(M);
    % Capture area scales linearly with cowl extension; xi=0 gives ~30%
    A_cap = p.A_capture_max * (0.30 + 0.70*xi) * phi;
    mdot_cap = rho .* V .* A_cap;
end

function phi = capture_efficiency(M)
%CAPTURE_EFFICIENCY  Smooth fraction of free-stream tube actually captured.
    % 0 at M=0, ramps up through M=1, asymptotes to 1.0 above M~2.
    phi = 0.15 + 0.85*tanh(max(M-0.5, 0));
end
