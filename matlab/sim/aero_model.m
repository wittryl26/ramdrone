function [D, L, CN_a] = aero_model(M, alpha, q_bar, f_spill, p)
%AERO_MODEL  Drag, lift, and CN_alpha for the airframe.
%   D = q_bar*S*(Cd0 + k_wave*max(M^2-1,0) + k_spill*f_spill + CN_a*alpha^2)
%   L = q_bar*S*CN_a*alpha
    CN_a = polyval(fliplr(p.CN_alpha_params), M);
    CN_a = min(max(CN_a, 3.0), 18.0);
    % Smooth wave-drag onset at M=1 via softplus(M^2-1) with width w.
    %   softplus(x) = w * log(1 + exp(x/w))  ~ max(x,0) for |x|>>w
    w_M    = 0.05;
    arg    = (M.^2 - 1.0) ./ w_M;
    sp     = w_M .* log1p(exp(min(arg, 50)));   % clip to avoid overflow
    Cd_w   = p.k_wave .* sp;
    % Note: spillage drag is accounted for via momentum loss in spillage_drag.m;
    % do NOT add k_spill*f_spill here (double-count bug fixed).
    Cd   = p.Cd0 + Cd_w + CN_a.*alpha.^2;
    D = q_bar .* p.S_ref .* Cd;
    L = q_bar .* p.S_ref .* CN_a .* alpha;
end
