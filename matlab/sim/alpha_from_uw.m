function alpha = alpha_from_uw(u, w)
%ALPHA_FROM_UW  Body-axis angle of attack from forward/vertical velocity.
%   Uses true atan2 so a tail-first state (u<0) reports |alpha|>90 deg
%   instead of being silently clamped to ~0.
    if abs(u) < 1e-3 && abs(w) < 1e-3
        alpha = 0.0;
    else
        alpha = atan2(w, u);
    end
end
