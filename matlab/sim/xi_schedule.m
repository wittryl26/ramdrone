function xi = xi_schedule(M, p)
%XI_SCHEDULE  Cowl translation command vs Mach (C^infty smooth).
%   Built from logistic blends so the implicit solver sees no derivative
%   breaks. Same shape as the original piecewise schedule:
%     M < 0.8        : xi -> 1.0    (full open, no useful capture)
%     0.8 < M < 1.2  : xi -> 0.30   (close down through start window)
%     1.2 < M < 2.5  : xi ramps 0.30 -> 0.60 (open as Mach climbs)
%     M > 2.5        : xi -> 1.0    (open back up at high Mach)
    Ms = p.M_start;                     % nominally 1.20
    w  = 0.10;                          % blend width in Mach
    s1 = 0.5*(1 + tanh((M - 0.8)/w));   % 0 below 0.8, 1 above
    s2 = 0.5*(1 + tanh((M - Ms)/w));    % 0 below Ms,  1 above
    s3 = 0.5*(1 + tanh((M - 2.5)/w));   % 0 below 2.5, 1 above
    xi_lo  = 1.0;                                              % M < 0.8
    xi_mid = 1.0 - 0.7*min(max((M-0.8)/max(Ms-0.8,0.1),0),1);  % closes 1.0 -> 0.30
    xi_hi1 = 0.30 + 0.30*min(max((M-Ms)/max(2.5-Ms,0.1),0),1); % opens 0.30 -> 0.60
    xi_hi2 = 1.0;                                              % M > 2.5
    xi = (1-s1)*xi_lo + s1*((1-s2)*xi_mid + s2*((1-s3)*xi_hi1 + s3*xi_hi2));
    xi = min(max(xi, 0.0), 1.0);
end
