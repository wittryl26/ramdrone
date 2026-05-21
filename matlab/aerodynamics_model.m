function aero = aerodynamics_model(M, atm, p)
%AERODYNAMICS_MODEL  Drag breakdown vs. Mach.
%   aero = AERODYNAMICS_MODEL(M, atm, p) returns Reynolds number, friction,
%   wave, base, and transonic drag components and totals as columns matching
%   the CSV "Mach sweep" table. M can be a vector.

M     = M(:);
V     = M .* atm.a_mps;
rho   = atm.rho_kgpm3;
mu    = atm.mu_kgpms;
L     = p.geom.L_total_m;
A_ref = p.aero.A_ref_m2;

% Reynolds number on body length.
Re = (rho .* V .* L) ./ mu;

% Skin-friction coefficient: Schlichting flat-plate (turbulent).
Cf = 0.455 ./ (log10(max(Re,1)).^2.58);

% Friction drag referenced to A_ref via wetted-area ratio.
geom = geometry_model(p);
Cd_friction = Cf .* geom.S_wet_m2 ./ A_ref;

% Wave drag (constant from CSV).
Cd_wave = p.aero.Cd_wave * ones(size(M));

% Base drag (CSV had #ERROR! — use p_ambient == p_exit ⇒ 0).
Cp_base = -(p.aero.p_exit_Pa - atm.p_inf_Pa) ./ (0.5 * rho .* V.^2);
Cd_base = max(Cp_base, 0) .* (geom.A_base_m2 ./ A_ref);

% Transonic bump: ΔCd_max * exp( -((M-1)^2) / σ^2 ).
sigma = p.aero.transonic_k * (L/p.geom.D_max_m)^p.aero.transonic_alpha ...
        * p.aero.A_smooth_ratio;
Cd_transonic = p.aero.dCd_max .* exp( -((M-1).^2) ./ sigma^2 );

% Total.
Cd_total = Cd_friction + Cd_wave + Cd_base + Cd_transonic;
q        = 0.5 .* rho .* V.^2;
D        = q .* A_ref .* Cd_total;

aero.M            = M;
aero.V_mps        = V;
aero.rho_kgpm3    = rho * ones(size(M));
aero.Re           = Re;
aero.Cf           = Cf;
aero.Cd_friction  = Cd_friction;
aero.Cd_wave      = Cd_wave;
aero.Cd_base      = Cd_base;
aero.sigma        = sigma;
aero.Cd_transonic = Cd_transonic;
aero.Cd_total     = Cd_total;
aero.q_Pa         = q;
aero.A_ref_m2     = A_ref;
aero.D_N          = D;

end
