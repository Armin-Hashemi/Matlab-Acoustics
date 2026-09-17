% porous_absorption_JCAL.m
% Sound absorption coefficient of a rigid-backed porous layer using the
% Johnson-Champoux-Allard-Lafarge (JCAL) model, formulated via dynamic
% viscous permeability q(omega) and dynamic thermal permeability
% q'(omega).
%
% Source: Cox, T.J. and D'Antonio, P., "Acoustic Absorbers and
% Diffusers: Theory, Design and Application," 3rd ed., CRC Press,
% Chapter 6, 6.5.3 Semi-phenomenological models (Eqs. 6.26-6.34), pp. 208-209.
%
% Author: Armin Hashemi
clear
clc
f = linspace(50, 8000, 500);   % [Hz]
omega = 2*pi*f;
% Air properties
rho0   = 1.213;         % air density [kg/m^3]
c0     = 343.0;         % speed of sound [m/s]
eta    = 1.84e-5;       % dynamic viscosity of air [Pa.s]
kappa  = 2.41e-2;       % thermal conductivity of air [W/(m.K)]
cp     = 1.01e3;        % specific heat capacity of air at const. pressure [J/(kg.K)]
gam    = 1.4;           % ratio of specific heats
P0     = 101320;        % atmospheric pressure [N/m^2]

% Porous material (JCAL) parameters -----------------
sigma_f   = 20000;      % flow resistivity [Pa.s/m^2]
phi       = 0.98;       % porosity
alpha_inf = 1.05;       % tortuosity (high-frequency limit)
Lambda    = 100e-6;     % viscous characteristic length [m]
Lambda_p  = 200e-6;     % thermal characteristic length [m]
q0p       = 1e-8;       % static thermal permeability q0' [m^2]
D         = 0.05;       % thickness of porous layer [m]

% Static viscous permeability
% q0 = eta/sigma                                            (Eq. 6.29)
q0 = eta/sigma_f;

% Viscous characteristic frequency
omega_v = eta*phi/(alpha_inf*q0*rho0);                    % (Eq. 6.27)

% Viscous shape factor
Mv = 8*q0*alpha_inf/(phi*Lambda^2);                       % (Eq. 6.28)

% Dynamic viscous permeability
q = q0*(1i*omega/omega_v + sqrt(1 + 1i*omega*Mv/(2*omega_v))).^(-1); % (Eq. 6.26)

% Thermal characteristic frequency
omega_t = kappa*phi/(cp*rho0*q0p);                        % (Eq. 6.31)

% Thermal shape factor
Mt = 8*q0p/(phi*Lambda_p^2);                              % (Eq. 6.32)

% Dynamic thermal permeability (q'=qp)
                                                           % (Eq. 6.30)
qp = q0p*(1i*omega/omega_t + sqrt(1 + 1i*omega*Mt/(2*omega_t))).^(-1);

% Effective (dynamic) density of the porous material
rho_e = eta./(1i*omega.*q);                                % (Eq. 6.33)

% Effective (dynamic) bulk modulus of air in the material
                                                           % (Eq. 6.34)
K_e = (gam*P0/phi) .* (gam - (gam-1)*1i*omega*rho0*cp.*qp/(kappa*phi)).^(-1);

% Characteristic impedance of the material
zc = sqrt(K_e.*rho_e);                                     % (Eq. 6.24)

% Propagation wavenumber
k = omega.*sqrt(rho_e./K_e);                               % (Eq. 6.25)

% Surface impedance of rigidly-backed layer of thickness D
Zs = -1i*zc.*cot(k*D);

% Normal-incidence energy absorption coefficient
alpha = 1 - abs((Zs - rho0*c0)./(Zs + rho0*c0)).^2;

figure('Color','w');
semilogx(f, alpha, 'LineWidth', 1.8);
grid on;
xlabel('Frequency (Hz)');
ylabel('Absorption coefficient \alpha');
title('Porous Absorber - Normal Incidence Absorption (JCAL model)');
ylim([0 1]);
xlim([f(1) f(end)]);
% Annotate peak
[alpha_max, idx_max] = max(alpha);
hold on;
plot(f(idx_max), alpha_max, 'ro', 'MarkerFaceColor','r');
text(f(idx_max), alpha_max-0.05, ...
    sprintf('  f_{peak} = %.0f Hz, \\alpha_{max} = %.3f', f(idx_max), alpha_max));
%% ---------------- Print summary -----------------------------------
fprintf('--- JCAL Material Parameters ---\n');
fprintf('Flow resistivity sigma = %.0f Pa.s/m^2\n', sigma_f);
fprintf('Porosity phi = %.2f\n', phi);
fprintf('Tortuosity alpha_inf = %.2f\n', alpha_inf);
fprintf('Lambda = %.1f um, Lambda_p = %.1f um\n', Lambda*1e6, Lambda_p*1e6);
fprintf('Static thermal permeability q0p = %.2e m^2\n', q0p);
fprintf('Thickness D = %.1f mm\n', D*1e3);
fprintf('--- Result ---\n');
fprintf('Peak absorption alpha_max = %.3f at f = %.1f Hz\n', alpha_max, f(idx_max));
