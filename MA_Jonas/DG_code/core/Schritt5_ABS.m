% Beinhaltet Code, damit nicht zunächst "Schritt3.m" und "Schritt4.m" 
% ausgeführt werden müssen.

%% Definitionen
L = 10e-9; % 10 nm für L<<xi_0
mu = 0.1; % eV
U0 = 0; % eV
phi_werte = linspace(0, 2*pi, 101);
k_y_werte = linspace(-3/L, 3/L, 101); % 1/L

hbar = 6.582119569e-16; % eV*s
vF = 1e6; % m/s
sigma_x = [0 1; 1 0]; % Pauli-Matrix
sigma_y = [0 -1i; 1i 0];
sigma_z = [1 0; 0 -1];
Delta0 = 0.002; % eV
beta = @(E) acos(E/Delta0);

% Wellenvektoren in x-Richtung
k_x_e = @(E,k_y) sqrt(((mu-U0+E)/(hbar*vF))^2 - k_y^2);
k_x_h = @(E,k_y) sqrt(((mu-U0-E)/(hbar*vF))^2 - k_y^2);

% Propagationsmatrizen und Winkelabhängigkeiten
T_e = @(E,k_y) expm(L*(k_y*sigma_z+1i*(E+mu-U0)/(hbar*vF) * sigma_x));
T_h = @(E,k_y) expm(L*(k_y*sigma_z+1i*(mu-U0-E)/(hbar*vF) * sigma_x));

% ABS berechnen, numerisch
M_L = @(E,phi) exp(1i*phi/2)*expm(1i*beta(E)*sigma_x);
M_R = @(E,phi) exp(-1i*phi/2)*expm(-1i*beta(E)*sigma_x);
det_ABS = @(E,phi,k_y) det(T_h(E,k_y)*M_L(E,phi) - M_R(E,phi)*T_e(E,k_y));
abs_det_ABS = @(E,phi,k_y) abs(det_ABS(E,phi,k_y));

E_ABS_plus_num = zeros(length(phi_werte),length(k_y_werte));
E_ABS_minus_num = zeros(length(phi_werte),length(k_y_werte));
options = optimset('TolX', 1e-12);
for m = 1:length(k_y_werte)
    k_y = k_y_werte(m);
    for j = 1:length(phi_werte)
        phi = phi_werte(j);
        % Lösen von det(...)=0
        E_ABS_plus_num(j,m) = fminbnd(@(E) abs_det_ABS(E,phi,k_y), 0, Delta0, options);
        E_ABS_minus_num(j,m) = fminbnd(@(E) abs_det_ABS(E,phi,k_y), -Delta0, 0, options);
    end
end

% Darstellung der Energien
% Numerische Lösungen
figure
mesh(k_y_werte, phi_werte, E_ABS_plus_num)
hold on
mesh(k_y_werte, phi_werte, E_ABS_minus_num)
xlabel('k_y (m^{-1})')
ylabel('\phi (rad)')
zlabel('E_{ABS} (eV)')
% legend('Numerische Lösung E_+', 'Numerische Lösung E_-')
grid on
title('ABS-Numerische Lösungen')