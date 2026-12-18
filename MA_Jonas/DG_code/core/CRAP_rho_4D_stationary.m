% Stationäre Lösung über LVNE, Betrachtung idealer Andreev-Reflexionen, 
% ABS zunächst 0 bis Lösung für Energien in 4D gefunden

tic;
%% Parameter
phi_Ziel = 0;
k_y_Ziel = 0; % Möglicher Bereich: -3e8 bis 3e8
n = 1; % Energiezweig auswählen
mu = 0.01;
U0 = 0; % konstantes Potential

horizontal = 2;
vertikal = 2;
K_X = horizontal;
K_xi = vertikal;
K_Y = horizontal;
K_eta = vertikal;
K_p = K_X*K_xi;
K_q = K_Y*K_eta;
K = K_X*K_xi*K_Y*K_eta;

L = 10e-9; % 10 nm für L<<xi_0
k_X = 2e7; % Erster einfacher Test
k_Y = 2e7;
hbar = 6.582119569e-16; % eV*s
Delta0 = 0.002; % eV
vF = 1e6; % m/s
phi_werte = linspace(0, 2*pi, 101);
k_y_werte = linspace(-3/L, 3/L, 101);
[~,j] = min(abs(phi_werte-phi_Ziel)); % Index in phi_werte holen, der phi_Ziel
% am nähesten ist
[~,m] = min(abs(k_y_werte-k_y_Ziel));
%E_ABS = cat(3, E_ABS_plus_num, E_ABS_minus_num);
phi = phi_werte(j);
% k_y = k_y_werte(m);
% k_Y = k_y;

E = 0; % E_ABS(j,m,n);
phi_X_L = -phi/2;
phi_X_R = phi/2;
phi_Y_L = 0;
phi_Y_R = 0;
n_L = -1;
n_R = 1;
N = 1; % Polynomgrad des DG-Ansatzes, N+1 Knoten

sigma_x = [0 1; 1 0];
sigma_y = [0 -1i; 1i 0];
B = [(U0-mu)*speye(2), zeros(2); zeros(2), -(U0-mu)*speye(2)];
B1 = B; % anpassbar, zunächst Notation für Gleichheit mit PDF
B2 = B;

% E: zugehörige ABS-Energie, hier erst mal 0 (s.o.)
beta = acos(E/Delta0);
M_X_L = exp(-1i*phi_X_L) * expm(-1i*beta*n_L*sigma_x);
M_X_R = exp(-1i*phi_X_R) * expm(-1i*beta*n_R*sigma_x);
M_Y_L = expm(-1i*beta*n_L*sigma_y);
M_Y_R = expm(-1i*beta*n_R*sigma_y);
Q_X_L = [zeros(2), M_X_L'; M_X_L, zeros(2)];
Q_X_R = [zeros(2), M_X_R'; M_X_R, zeros(2)];
Q_Y_L = [zeros(2), M_Y_L'; M_Y_L, zeros(2)];
Q_Y_R = [zeros(2), M_Y_R'; M_Y_R, zeros(2)];
mathQ_X_L = kron((Q_X_L').', Q_X_L);
mathQ_Y_L = kron((Q_Y_L').', Q_Y_L);
mathQ_X_R = kron((Q_X_R').', Q_X_R);
mathQ_Y_R = kron((Q_Y_R').', Q_Y_R);

%% Matrizen
e_L = zeros(N+1,1);
e_L(1) = 1;
e_R = zeros(N+1,1);
e_R(end) = 1;
e_u = e_L;
e_o = e_R;
I_N = speye(N+1);

% Da die Struktur durch eta kronecker xi kronecker Y kronecker X gegeben
% ist, berechnen sich die Extraktionsmatrizen über Kroneckerprodukte von
% der Einheitsmatrix und dem jeweiligen Einheitsvektor an der
% entsprechenden Stelle
E_X_L = kron(I_N, kron(I_N, kron(I_N, e_L))); 
E_X_R = kron(I_N, kron(I_N, kron(I_N, e_R)));
E_Y_L = kron(I_N, kron(I_N, kron(e_L, I_N)));
E_Y_R = kron(I_N, kron(I_N, kron(e_R, I_N)));
E_xi_u = kron(I_N, kron(e_u, kron(I_N, I_N)));
E_xi_o = kron(I_N, kron(e_o, kron(I_N, I_N)));
E_eta_u = kron(e_u, kron(I_N, kron(I_N, I_N)));
E_eta_o = kron(e_o, kron(I_N, kron(I_N, I_N)));
e_K_X_L = zeros(K_X, 1);
e_K_X_L(1) = 1;
e_K_X_R = zeros(K_X, 1);
e_K_X_R(end) = 1;
e_K_Y_L = zeros(K_Y, 1);
e_K_Y_L(1) = 1;
e_K_Y_R = zeros(K_Y, 1);
e_K_Y_R(end) = 1;

A_x = vF*[sigma_x, zeros(2); zeros(2), -sigma_x];
A_y = vF*[sigma_y, zeros(2); zeros(2), -sigma_y];

A_X = 1/2*(kron(speye(4),A_x) + kron(A_x.',speye(4)));
A_xi = kron(speye(4),A_x) - kron(A_x.',speye(4));
A_Y = 1/2*(kron(speye(4),A_y) + kron(A_y.',speye(4)));
A_eta = kron(speye(4),A_y) - kron(A_y.',speye(4));

[EV_A_X,EW_A_X] = eig(full(A_X));
lambda_A = diag(EW_A_X);
A_X_plus  = EV_A_X*diag(max(lambda_A,0))*EV_A_X';
A_X_minus = EV_A_X*diag(min(lambda_A,0))*EV_A_X';

[EV_A_xi,EW_A_xi] = eig(full(A_xi));
lambda_A = diag(EW_A_xi);
A_xi_plus  = EV_A_xi*diag(max(lambda_A,0))*EV_A_xi';
A_xi_minus = EV_A_xi*diag(min(lambda_A,0))*EV_A_xi';

[EV_A_Y,EW_A_Y] = eig(full(A_Y));
lambda_A = diag(EW_A_Y);
A_Y_plus  = EV_A_Y*diag(max(lambda_A,0))*EV_A_Y';
A_Y_minus = EV_A_Y*diag(min(lambda_A,0))*EV_A_Y';

[EV_A_eta,EW_A_eta] = eig(full(A_eta));
lambda_A = diag(EW_A_eta);
A_eta_plus  = EV_A_eta*diag(max(lambda_A,0))*EV_A_eta';
A_eta_minus = EV_A_eta*diag(min(lambda_A,0))*EV_A_eta';


%% DG-Matrizen
L_X = L; % Gleiche Längen für erstes einfaches Modell
L_Y = L;
L_xi = L;
L_eta = L;
d_X = L_X/K_X;
d_xi = L_xi/K_xi;
d_Y = L_Y/K_Y;
d_eta = L_eta/K_eta;

r = JacobiGL(0,0,N); % Berechnung der DG-Knoten: Vektor r=(-1,1)^T
V = Vandermonde1D(N,r); % Vandermondematrix
D = Dmatrix1D(N,r,V); % Ableitungsmatrix
M = inv(V*V'); % Massematrix

M_X = (d_X/2)*M;
M_xi = (d_xi/2)*M;
M_Y = (d_Y/2)*M;
M_eta = (d_eta/2)*M;
S_X = (2/d_X)*M_X*D;
S_xi = (2/d_xi)*M_xi*D;
S_Y = (2/d_Y)*M_Y*D;
S_eta = (2/d_eta)*M_eta*D;

%% Zusammensetzen von L_BdG
L_0 = kron(M_eta, kron(M_xi, kron(M_Y, kron(S_X, A_X)))) + ...
    kron(M_eta, kron(M_xi, kron(S_Y, kron(M_X, A_Y)))) + ...
    kron(M_eta, kron(S_xi, kron(M_Y, kron(M_X, A_xi)))) + ...
    kron(S_eta, kron(M_xi, kron(M_Y, kron(M_X, A_eta)))) - ...
    1/(1i*hbar)*kron(M_eta, kron(M_xi, kron(M_Y, kron(M_X, ...
    (kron(speye(4),B1) - kron(B2.',speye(4))))))) - ...
    kron(E_X_R*kron(M_eta, kron(M_xi,M_Y))*E_X_R.', A_X_minus) + ...
    kron(E_X_L*kron(M_eta, kron(M_xi,M_Y))*E_X_L.', A_X_plus) - ...
    kron(E_Y_R*kron(M_eta, kron(M_xi,M_X))*E_Y_R.', A_Y_minus) + ...
    kron(E_Y_L*kron(M_eta, kron(M_xi,M_X))*E_Y_L.', A_Y_plus) - ...
    1/2*kron(E_xi_o*kron(M_eta, kron(M_Y,M_X))*E_xi_o.', A_xi) + ...
    1/2*kron(E_xi_u*kron(M_eta, kron(M_Y,M_X))*E_xi_u.', A_xi) - ...
    1/2*kron(E_eta_o*kron(M_xi, kron(M_Y,M_X))*E_eta_o.', A_eta) + ...
    1/2*kron(E_eta_u*kron(M_xi, kron(M_Y,M_X))*E_eta_u.', A_eta);
L_X_R = kron(E_X_R*kron(M_eta, kron(M_xi,M_Y))*E_X_L.', A_X_minus);
L_X_L = -kron(E_X_L*kron(M_eta, kron(M_xi,M_Y))*E_X_R.', A_X_plus);
L_xi_o = 1/2*kron(E_xi_o*kron(M_eta, kron(M_Y,M_X))*E_xi_u.', A_xi);
L_xi_u = -1/2*kron(E_xi_u*kron(M_eta, kron(M_Y,M_X))*E_xi_o.', A_xi);
L_Y_R = kron(E_Y_R*kron(M_eta, kron(M_xi,M_X))*E_Y_L.', A_Y_minus);
L_Y_L = -kron(E_Y_L*kron(M_eta, kron(M_xi,M_X))*E_Y_R.', A_Y_plus);
L_eta_o = 1/2*kron(E_eta_o*kron(M_xi, kron(M_Y,M_X))*E_eta_u.', A_eta);
L_eta_u = -1/2*kron(E_eta_u*kron(M_xi, kron(M_Y,M_X))*E_eta_o.', A_eta);

B_X_R = kron(E_X_R*(kron(M_eta, kron(M_xi,M_Y)))*E_X_R.', A_X_minus*mathQ_X_R);
B_X_L = -kron(E_X_L*(kron(M_eta, kron(M_xi,M_Y)))*E_X_L.', A_X_plus*mathQ_X_L);
B_Y_R = kron(E_Y_R*(kron(M_eta, kron(M_xi,M_X)))*E_Y_R.', A_Y_minus*mathQ_Y_R);
B_Y_L = -kron(E_Y_L*(kron(M_eta, kron(M_xi,M_X)))*E_Y_L.', A_Y_plus*mathQ_Y_L);

% Umwandlung in Sparse-Matrizen
L_0 = sparse(L_0);
L_X_R = sparse(L_X_R);
L_X_L = sparse(L_X_L);
L_xi_o = sparse(L_xi_o);
L_xi_u = sparse(L_xi_u);
L_Y_R = sparse(L_Y_R);
L_Y_L = sparse(L_Y_L);
L_eta_o = sparse(L_eta_o);
L_eta_u = sparse(L_eta_u);
B_X_R = sparse(B_X_R);
B_X_L = sparse(B_X_L);
B_Y_R = sparse(B_Y_R);
B_Y_L = sparse(B_Y_L);

% Hilfsmatrizen für Aufbau der Blockmatrizen
T_X_plus = sparse(diag(ones(K_X-1,1),1));
T_X_minus = T_X_plus.';
T_Y_plus = sparse(diag(ones(K_Y-1,1),1));
T_Y_minus = T_Y_plus.';
T_xi_plus = sparse(diag(ones(K_xi-1,1),1));
T_xi_plus(K_xi,1) = exp(1i*k_X*L_X);
T_xi_minus = T_xi_plus';
T_eta_plus = sparse(diag(ones(K_eta-1,1),1));
T_eta_plus(K_eta,1) = exp(1i*k_Y*L_Y);
T_eta_minus = T_eta_plus';
D_X_L = sparse(e_K_X_L * e_K_X_L.');
D_X_R = sparse(e_K_X_R * e_K_X_R.');
D_Y_L = sparse(e_K_Y_L * e_K_Y_L.');
D_Y_R = sparse(e_K_Y_R * e_K_Y_R.');
C_xi_o = kron(speye(K_X),L_xi_o);
C_xi_u = kron(speye(K_X),L_xi_u);
C_Y_R = kron(speye(K_p), L_Y_R);
C_Y_L = kron(speye(K_p), L_Y_L);
C_eta_o = kron(speye(K_Y*K_p), L_eta_o);
C_eta_u = kron(speye(K_Y*K_p), L_eta_u);

% 1. Für X: Die drei Fälle der Andreev-RB (inkl. der Kopplung von P und Q-
%           Gitter)
J = kron(speye(K_X), L_0) + kron(D_X_L, B_X_L) + kron(D_X_R, B_X_R) ...
    + kron(T_X_plus, L_X_R) + kron(T_X_minus, L_X_L);
J_Y_L_tilde = J + kron(speye(K_X), B_Y_L);
J_Y_R_tilde = J + kron(speye(K_X), B_Y_R);

% 2. Für xi: Zusammenfassung von J-Block inkl. xi-Nachbarn und periodischer
%            Kopplung in vertikaler Richtung
G = kron(speye(K_xi), J) + kron(T_xi_plus, C_xi_o) + kron(T_xi_minus, C_xi_u);

% 3. Für Y: Zusammenfassung aller bisherigen Komponenten in einer Diagonal-
%           matrix mit G-Elementen auf der Hauptdiagonalen und Y-Kopplungen
%           auf der 1. Nebendiagonalen
G_Y_L_tilde = kron(speye(K_xi), J_Y_L_tilde) + ...
    kron(T_xi_plus, C_xi_o) + kron(T_xi_minus, C_xi_u);
G_Y_R_tilde = kron(speye(K_xi), J_Y_R_tilde) + ...
    kron(T_xi_plus, C_xi_o) + kron(T_xi_minus, C_xi_u);
H = kron(speye(K_Y)-D_Y_L-D_Y_R, G) + kron(D_Y_L, G_Y_L_tilde) + ...
    kron(D_Y_R, G_Y_R_tilde) + kron(T_Y_plus, C_Y_R) + kron(T_Y_minus, C_Y_L);

% 4. Für eta: Hinzufügen der eta-Nachbar- und Kopplungsterme
L_BdG = kron(speye(K_eta), H) + kron(T_eta_plus, C_eta_o) + ...
    kron(T_eta_minus, C_eta_u);

%% L_BdG*u=0 lösen
L_scaled = L_BdG * L_X/(vF*d_X*d_Y*d_xi*d_eta);
% [~, ~, u, konv] = svds(L_scaled, 1, 'smallest');
[~, Sigma, V_svd, konv] = svds(L_scaled, 400, 'smallest');
[Singulaerwerte, idx] = sort(diag(Sigma));
V_svd = V_svd(:,idx);
tol = 1e-10;
Entartungsgrad = sum(Singulaerwerte < tol);
fprintf('Numerische Nullraumdimension (mindestens): %d\n', Entartungsgrad);
disp('Konvergenzflag:')
disp(konv)

figure;
semilogy(1:length(Singulaerwerte), ...
    max(Singulaerwerte,eps),'o-');
xlabel('Index');
ylabel('\sigma_i');
title('Kleinste Singulärwerte von L_{scaled}');
grid on;

u = V_svd(:,1);

% Überprüfen der Lösung
tol = 1e-5;
res = norm(L_scaled*u);
if konv ~= 0 || res > tol
    error('Kein zuverlässiger numerischer Nullraum gefunden.');
end

% Rücktrafo zu rho_E
U = reshape(u, 16, (N+1)^4, K);
rho_E = reshape(U, 4, 4, (N+1)^4, K);

%% Ausgabe
% Sortierung der Dichtematrix
Np = N+1; % Anzahl der lokalen DG-Knoten pro Koordinatenrichtung in einem El.
% Aufspalten der lokalen und globalen Indizes (von 4x4x16x144 auf die 4
% Indizes für Zeile und Spalte sowie jeweils 2 lokale Indizes für alle 
% Koordinaten und die Indizes der P/Q Gitter -> siehe Tablet)
% Dim 1: Zeilenindex von rho_E
% Dim 2: Spaltenindex von rho_E
% Dim 3: Lokaler X-Knoten
% Dim 4: Lokaler Y-Knoten
% Dim 5: Lokaler xi-Knoten
% Dim 6: Lokaler eta-Knoten
% Dim 7: Elementindex K_X
% Dim 8: Elementindex K_xi
% Dim 9: Elementindex K_Y
% Dim 10: Elementindex K_eta
rho_grid = reshape(rho_E, 4, 4, Np, Np, Np, Np, K_X, K_xi, K_Y, K_eta);
rho_grid = permute(rho_grid, [1 2 3 7 4 9 5 8 6 10]);
rho_grid = reshape(rho_grid, 4, 4, Np*K_X, Np*K_Y, Np*K_xi, Np*K_eta);

% Gesamte Dichtematrix betragsmäßig
% X, xi, i, Y, eta, j
rho_sortiert = permute(rho_grid, [3 5 1 4 6 2]);
% Zusammenfassen der Dimensionen
rho_gross = reshape(rho_sortiert, 4*Np^2*K_X*K_xi, 4*Np^2*K_Y*K_eta);
figure;
imagesc(abs(rho_gross));
axis image;
colorbar;
title('Betrag der vollständigen numerischen Dichtematrix');
xlabel('Q-Index (Y, \eta, j)');
ylabel('P-Index (X, \xi, i)');

% %% Bestimmte Plots
% % Anzahl der DG-Elemente entlang einer Koordinate
% Nr_X = Np*K_X;
% Nr_Y = Np*K_Y;
% Nr_xi = Np*K_xi;
% Nr_eta = Np*K_eta;
% % Fixe Werte
% i_X0 = ceil(Nr_X/2); % Werte in der Mitte des Rechengebiets
% i_Y0 = ceil(Nr_Y/2);
% i_xi0 = 1; % 0-Werte
% i_eta0 = 1;
% 
% % Schwerpunktkoordinaten X,Y, Plot von rho_E(X,0,Y,0)
% rho_X_Y = rho_grid(:,:,:,:,i_xi0,i_eta0); % Fixieren von xi und eta
% rho_X_Y = permute(rho_X_Y,[3 1 4 2 5 6]); % X,i,Y,j Reihenfolge
% rho_X_Y = reshape(rho_X_Y,4*Nr_X,4*Nr_Y); % Dimensionen zu mxn-Matrix zusam-
%                                           % menfassen
% figure;
% imagesc(abs(rho_X_Y));
% axis image;
% colorbar;
% title('Betrag der Dichtematrix: Schwerpunktkoordinaten');
% xlabel('Y- und Nambu-Index j');
% ylabel('X- und Nambu-Index i');
% 
% % Relativkoordinaten xi,eta, Plot von rho_E(X_0,xi,Y_0,eta)
% rho_xi_eta = rho_grid(:,:,i_X0,i_Y0,:,:);
% rho_xi_eta = permute(rho_xi_eta,[5 1 6 2 3 4]); % xi,i,eta,j Reihenfolge
% rho_xi_eta = reshape(rho_xi_eta,4*Nr_xi,4*Nr_eta);
% figure;
% imagesc(abs(rho_xi_eta));
% axis image;
% colorbar;
% title('Betrag der Dichtematrix: Relativkoordinaten');
% xlabel('\eta- und Nambu-Index j');
% ylabel('\xi- und Nambu-Index i');
% 
% % P-Gitter X,xi, Plot von rho_E(X,xi,Y_0,eta_0)
% rho_X_xi = rho_grid(:,:,:,i_Y0,:,i_eta0);
% rho_X_xi = permute(rho_X_xi,[3 1 5 2 4 6]); % X,i,xi,j Reihenfolge
% rho_X_xi = reshape(rho_X_xi,4*Nr_X,4*Nr_xi);
% figure;
% imagesc(abs(rho_X_xi));
% axis image;
% colorbar;
% title('Betrag der Dichtematrix: P-Gitter');
% xlabel('\xi- und Nambu-Index j');
% ylabel('X- und Nambu-Index i');
% 
% % Q-Gitter Y,eta, Plot von rho_E(X_0,xi_0,Y,eta)
% rho_Y_eta = rho_grid(:,:,i_X0,:,i_xi0,:);
% rho_Y_eta = permute(rho_Y_eta,[4 1 6 2 3 5]); % Y,i,eta,j Reihenfolge
% rho_Y_eta = reshape(rho_Y_eta,4*Nr_Y,4*Nr_eta);
% figure;
% imagesc(abs(rho_Y_eta));
% axis image;
% colorbar;
% title('Betrag der Dichtematrix: Q-Gitter');
% xlabel('\eta- und Nambu-Index j');
% ylabel('Y- und Nambu-Index i');

Laufzeit = toc;
fprintf('Laufzeit: %.2f Minuten\n', Laufzeit/60);