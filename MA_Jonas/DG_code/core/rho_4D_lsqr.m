% Stationäre Lösung über LVNE, Betrachtung idealer Andreev-Reflexionen, 
% ABS zunächst 0 bis Lösung für Energien in 4D gefunden
%
% Lokale Reihenfolge: eta, xi, Y, X => Anordnung der Knoten in einem Element
% Globale Reihenfolge: eta, Y, xi, X => Anordnung der Elemnte im Rechengebiet

tic;
%% Parameter
phi_Ziel = 0;
k_y_Ziel = 2e8; % Möglicher Bereich: -3e8 bis 3e8
n = 1; % Energiezweig auswählen
mu = 0.1;
U0 = 0; % konstantes Potential

horizontal = 32;
vertikal = 5;
K_X = horizontal;
K_xi = vertikal;
K_Y = horizontal;
K_eta = vertikal;
K_p = K_X*K_xi;
K_q = K_Y*K_eta;
K = K_X*K_xi*K_Y*K_eta;

L = 10e-9; % 10 nm für L<<xi_0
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
k_y = k_y_werte(m);
% k_Y = k_y;

E = 0; % E_ABS(j,m,n);
phi_X_L = -phi/2;
phi_X_R = phi/2;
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
Q_X_L = [zeros(2), M_X_L'; M_X_L, zeros(2)];
Q_X_R = [zeros(2), M_X_R'; M_X_R, zeros(2)];
mathQ_X_L = kron((Q_X_L').', Q_X_L);
mathQ_X_R = kron((Q_X_R').', Q_X_R);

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

[EV_A_Y,EW_A_Y] = eig(full(A_Y));
lambda_A = diag(EW_A_Y);
A_Y_plus  = EV_A_Y*diag(max(lambda_A,0))*EV_A_Y';
A_Y_minus = EV_A_Y*diag(min(lambda_A,0))*EV_A_Y';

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

% Hilfsmatrizen für Aufbau der Blockmatrizen
T_X_plus = sparse(diag(ones(K_X-1,1),1));
T_X_minus = T_X_plus.';
T_Y_plus = sparse(diag(ones(K_Y-1,1),1));
T_Y_plus(K_Y,1) = 1;
T_Y_minus = T_Y_plus.';
T_xi_plus = sparse(diag(ones(K_xi-1,1),1));
T_xi_plus(K_xi,1) = 1;
T_xi_minus = T_xi_plus';
T_eta_plus = sparse(diag(ones(K_eta-1,1),1));
T_eta_plus(K_eta,1) = 1;
T_eta_minus = T_eta_plus';
D_X_L = sparse(e_K_X_L * e_K_X_L.');
D_X_R = sparse(e_K_X_R * e_K_X_R.');
C_xi_o = kron(speye(K_X),L_xi_o);
C_xi_u = kron(speye(K_X),L_xi_u);
C_Y_R = kron(speye(K_p), L_Y_R);
C_Y_L = kron(speye(K_p), L_Y_L);
C_eta_o = kron(speye(K_Y*K_p), L_eta_o);
C_eta_u = kron(speye(K_Y*K_p), L_eta_u);

% 1. Für X: X-Nachbarn und Andreev-RB am Rand
J = kron(speye(K_X), L_0) + kron(D_X_L, B_X_L) + kron(D_X_R, B_X_R) ...
    + kron(T_X_plus, L_X_R) + kron(T_X_minus, L_X_L);

% 2. Für xi: Zusammenfassung von J-Block inkl. xi-Nachbarn und periodischer
%            Kopplung in vertikaler Richtung
G = kron(speye(K_xi), J) + kron(T_xi_plus, C_xi_o) + kron(T_xi_minus, C_xi_u);

% 3. Für Y: Zusammenfassung aller bisherigen Komponenten in einer Diagonal-
%           matrix mit G-Elementen auf der Hauptdiagonalen und Y-Kopplungen
%           auf der 1. Nebendiagonalen
H = kron(speye(K_Y), G) + kron(T_Y_plus, C_Y_R) + kron(T_Y_minus, C_Y_L);

% 4. Für eta: Hinzufügen der eta-Nachbar- und Kopplungsterme
L_BdG = kron(speye(K_eta), H) + kron(T_eta_plus, C_eta_o) + ...
    kron(T_eta_minus, C_eta_u);



%% L_BdG*u=0 mittels lsqr lösen
% 1. Normierungsbedingung
t = reshape(eye(4),1,16);
% Integration über die Schwerpunktkoordinaten
w_X = ones(1,N+1)*M_X;
w_Y = ones(1,N+1)*M_Y;
% Auswertung der Relativkoordinaten bei 0 über Interpolation
w_xi = Vandermonde1D(N,0)/V;
w_eta = Vandermonde1D(N,0)/V;
% Lokaler Normierungsoperator
C_lokal = kron(w_eta, kron(w_xi, kron(w_Y, kron(w_X,t))));
% Globalen Normierungsoperator bauen
g_X = ones(1,K_X);
g_Y = ones(1,K_Y);
g_xi = zeros(1,K_xi);
g_xi((K_xi+1)/2) = 1;
g_eta = zeros(1,K_eta);
g_eta((K_eta+1)/2) = 1;

g = kron(g_eta,kron(g_Y,kron(g_xi,g_X)));
C_tr = kron(sparse(g),sparse(C_lokal));

% 2. Zusätzliche Andreev-RB
% Linker Kontakt
R_L_1 = kron(speye(4), speye(4)-Q_X_L);
R_L_2 = kron(speye(4)-conj(Q_X_L), speye(4));
R_L = [R_L_1; R_L_2];
R_L = sparse(R_L);
% Rechter Kontakt
R_R_1 = kron(speye(4), speye(4)-Q_X_R);
R_R_2 = kron(speye(4)-conj(Q_X_R), speye(4));
R_R = [R_R_1; R_R_2];
R_R = sparse(R_R);
% Lokaler Andreev-Operator, Strukur von eta kronecker xi kronecker Y kron-
% ecker X: hier wird als lokaler Operator in der Reihenfolge definiert:
% w zur Interpolation bei eta=0, xi=0, alle Y-Knoten wählen, linker/rechter 
% X-Rand, Andreev-RB
C_lokal_A_L = kron(w_eta, kron(w_xi, kron(speye(N+1), kron(e_L.',R_L))));
C_lokal_A_R = kron(w_eta, kron(w_xi, kron(speye(N+1), kron(e_R.',R_R))));
% Globalen Andreev-Operator bauen, gleiches Prinzip: g_eta zur Auswahl des 
% Elements kronecker I_K_Y (alle Y-Elemente) kronecker g_xi kronecker 
% e_K_X_L^T für den Index des linken X-Elements. Zusammenspiel von e_L^T 
% und e_K_X_L^T zur Festlegung des Elements und des Knotens
G_L = kron(g_eta, kron(speye(K_Y), kron(g_xi, e_K_X_L.')));
G_R = kron(g_eta, kron(speye(K_Y), kron(g_xi, e_K_X_R.')));

C_A_L = kron(sparse(G_L), C_lokal_A_L);
C_A_R = kron(sparse(G_R), C_lokal_A_R);

% % Neues System mit Normierungsbedingung
% A = [L_BdG;C_tr];
% b = [zeros(size(L_BdG,1),1);1];

% Neues System (skaliert)
n_dof = size(L_BdG,2);
s_L = normest(L_BdG,1e-4);
s_C = norm(C_tr,2);
s_A_L = normest(C_A_L);
s_A_R = normest(C_A_R);
A = [L_BdG/s_L; C_tr/s_C; C_A_L/s_A_L; C_A_R/s_A_R];
b = [zeros(n_dof,1); 1; zeros(size(C_A_L,1),1); zeros(size(C_A_R,1),1)];

% Lösen
% LSQR
tol = 1e-10;
maxit = 10000;
[x,fl,rr,it,rv,lsrv] = lsqr(A,b,tol,maxit);

% Rückskalierung
u = x/s_C;



%% Ausgabe
U = reshape(u, 16, (N+1)^4, K);
rho_E = reshape(U, 4, 4, (N+1)^4, K);
Np = N+1;
rho_grid = reshape(rho_E, 4, 4, Np, Np, Np, Np, K_X, K_xi, K_Y, K_eta);
rho_grid = permute(rho_grid, [1 2 3 7 4 9 5 8 6 10]);
rho_grid = reshape(rho_grid, 4, 4, Np*K_X, Np*K_Y, Np*K_xi, Np*K_eta);

%========================================================================%
% SCHNELL Positive Semidefinitheit überprüfen (chatgpt Version!)
% Mittlere Elemente der Relativkoordinaten
% k_xi = (K_xi+1)/2;
% k_eta = (K_eta+1)/2;
% % Zugehörige Knotenindizes
% idx_xi = (k_xi-1)*Np + (1:Np);
% idx_eta = (k_eta-1)*Np + (1:Np);
% % Interpolation auf xi=eta=0 für N=1
% rho_XY = mean(mean(rho_grid(:,:,:,:,idx_xi,idx_eta),6),5);
% Nr_X = Np*K_X;
% Nr_Y = Np*K_Y;
% lambda = zeros(4,Nr_X,Nr_Y);
% for a = 1:Nr_X
%     for b_idx = 1:Nr_Y
%         % Lokale 4x4-Dichtematrix
%         R = rho_XY(:,:,a,b_idx);
%         % Numerische Hermitisierung
%         R = (R + R')/2;
%         % Eigenwerte berechnen
%         lambda(:,a,b_idx) = sort(real(eig(R)));
%     end
% end
% lambda_min = min(lambda(:));
% lambda_max = max(lambda(:));
% tol_PSD = 1e-10*max(abs(lambda(:)));
% anzahl_negativ = nnz(lambda < -tol_PSD);
% fehler_PSD = max(0,-lambda_min)/max(abs(lambda(:)));
% fprintf('Kleinster Eigenwert: %.4e\n',lambda_min);
% fprintf('Groesster Eigenwert: %.4e\n',lambda_max);
% fprintf('Negative Eigenwerte: %d von %d\n', anzahl_negativ,numel(lambda));
% fprintf('Relativer PSD-Fehler: %.4e\n',fehler_PSD);
% lambda_min_XY = squeeze(lambda(1,:,:));
% figure;
% imagesc(lambda_min_XY.');
% axis xy;
% axis image;
% colorbar;
% xlabel('X-Knoten');
% ylabel('Y-Knoten');
% title('Kleinster lokaler Eigenwert der Dichtematrix');
%========================================================================%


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







Laufzeit = toc;
fprintf('Laufzeit: %.2f Minuten\n', Laufzeit/60);