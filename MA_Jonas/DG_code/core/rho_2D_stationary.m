% Stationäre Lösung über SGL, Betrachtung idealer Andreev-Reflexionen (und
% ABS)
%
% Erst "Schritt5_ABS.m" ausführen für die entsprechenden Parameter für die 
% Phase und die ABS

%% Parameter
phi_Ziel = 0;
k_y_Ziel = 0; % Möglicher Bereich: -3e8 bis 3e8
n = 1; % Energiezweig auswählen

N = 1; % Polynomgrad des DG-Ansatzes, N+1 Knoten
K_x = 36; % Unterteilung der x-Richtung in 36 DG-Elemente
K_y = 36; % Unterteilung der y-Richtung in 36 DG-Elemente
K = K_x*K_y;
nd = 4*(N+1)^2; % Unbekannte pro DG-Element

hbar = 6.582119569e-16; % eV*s
Delta0 = 0.002; % eV
vF = 1e6; % m/s
[~,j] = min(abs(phi_werte-phi_Ziel)); % Index in phi_werte holen, der phi_Ziel
                                      % am nähesten ist
[~,m] = min(abs(k_y_werte-k_y_Ziel));
E_ABS = cat(3, E_ABS_plus_num, E_ABS_minus_num);
phi = phi_werte(j);
k_y = k_y_werte(m);
E = E_ABS(j,m,n);
phi_L = -phi/2;
phi_R = phi/2;
n_L = -1;
n_R = 1;

sigma_x = [0 1; 1 0];
sigma_y = [0 -1i; 1i 0];

% E: zugehörige ABS-Energie aus Schritt5_ABS.m
beta = acos(E/Delta0);
M_L = exp(-1i*phi_L) * expm(-1i*beta*n_L*sigma_x);
M_R = exp(-1i*phi_R) * expm(-1i*beta*n_R*sigma_x);
Q_L = [zeros(2), M_L'; M_L, zeros(2)];
Q_R = [zeros(2), M_R'; M_R, zeros(2)];

% Matrizen
e_L = zeros(N+1,1);
e_L(1) = 1;
e_R = zeros(N+1,1);
e_R(end) = 1;
E_L = kron(eye(N+1), e_L);
E_R = kron(eye(N+1), e_R);
e_u = e_L;
e_o = e_R;
E_u = kron(e_u, eye(N+1));
E_o = kron(e_o, eye(N+1));
e_K_x_L = zeros(K_x, 1);
e_K_x_L(1) = 1;
e_K_x_R = zeros(K_x, 1);
e_K_x_R(end) = 1;

A_x = vF*[sigma_x, zeros(2); zeros(2), -sigma_x];
A_y = vF*[sigma_y, zeros(2); zeros(2), -sigma_y];
[EV_A_x,EW_A_x] = eig(A_x);
lambda_A = diag(EW_A_x);
A_x_plus  = EV_A_x*diag(max(lambda_A,0))*EV_A_x';
A_x_minus = EV_A_x*diag(min(lambda_A,0))*EV_A_x';

B = [(U0-mu)*eye(2), zeros(2); zeros(2), -(U0-mu)*eye(2)];

% DG-Matrizen
L_x = L; % Teststrecke 
L_y = L_x;
d_x = L_x/K_x; % Breite eines DG-Elements
d_y = L_y/K_y;

r = JacobiGL(0,0,N); % Berechnung der DG-Knoten: Vektor r=(-1,1)^T
V = Vandermonde1D(N,r); % Vandermondematrix
D = Dmatrix1D(N,r,V); % Ableitungsmatrix
M = inv(V*V'); % Massematrix
% S = M*D; % Steifigkeitsmatrix
M_x = (d_x/2)*M;
M_y = (d_y/2)*M;
S_x = (2/d_x)*M_x*D;
S_y = (2/d_y)*M_y*D;

% Erzeugung des Rechengitters für den Plot später genau wie in 1D
x = zeros(N+1,K_x);
y = zeros(N+1,K_y);
for k = 1:K_x
    x(:,k) = 0.5*d_x*r + 0.5*(k*d_x + (k-1)*d_x);
end
for k = 1:K_y
    y(:,k) = 0.5*d_y*r + 0.5*(k*d_y + (k-1)*d_y);
end

%% Zusammensetzen von L_BdG
L_0 = kron(kron(M_y, S_x), A_x) + kron(kron(S_y, M_x), A_y) + ...
    1i/hbar*kron(kron(M_y, M_x), (B-E*eye(4))) - ...
    kron(E_R*M_y*E_R.', A_x_minus) + kron(E_L*M_y*E_L.', A_x_plus) - ...
    1/2*kron(E_o*M_x*E_o.', A_y) + 1/2*kron(E_u*M_x*E_u.', A_y);
L_L = -kron(E_L*M_y*E_R.', A_x_plus);
L_R = kron(E_R*M_y*E_L.', A_x_minus);
L_o = 1/2*kron(E_o*M_x*E_u.', A_y);
L_u = -1/2*kron(E_u*M_x*E_o.', A_y);
B_L = -kron(E_L*M_y*E_L.', A_x_plus*Q_L);
B_R = kron(E_R*M_y*E_R.', A_x_minus*Q_R);
B_o = kron(speye(K_x), L_o);
B_u = kron(speye(K_x), L_u);
% Umwandlung in Sparse-Matrizen
L_0 = sparse(L_0);
L_L = sparse(L_L);
L_R = sparse(L_R);
L_o = sparse(L_o);
L_u = sparse(L_u);
B_L = sparse(B_L);
B_R = sparse(B_R);

T_x_plus = sparse(diag(ones(K_x-1,1),1));
T_x_minus = T_x_plus.';
T_y_plus = sparse(diag(ones(K_y-1,1),1));
T_y_plus(K_y,1) = exp(1i*k_y*L_y); % Berücksichtigung Phasenverschiebung
T_y_minus = T_y_plus';

Diag_main = kron(speye(K_x), L_0);
Diag_first = kron(T_x_plus, L_R) + kron(T_x_minus, L_L);
Diag_fourth_fifth = kron(T_y_minus, B_u) + kron(T_y_plus, B_o);
D_L = sparse(e_K_x_L*e_K_x_L.');
D_R = sparse(e_K_x_R*e_K_x_R.');
edges = kron(D_L, B_L) + kron(D_R, B_R);

J = Diag_main + Diag_first + edges;
L_BdG = kron(speye(K_y), J) + Diag_fourth_fifth;

% L_BdG*u=0 lösen
[~, Sigma, V_svd] = svds(L_BdG, 10, 'smallest');
Singulaerwerte = diag(Sigma)*L_x/(vF*d_x*d_y);
tol = 1e-5;
idx = Singulaerwerte < tol;
Entartungsgrad = sum(idx);
if Entartungsgrad == 0
    error('Kein numerischer Nullraum gefunden.');
end
V_raum = V_svd(:,idx);
u = V_raum(:,1); % Eine Eigenfunktion als Lösung auswählen

disp(Singulaerwerte(end-5:end));
U = reshape(u,4,(N+1)^2,K);

% Normierung innerhalb des Graphengebiets
Normierung = 0;
M_2D = kron(M_y, M_x);
for k = 1:K
    Normierung = Normierung + real(trace(U(:,:,k)*M_2D*U(:,:,k)'));
end
U = U/sqrt(Normierung);

Psi_xy = reshape(U,4,N+1,N+1,K_x,K_y);
Psi_xy = permute(Psi_xy,[1 2 4 3 5]);
Psi_xy = reshape(Psi_xy,4,(N+1)*K_x,(N+1)*K_y);
Psi_sortiert = permute(Psi_xy,[1 3 2]);
Psi_sortiert = reshape(Psi_sortiert,4,[]);

Psi_E = reshape(U,4,[]); % Speichern aller möglichen Zustände (mit 4 Kompo-
                         % nenten: e,A, e,B, h,A, h,B) hintereinander
                         % Psi_E = (Psi_1 Psi_2 ...)

% Konstruktion der Dichtematrix
Nr = size(Psi_E,2);
rho_E = complex(zeros(4,4,Nr,Nr));
for ir1 = 1:Nr % Alle möglichen äußeren Produkte der Spinoren an verschiedenen
               % DG-Knoten
    for ir2 = 1:Nr
        rho_E(:,:,ir1,ir2) = Psi_E(:,ir1)*Psi_E(:,ir2)';
    end
end

%% Ausgabe
% Heatmap
psi_vec = reshape(Psi_sortiert.',[],1);
rho_gross = psi_vec*psi_vec';
% rho_gross = reshape(permute(rho_E,[3 1 4 2]),4*Nr,4*Nr);
figure;
imagesc(abs(rho_gross));
axis image;
colorbar;
clim([0,1/(2*L_x*L_y)]); % Fester Farbbereich für bessere Vergleiche, ergibt 
                   % sich aus der Normierung: \Int_0^L psi^dag*psi dx=1, 
                   % daraus ergibt sich die Konstante C=1/2L
title('Betrag der numerischen Dichtematrix');
xlabel('x_2, y_2 und Spaltenindex j');
ylabel('x_1, y_1 und Zeilenindex i');

% figure;
% 
% subplot(1,2,1);
% imagesc(real(rho_gross));
% axis image;
% colorbar;
% title('Realteil');
% clim([-1,1]/(2*L_x*L_y));
% 
% subplot(1,2,2);
% imagesc(imag(rho_gross));
% axis image;
% colorbar;
% title('Imaginaerteil');
% clim([-1,1]/(2*L_x*L_y));