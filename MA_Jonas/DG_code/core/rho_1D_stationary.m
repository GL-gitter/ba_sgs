% Stationäres Problem, k_y=0, Potential=0, Betrachtung idealer Andreev
% -Reflexionen (und ABS)
%
% Erst "Schritt4.m" ausführen für die entsprechenden Parameter für die Phase 
% und die ABS

%% Matrizen und Parameter
N = 1; % Polynomgrad des DG-Ansatzes, N+1 Knoten
K = 48; % Unterteilung der X-Richtung in 48 DG-Elemente
nd = 4*(N+1); % Unbekannte pro DG-Element

hbar = 6.582119569e-16; % eV*s
Delta0 = 0.002; % eV
phi_Ziel = pi/2; % 2-fache Entartung (0,pi, 2pi, siehe Plot aus Schritt3.m)
[~,j] = min(abs(phi_werte-phi_Ziel)); % Index in phi_werte holen, der phi_Ziel
                                      % am nähesten ist
n = 1; % Energiezweig auswählen
E_ABS = [E_ABS_plus_num(:), E_ABS_minus_num(:)];
phi = phi_werte(j);
E = E_ABS(j,n);
phi_L = -phi/2;
phi_R = phi/2;
n_L = -1;
n_R = 1;
% E: zugehörige ABS-Energie aus Schritt3.m
beta = acos(E/Delta0);
M_L = exp(-1i*phi_L) * expm(-1i*beta*n_L*sigma_x);
M_R = exp(-1i*phi_R) * expm(-1i*beta*n_R*sigma_x);
Q_L = [zeros(2), M_L'; M_L, zeros(2)];
Q_R = [zeros(2), M_R'; M_R, zeros(2)];

L_x = L; % Teststrecke 
d_x = L_x/K; % Breite eines DG-Elements

r = JacobiGL(0,0,N); % Berechnung der DG-Knoten: Vektor r=(-1,1)^T
V = Vandermonde1D(N,r); % Vandermondematrix
D = Dmatrix1D(N,r,V); % Ableitungsmatrix
M = inv(V*V'); % Massematrix
S = M*D; % Steifigkeitsmatrix
M_k = (d_x/2)*M; % Massematrix mit physikalischer Elementbreite (Für 
                 % Steifigkeitsmatrix kürzt sich alles und es kann 
                 % gewöhnlich S verwendet werden
M_k_inv = inv(M_k);
e_L = [1;0];
e_R = [0;1];

% Rechengitter erzeugen, Transformation der Referenzknoten auf die
% Ortskoordinaten des DG-Elements
x = zeros(2,K);
for k=1:K
    x(:,k) = 0.5*d_x*r + 0.5*(k*d_x + (k-1)*d_x);
end

% Dirac-Transportmatrix
vF = 1e6;
sigma_x = [0 1; 1 0];
s_VZ = diag([1,-1]);
A = vF*kron(s_VZ,sigma_x);
I = eye(4);

[EV_A,EW_A] = eig(A);
lambda_A = diag(EW_A);
A_plus  = EV_A*diag(max(lambda_A,0))*EV_A';
A_minus = EV_A*diag(min(lambda_A,0))*EV_A';

% Definition impulsunabhängiger Terme
term_1 = kron((S.'*M_k_inv).', A);
term_2 = kron((e_L*e_R.'*M_k_inv).', A_minus);
term_3 = -kron((e_R*e_R.'*M_k_inv).', A_minus);
term_4 = -kron((e_R*e_L.'*M_k_inv).', A_plus);
term_5 = kron((e_L*e_L.'*M_k_inv).', A_plus);

% Teile der L_BdG-Matrix
L_L = term_4;
L_R = term_2;

%% Lösung von L_BdG*u=0
% Definition des verbleibenden impulsabhängigen Terms
B = (U0-mu)*kron(s_VZ,eye(2));
term_6 = 1i/hbar*kron(eye(N+1),B-E*eye(4));
% term_6 = -1i*E/hbar*eye(nd);

% term_6_a = 1i/hbar*kron(eye(N+1),B-E*eye(4));
% term_6_b = -1i*E/hbar*eye(nd);
% disp(term_6_a-term_6_b);
% Fehler_term6 = norm(term_6_a-term_6_b,'fro') ...
%     /norm(term_6_a,'fro');
% fprintf('Relativer Unterschied: %.16e\n',Fehler_term6);


L_0 = term_1 + term_3 + term_5 + term_6;
L_BdG = kron(eye(K),L_0) ...
    + kron(diag(ones(K-1,1),1),L_R) ...
    + kron(diag(ones(K-1,1),-1),L_L);
L_0_L_tilde = L_0 - kron((e_L*e_L.'*M_k_inv).', A_plus*Q_L);
L_0_R_tilde = L_0 + kron((e_R*e_R.'*M_k_inv).', A_minus*Q_R);
L_BdG(1:nd,1:nd) = L_0_L_tilde;
L_BdG(end-nd+1:end,end-nd+1:end) = L_0_R_tilde;
L_BdG = sparse(L_BdG);

% L_BdG*u=0 mit Singulärwertzerlegung auflösen
[~, Sigma, V_svd] = svd(full(L_BdG));
Singulaerwerte = diag(Sigma)*L_x/vF;
tol = 1e-5;
Entartungsgrad = sum(Singulaerwerte < tol);
% u = V_svd(:,end);
if Entartungsgrad == 2
    % u1 und u2, die das Problem lösen, in V_raum speichern
    V_raum = V_svd(:,end-1:end);
    % Auswahl desselben Spinors wie in Schritt4

    % Reine sigma_x Eigenzustände (von chi_+ und chi_-)
    psi_plus = 1/sqrt(2)*[1;1];
    psi_minus = 1/sqrt(2)*[1;-1];
    % Überlagerungen 1/sqrt(2)*(chi_+ - chi_-) und 1/sqrt(2)*(chi_+ + chi_-)
    ueberlagerung1 = [0;1];
    ueberlagerung2 = [1;0];
    
    c = V_raum(1:2,:)\ueberlagerung1;
    % Eigenfunktion zusammensetzen
    u = V_raum*c;
elseif Entartungsgrad == 1
    u = V_svd(:,end);
else 
    error('Fehler bei Singulärwertzerlegung');
end

% Fehler_u = norm(L_BdG*u)*L_x/vF;
% fprintf('Fehler u: %.8e\n',Fehler_u);

% u_1 = V_svd(:,end-1);
% u_2 = V_svd(:,end);
% u = (u_1 + 1i*u_2)/sqrt(2);
% Fehler_u1 = norm(L_BdG*u_1)*L_x/vF;
% Fehler_u2 = norm(L_BdG*u_2)*L_x/vF;
% fprintf('Fehler u1: %.8e\n',Fehler_u1);
% fprintf('Fehler u2: %.8e\n',Fehler_u2);

Singulaerwerte = diag(Sigma)*L_x/vF;
disp(Singulaerwerte(end-2:end));
U = reshape(u,4,N+1,K);

% Normierung innerhalb des Graphengebiets
Normierung = 0;
for k = 1:K
    Normierung = Normierung + real(trace(U(:,:,k)*M_k*U(:,:,k)'));
end
U = U/sqrt(Normierung);
Psi_E = reshape(U,4,[]);

% Konstruktion der Dichtematrix
Nx = size(Psi_E,2);
rho_E = complex(zeros(4,4,Nx,Nx));
for ix1 = 1:Nx
    for ix2 = 1:Nx
        rho_E(:,:,ix1,ix2) = Psi_E(:,ix1)*Psi_E(:,ix2)';
    end
end


%% Ausgabe
% % Alle Einträge einzeln
% figure;
% for a = 1:4
%     for c = 1:4
%         rho_plot = squeeze(rho_E(a,c,:,:));
%         subplot(4,4,(a-1)*4+c);
%         mesh(x(:)*1e9,x(:)*1e9,real(rho_plot.'));
%         xlabel('x_1 [nm]');
%         ylabel('x_2 [nm]');
%         title(sprintf('Re(\\rho_{%d%d})',a,c));
% 
%     end
% end
% sgtitle('Numerische energieaufgeloeste Dichtematrix');


% Heatmap
rho_gross = reshape(permute(rho_E,[3 1 4 2]),4*Nx,4*Nx);
figure;
imagesc(abs(rho_gross));
axis image;
colorbar;
clim([0,1/(2*L)]); % Fester Farbbereich für bessere Vergleiche, ergibt sich
                   % aus der Normierung: \Int_0^L psi^dag*psi dx=1, daraus 
                   % ergibt sich die Konstante C=1/2L
title('Betrag der numerischen Dichtematrix');
xlabel('x_2 und Komponentenindex');
ylabel('x_1 und Komponentenindex');

figure;

subplot(1,2,1);
imagesc(real(rho_gross));
axis image;
colorbar;
title('Realteil');
clim([-1,1]/(2*L));

subplot(1,2,2);
imagesc(imag(rho_gross));
axis image;
colorbar;
title('Imaginaerteil');
clim([-1,1]/(2*L));


%% Untersuchung der numerischen Wellenfunktion
% [~,idx_mitte] = min(abs(x(:)-L_x/2));
% 
% disp('DG: Psi(0)');
% disp(Psi_E(:,1));
% 
% disp('DG: Psi(L/2)');
% disp(Psi_E(:,idx_mitte));
% 
% disp('DG: Psi(L)');
% disp(Psi_E(:,end));


% %% Validierung durch Schritt 4
% psi_ref = psi_E_n_x_normed{n,j};
% 
% rho_ref = complex(zeros(size(rho_E)));
% 
% for ix1 = 1:Nx
%     for ix2 = 1:Nx
%         rho_ref(:,:,ix1,ix2) = ...
%             psi_ref(x(ix1))*psi_ref(x(ix2))';
%     end
% end
% 
% Fehler_rho = norm(rho_E(:)-rho_ref(:)) ...
%     /norm(rho_ref(:));
% 
% fprintf('Relativer Fehler: %.8e\n',Fehler_rho);


% Spur überprüfen: Massematrix zur Berücksichtigung der Integration über
% das gesamte Rechengebiet (Integration: rho_gross enthält Wahrscheinlich-
% keitsdichten), danach bilden der Spur
% M_gesamt = kron(eye(K),M_k);
% M_rho = kron(eye(4),M_gesamt);
% Spur_DG = real(trace(M_rho*rho_gross));
% disp(Spur_DG);