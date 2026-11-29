% Stationäres Problem, k_y=0, Potential=0, noch keine Betrachtung der
% Andreev-Reflexionen und ABS
clc, clearvars
%% Matrizen und Parameter
N = 1; % Polynomgrad des DG-Ansatzes, N+1 Knoten
K = 48; % Unterteilung der X-Richtung in 48 DG-Elemente
k_x_werte = linspace(-2e7,2e7,80); 
nd = 16*(N+1); % Unbekannte pro DG-Element

L_X = 4e-6; % Teststrecke von 4 µm
d_X = L_X/K; % Breite eines DG-Elements

r = JacobiGL(0,0,N); % Berechnung der DG-Knoten: Vektor r=(-1,1)^T
V = Vandermonde1D(N,r); % Vandermondematrix
D = Dmatrix1D(N,r,V); % Ableitungsmatrix
M = inv(V*V'); % Massematrix
S = M*D; % Steifigkeitsmatrix
M_k = (d_X/2)*M; % Massematrix mit physikalischer Elementbreite (Für 
                 % Steifigkeitsmatrix kürzt sich alles und es kann 
                 % gewöhnlich S verwendet werden
M_k_inv = inv(M_k);
e_L = [1;0];
e_R = [0;1];

hbar = 6.582119569e-16; % eV*s
kB = 8.617333262e-5; % eV/K
k_x = 1e7;

T_L = 4.2; % Temperaturen in K für FD-Verteilung
T_R = 4.2;

% Berechnung der X-Knoten im jeweiligen DG-Element und der xi-Zellenmittelpunkte
X = zeros(2,K);
for k=1:K
    X(:,k) = 0.5*d_X*r + 0.5*(k*d_X + (k-1)*d_X);
end

% Dirac-Transportmatrix
vF = 1e6;
sigma_x = [0 1; 1 0];
s_VZ = diag([1,-1]);
A = vF*kron(s_VZ,sigma_x);
I = eye(4);

A_X = 0.5*(kron(I,A) + kron(A.',I));
A_xi = kron(I,A) - kron(A.',I);

[EV_X,EW_X] = eig(A_X);
lambda_X = diag(EW_X);
A_X_plus  = EV_X*diag(max(lambda_X,0))*EV_X';
A_X_minus = EV_X*diag(min(lambda_X,0))*EV_X';

% Definition impulsunabhängiger Terme
term_1 = kron((S.'*M_k_inv).', A_X);
term_2 = kron((e_L*e_R.'*M_k_inv).', A_X_minus);
term_3 = -kron((e_R*e_R.'*M_k_inv).', A_X_minus);
term_4 = -kron((e_R*e_L.'*M_k_inv).', A_X_plus);
term_5 = kron((e_L*e_L.'*M_k_inv).', A_X_plus);

% Teile der L_W-Matrix
L_L = term_4;
L_R = term_2;

% FD-Verteilung
f_FD = @(E,T) 1./(1+exp(E./(kB*T)));

W_ges = complex(zeros(16,N+1,K,length(k_x_werte)));

% Schleife zur Lösung von L_W*W=b
for q = 1:length(k_x_werte)
    k_x = k_x_werte(q);
    b = zeros(nd*K,1);
    
    % Definition des verbleibenden impulsabhängigen Terms
    term_6 = 1i*k_x*kron(eye(N+1), A_xi);

    L_0 = term_1 + term_3 + term_5 + term_6;

    L_W = kron(eye(K),L_0) ...
        + kron(diag(ones(K-1,1),1),L_R) ...
        + kron(diag(ones(K-1,1),-1),L_L);
    L_W = sparse(L_W);
    
    % Vektor b erstellen
    H = hbar*k_x*A;
    [V_H,E_i] = eig(H);
    E_h = diag(E_i);
    
    W_L = 1/(2*pi)*V_H*diag(f_FD(E_h,T_L))*V_H';
    W_R = 1/(2*pi)*V_H*diag(f_FD(E_h,T_R))*V_H';
    w_L = W_L(:);
    w_R = W_R(:);

    b_L = A_X_plus*w_L*e_L.'*M_k_inv;
    b_R = -A_X_minus*w_R*e_R.'*M_k_inv;
    b(1:nd) = b_L(:);
    b(end-nd+1:end) = b_R(:);
    
    W = L_W\b;
    W_ges(:,:,:,q) = reshape(W,16,N+1,K);
end


%% Ausgabe
% Alle Einträge
for a = 1:4
    for c = 1:4
        idx = a + (c-1)*4;
        W_plot = reshape(W_ges(idx,:,:,:), ...
            (N+1)*K,length(k_x_werte));
        subplot(4,4,(a-1)*4+c);
        mesh(X(:)*1e6,k_x_werte,real(W_plot.'));
        zlim([-0.1 0.1]);
        clim([-0.1 0.1]);

        xlabel('X [\mum]');
        ylabel('k_x [m^{-1}]');
        title(sprintf('Re(W_{%d%d})',a,c));
    end
end
sgtitle('Stationaere Wigner-Matrix in der Nambu-Basis');

% Mit Frobeniusnorm
% W_norm = sqrt(sum(abs(W_ges).^2,1));
% W_plot = reshape(W_norm,(N+1)*K,length(k_x_werte));
% 
% figure;
% mesh(X(:)*1e6,k_x_werte,W_plot.');
% xlabel('X [\mum]');
% ylabel('k_x [m^{-1}]');
% zlabel('||W||_F');
% title('Frobeniusnorm der stationaeren Wigner-Matrix');

% Heatmap
N_X = (N+1)*K;
W_plot = zeros(4*length(k_x_werte),4*N_X);
for a = 1:4
    for c = 1:4
        idx = a + (c-1)*4;
        W_ac = reshape(W_ges(idx,:,:,:),N_X,length(k_x_werte));
        zeilen = (a-1)*length(k_x_werte) + (1:length(k_x_werte));
        spalten = (c-1)*N_X + (1:N_X);
        W_plot(zeilen,spalten) = real(W_ac.');
    end
end
figure;
imagesc(W_plot);
colorbar;
% colormap(parula);
clim([-0.08 0.08]);
xticks([]);
yticks([]);
hold on;
% Trennlinien zwischen den Matrixkomponenten
for i = 1:3
    xline(i*N_X+0.5,'k','LineWidth',1.5);
    yline(i*length(k_x_werte)+0.5,'k','LineWidth',1.5);
end
% Beschriftung der Matrixkomponenten
for a = 1:4
    for c = 1:4
        text((c-0.5)*N_X,(a-0.5)*length(k_x_werte), ...
            sprintf('W_{%d%d}',a,c), ...
            'HorizontalAlignment','center', ...
            'Color','k','FontSize',12);
    end
end
hold off;
xlabel('X [\mum]');
ylabel('k_x [m^{-1}]');
title('Re(W)');