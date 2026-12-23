% Prüfung der erwarteten Dichte bei Einspeisung von Elektronen auf einer 
% Seite und Andreev-Reflexionen auf der anderen Seite

% Rechtlaufendes Elektron und linkslaufendes Loch in der Nambu-Basis. 
% Spinoren: Geschwindigkeitsoperator in x-Richtung bestimmt und dessen EV
% mit EW +vF bestimmt. Dann auf Nambubasis erweitern
c_e = [1;1;0;0]/sqrt(2);
c_h = [0;0;1;1]/sqrt(2);
rho_e = c_e*c_e'; % Kein e-Term, Einspeisung bei xi=eta=0 betrachtet
rho_h = c_h*c_h';

% Für X-Nachbarn: Andreev-RB nur am rechten Rand
J_neu = J - kron(D_X_L,B_X_L);
% Restliche resultierende Matrizen
G_neu = kron(speye(K_xi), J_neu) + kron(T_xi_plus, C_xi_o) + ...
    kron(T_xi_minus, C_xi_u);
H_neu = kron(speye(K_Y), G_neu) + kron(T_Y_plus, C_Y_R) + kron(T_Y_minus, C_Y_L);
L_BdG_neu = kron(speye(K_eta), H_neu) + kron(T_eta_plus, C_eta_o) + ...
    kron(T_eta_minus, C_eta_u);

% Konstante Einspeisung einer e-Dichte
n_in = 1;
rho_in = n_in*rho_e;
rho_rand = repmat(rho_in(:),(N+1)^3,1); % rho_in vektorisiert
% Rechte Seite des Gleichungssystems
% B_in=B_X_L ohne E_X_L.', da diese Komponente die unbekannte Dichtematrix 
% am linken Rand aus dem Element holt, wir diese aber in rho_rand haben. 
% Ohne mathQ_X_L, da am linken Rand keine Andreev-Reflexionen stattfinden.
% Ohne Minus, da der bekannte Beitrag auf die rechte Seite des Systems kommt.
B_in = kron(E_X_L*kron(M_eta,kron(M_xi,M_Y)), A_X_plus);
b_lokal = B_in*rho_rand;
b_X = kron(e_K_X_L, b_lokal);
one_K_xi_K_eta_K_Y = ones(K_xi*K_eta*K_Y,1);
b_neu = kron(one_K_xi_K_eta_K_Y, b_X);
s = norm(b_neu);
b_skaliert = b_neu/s;
% Systemmatrix, kein C_tr, da eine Dichte vorgegeben wird und keine
% Andreev-RB, da diese zu überprüfen sind/bereits enthalten
A_neu = L_BdG_neu/s;

% Mittels lsqr lösen
[x_neu,fl_neu,rr_neu,it_neu,rv_neu,lsrv_neu] = lsqr(A_neu,b_skaliert,tol,maxit);

u_neu = x_neu;
U_neu = reshape(u_neu, 16, (N+1)^4, K);
rho_E_neu = reshape(U_neu, 4, 4, (N+1)^4, K);
rho_grid_neu = reshape(rho_E_neu, 4, 4, Np, Np, Np, Np, K_X, K_xi, K_Y, K_eta);
rho_grid_neu = permute(rho_grid_neu, [1 2 3 7 4 9 5 8 6 10]);
rho_grid_neu = reshape(rho_grid_neu, 4, 4, Np*K_X, Np*K_Y, Np*K_xi, Np*K_eta);

% Plot
% Interpolation für xi=eta=0
rho_lokal_neu = 1/4 * (rho_grid_neu(:,:,:,:,5,5) + ...
                       rho_grid_neu(:,:,:,:,6,5) + ...
                       rho_grid_neu(:,:,:,:,5,6) + ...
                       rho_grid_neu(:,:,:,:,6,6));
figure;
labp = {'eA','eB','hA','hB'};
for ip = 1:4
    for jp = 1:4
        subplot(4,4,4*(ip-1)+jp);
        imagesc(abs(squeeze(rho_lokal_neu(ip,jp,:,:)))); 
        axis image;
        clim([0 0.5]);
        colorbar;
        title([labp{ip} ', ' labp{jp}]);
    end
end

% Quasiteilchendichte n_e=rho_11+rho_22, n_h=rho_33+rho_44, n=n_e+n_h
n_e = real(squeeze(rho_lokal_neu(1,1,:,:) + rho_lokal_neu(2,2,:,:)));
n_h = real(squeeze(rho_lokal_neu(3,3,:,:) + rho_lokal_neu(4,4,:,:)));
n_gesamt = n_e+n_h;

figure;

subplot(1,3,1)
imagesc(n_e)
axis image
clim([0 1])
colorbar
title('Elektronendichte')

subplot(1,3,2)
imagesc(n_h)
axis image
clim([0 1])
colorbar
title('Lochdichte')

subplot(1,3,3)
imagesc(n_gesamt)
axis image
clim([0 2])
colorbar
title('n_{ges}')