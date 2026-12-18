% [Raute]: Code gibt die Grundstruktur für die L-Systemmatrix ohne 
% Korrekturen für die Geometrie, Andreev-RB und periodische RB in vertikaler 
% Richtung

clear;
clc;


% 1. Definition der beiden Rauten
P = [0  0  1  0  0;
     0  2  3  4  0;
     5  6  7  8  9;
     0 10 11 12  0;
     0  0 13  0  0];
Q = P;

K_p = 13;
K_q = 13;

K = K_p * K_q;

% 2. Leere Strukturmatrix
Struktur = zeros(K,K);

% 0: Keine Kopplung
% 1: Eigenblock L_0
% 2: Kopplung in X- oder xi-Richtung
% 3: Kopplung in Y- oder eta-Richtung

% 3. Durchlaufen aller Elemente
for q = 1:K_q
    for p = 1:K_p
        % Globaler Elementindex
        k = p + (q-1)*K_p;
        % Position in der p-Raute
        [j,i] = find(P == p);
        % Position in der q-Raute
        [b,a] = find(Q == q);

        %% Eigenblock L_0
        Struktur(k,k) = 1;

        %% Nachbarn in X-Richtung
        % Rechter Nachbar
        if i < size(P,2)
            p_N = P(j,i+1);
            if p_N ~= 0
                k_N = p_N + (q-1)*K_p;
                Struktur(k,k_N) = 2;
            end
        end
        % Linker Nachbar
        if i > 1
            p_N = P(j,i-1);
            if p_N ~= 0
                k_N = p_N + (q-1)*K_p;
                Struktur(k,k_N) = 2;
            end
        end

        %% Nachbarn in xi-Richtung
        % Oberer Nachbar
        if j < size(P,1)
            p_N = P(j+1,i);
            if p_N ~= 0
                k_N = p_N + (q-1)*K_p;
                Struktur(k,k_N) = 2;
            end
        end
        % Unterer Nachbar
        if j > 1
            p_N = P(j-1,i);
            if p_N ~= 0
                k_N = p_N + (q-1)*K_p;
                Struktur(k,k_N) = 2;
            end
        end

        %% Nachbarn in Y-Richtung
        % Rechter Nachbar
        if a < size(Q,2)
            q_N = Q(b,a+1);
            if q_N ~= 0
                k_N = p + (q_N-1)*K_p;
                Struktur(k,k_N) = 3;
            end
        end

        % Linker Nachbar
        if a > 1
            q_N = Q(b,a-1);
            if q_N ~= 0
                k_N = p + (q_N-1)*K_p;
                Struktur(k,k_N) = 3;
            end
        end

        %% Nachbarn in eta-Richtung
        % Oberer Nachbar
        if b < size(Q,1)
            q_N = Q(b+1,a);
            if q_N ~= 0
                k_N = p + (q_N-1)*K_p;
                Struktur(k,k_N) = 3;
            end
        end

        % Unterer Nachbar
        if b > 1
            q_N = Q(b-1,a);
            if q_N ~= 0
                k_N = p + (q_N-1)*K_p;
                Struktur(k,k_N) = 3;
            end
        end
    end
end

%% 4. Visualisierung der Matrixstruktur
figure('Color',[0.12 0.12 0.12], 'Position',[100 100 950 850]);
imagesc(Struktur);
axis image;
axis ij;

hold on;

% Farbdefinition
colormap([0.12 0.12 0.13;    % Hintergrund
          0.90 0.92 0.95;    % L_0
          0.20 0.48 0.95;    % X, xi
          0.10 0.70 0.40]);  % Y, eta
clim([-0.5 3.5]);

%% 5. Gitterlinien zwischen den Blockmatrizen
for n = 0:K_p
    pos = n*K_p + 0.5;
    xline(pos,'Color',[0.32 0.32 0.32], 'LineWidth',0.5);
    yline(pos,'Color',[0.32 0.32 0.32], 'LineWidth',0.5);
end

% %% 6. Hervorhebung eines bestimmten Elements
% k_Ziel = 85;
% rectangle('Position',[0.5 k_Ziel-0.5 K 1], ...
%           'EdgeColor',[1 0.6 0], ...
%           'LineWidth',1.5);

%% 7. Achsenbeschriftung
ax = gca;

ax.Color = [0.12 0.12 0.13];
ax.XColor = [0.9 0.9 0.9];
ax.YColor = [0.9 0.9 0.9];
ax.XAxisLocation = 'top';

xticks('auto');
yticks('auto');

xlabel('Spaltenindex');
ylabel('Zeilenindex k');

title('Blockstruktur von L (169 x 169)', 'Color',[1 1 1]);

%% 8. Farblegende
cb = colorbar;
cb.Ticks = [0 1 2 3];
cb.TickLabels = {'Keine Kopplung', 'Eigenblock L_0', ...
                 'X- und xi-Nachbarn', ...
                 'Y- und eta-Nachbarn'};
cb.Color = [0.9 0.9 0.9];

%% % 9. Ausgabe der gekoppelten Elemente
% fprintf('Element k = %d\n',k_Ziel);
% disp('Gekoppelte Elemente:');
% disp(find(Struktur(k_Ziel,:) ~= 0));