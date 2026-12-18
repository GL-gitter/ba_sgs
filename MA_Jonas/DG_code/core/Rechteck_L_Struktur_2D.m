% [Rechteck]: Code gibt die Grundstruktur für die L-Systemmatrix mit
% Korrekturen für die Geometrie, Pseudo-Andreev-RB und periodischen RB in 
% vertikaler Richtung

clear;
clc;


% 1. Definition der beiden Rechtecke
K_X = 4; % Spalten
K_xi = 3; % Zeilen
Elemente = 1:K_X*K_xi;
P = reshape(Elemente, K_X, K_xi);
P = flipud(P.');

K_Y = 4;
K_eta = 3;
Elemente = 1:K_Y*K_eta;
Q = reshape(Elemente, K_Y, K_eta);
Q = flipud(Q.');


K_p = K_X*K_xi;
K_q = K_Y*K_eta;

K = K_p * K_q;

% 2. Leere Strukturmatrix
Struktur = zeros(K,K);

% 0: Keine Kopplung
% 1: Eigenblock L_0
% 2: Eine Andreev-RB
% 3: Zwei Andreev-RB
% 4: X-Nachbar
% 5: xi-Nachbar
% 6: Y-Nachbar
% 7: eta-Nachbar
% 8: xi-Bloch-RB
% 9: eta-Bloch-RB
% 3. Durchlaufen aller Elemente
for q = 1:K_q
    for p = 1:K_p
        % Globaler Elementindex
        k = p + (q-1)*K_p;
        % Position in dem p-Rechteck
        [j,i] = find(P == p);
        % Position in dem q-Rechteck
        [b,a] = find(Q == q);

        %% Eigenblock L_0 & Andreev-RB in X und Y
        RB_X = (i == 1 || i == K_X);
        RB_Y = (a == 1 || a == K_Y);

        Anzahl_RB = RB_X + RB_Y;

        Struktur(k,k) = 1 + Anzahl_RB;


        %% Nachbarn in X-Richtung
        % Rechter Nachbar
        if i < size(P,2)
            p_N = P(j,i+1);
            if p_N ~= 0
                k_N = p_N + (q-1)*K_p;
                Struktur(k,k_N) = 4;
            end
        end
        % Linker Nachbar
        if i > 1
            p_N = P(j,i-1);
            if p_N ~= 0
                k_N = p_N + (q-1)*K_p;
                Struktur(k,k_N) = 4;
            end
        end

        %% Nachbarn in xi-Richtung und Bloch Bedingung
        % Oberer Nachbar
        if j > 1
            p_N = P(j-1,i);
            k_N = p_N + (q-1)*K_p;
            Struktur(k,k_N) = 5;
        else
        % Bloch
            p_N = P(K_xi,i);
            k_N = p_N + (q-1)*K_p;
            Struktur(k,k_N) = 8;
        end
        % Unterer Nachbar
        if j < K_xi
            p_N = P(j+1,i);
            k_N = p_N + (q-1)*K_p;
            Struktur(k,k_N) = 5;
        else
        % Bloch
            p_N = P(1,i);
            k_N = p_N + (q-1)*K_p;
            Struktur(k,k_N) = 8;
        end

        %% Nachbarn in Y-Richtung
        % Rechter Nachbar
        if a < size(Q,2)
            q_N = Q(b,a+1);
            if q_N ~= 0
                k_N = p + (q_N-1)*K_p;
                Struktur(k,k_N) = 6;
            end
        end
        % Linker Nachbar
        if a > 1
            q_N = Q(b,a-1);
            if q_N ~= 0
                k_N = p + (q_N-1)*K_p;
                Struktur(k,k_N) = 6;
            end
        end

        %% Nachbarn in eta-Richtung und Bloch Bedingung
        % Oberer Nachbar
        if b > 1
            q_N = Q(b-1,a);
            k_N = p + (q_N-1)*K_p;
            Struktur(k,k_N) = 7;
        else
        % Bloch
            q_N = Q(K_eta,a);
            k_N = p + (q_N-1)*K_p;
            Struktur(k,k_N) = 9;
        end
        % Unterer Nachbar
        if b < K_eta
            q_N = Q(b+1,a);
            k_N = p + (q_N-1)*K_p;
            Struktur(k,k_N) = 7;
        else
        % Bloch
            q_N = Q(1,a);
            k_N = p + (q_N-1)*K_p;
            Struktur(k,k_N) = 9;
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
colormap([
    0.12 0.12 0.12;  % 0: Keine Kopplung
    0.65 0.65 0.65;  % 1: Eigenblock L_0
    0.95 0.75 0.10;  % 2: Eine Andreev-RB
    0.90 0.25 0.35;  % 3: Zwei Andreev-RB
    0.20 0.40 0.90;  % 4: X-Nachbar
    0.15 0.65 0.75;  % 5: xi-Nachbar
    0.95 0.55 0.15;  % 6: Y-Nachbar
    0.65 0.20 0.90;  % 7: eta-Nachbar
    0.15 0.90 0.90;  % 8: xi-Bloch-RB
    0.90 0.60 0.95   % 9: eta-Bloch-RB
    ]);

clim([-0.5 9.5]);

%% 5. Gitterlinien zwischen den Blockmatrizen
for n = 0:K_q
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

title('Blockstruktur von L', 'Color',[1 1 1]);

%% 8. Farblegende
cb = colorbar;
cb.Ticks = [0 1 2 3 4 5 6 7 8 9];
cb.TickLabels = {
    'Keine Kopplung'
    'Eigenblock L_0'
    'Eine Andreev-RB'
    'Zwei Andreev-RB'
    'X-Nachbar'
    '\xi-Nachbar'
    'Y-Nachbar'
    '\eta-Nachbar'
    '\xi-Bloch-RB'
    '\eta-Bloch-RB'
    };
cb.TickLabelInterpreter = 'tex';

cb.Color = [0.9 0.9 0.9];

%% % 9. Ausgabe der gekoppelten Elemente
% fprintf('Element k = %d\n',k_Ziel);
% disp('Gekoppelte Elemente:');
% disp(find(Struktur(k_Ziel,:) ~= 0));