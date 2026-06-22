function grafico_forme_modali(Phi, H, Ltrave, Npiani, Npilastri, scale, curved)

% Questa function plotta le forme modali del telaio creando una figure per ogni modo di vibrare
% Telaio shear-type 2D con geometria reale (H pilastro, Ltrave)
%
% INPUT:
% Phi        = forme modali (Npiani x Nmodes)
% H          = altezza interpiano (pilastro)
% Ltrave     = lunghezza trave
% Npiani     = numero di piani
% Npilastri  = numero di pilastrate
% scale      = fattore amplificazione grafica
% curved     = se l'INPUT è TRUE  -> pilastri con deformate curve (rotazioni nulle estremità)
% curved     = se l'INPUT è FALSE -> pilastri con deformate rettilinee

if nargin < 7
    curved = false;
end

[Np, Nmodes] = size(Phi);
if Np ~= Npiani
    error('Phi deve essere una matrice Npiani x Nmodes');
end

%% Geometria
z = (0:Npiani)' * H;
xPilastri = (0:Npilastri-1) * Ltrave;

%% Loop sui modi
for m = 1:Nmodes
    figure; hold on; grid on; axis equal
    xlabel('X'); ylabel('Z')
    title(['Forma modale ', num2str(m)])

    %% === Telaio indeformato ===
    for j = 1:Npilastri
        for i = 1:Npiani
            if j==1 && i==1
                % SOLO la prima linea indeformata ha DisplayName
                plot([xPilastri(j) xPilastri(j)], [z(i) z(i+1)], ...
                    'k', 'LineWidth', 2, 'DisplayName','Telaio indeformato')
            else
                % Tutte le altre linee indeformate invisibili alla legenda
                plot([xPilastri(j) xPilastri(j)], [z(i) z(i+1)], ...
                    'k', 'LineWidth', 2, 'HandleVisibility','off')
            end
        end
    end

    % Travi indeformate
    for i = 1:Npiani
        plot([xPilastri(1) xPilastri(end)], [z(i+1) z(i+1)], ...
            'k', 'LineWidth', 2, 'HandleVisibility','off')
    end

    %% === Deformata modale ===
    phi_m = Phi(:,m);
    phi_m = phi_m / max(abs(phi_m));
    dx = scale * [0; phi_m];

    % Pilastri deformati
    for j = 1:Npilastri
        for i = 1:Npiani

            x1 = xPilastri(j) + dx(i);
            x2 = xPilastri(j) + dx(i+1);
            z1 = z(i);
            z2 = z(i+1);

            if curved
                zz = linspace(z1, z2, 25);
                s  = (zz - z1) / (z2 - z1);
                xx = x1 + (x2 - x1) * (3*s.^2 - 2*s.^3);

                if j==1 && i==1
                    plot(xx, zz, 'r--', 'LineWidth', 2, 'DisplayName','Deformata modale')
                else
                    plot(xx, zz, 'r--', 'LineWidth', 2, 'HandleVisibility','off')
                end
            else
                if j==1 && i==1
                    plot([x1 x2], [z1 z2], 'r--', 'LineWidth', 2, 'DisplayName','Deformata modale')
                else
                    plot([x1 x2], [z1 z2], 'r--', 'LineWidth', 2, 'HandleVisibility','off')
                end
            end
        end
    end

    % Travi deformate
    for i = 1:Npiani
        plot(xPilastri + dx(i+1), z(i+1)*ones(size(xPilastri)), ...
            'r--', 'LineWidth', 2, 'HandleVisibility','off')
    end

    %% Legenda finale
    legend show
end
end